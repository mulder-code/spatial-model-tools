"""Convert a raw Stereo-seq GEM (plain or .gz) or BGI parquet export into a project h5ad.

The project h5ad has one row per unique (bin_x, bin_y, gene):

    X               CSR int32, MIDCount summed over the raw lines of that (bin, gene)
    layers/intron   MIDCount - ExonCount, only when the source has ExonCount
    var             one row per gene, labelled by the rule below
    obs/bin_x,y     raster bin of the row (bin_size raw units per bin)
    obsm/spatial    raw (x, y) of the group's FIRST line, float32, shifted to min 0
    uns             condition, species, angle_degrees, bin_size, source file, shift

Gene labels. The column the counts are keyed on is the one SAW counted reads under, and it
is trusted; the other label is derived from it with the design's gene table:
  - Ensembl ids (newer SAW: `geneID geneName ...`): the var index is the id. geneName is
    the table's symbol for that id, else the id itself (a symbol SAW gave that is one of
    the id's table symbols is kept), and SAW's own name goes to var/geneName_original.
    Some SAW references give one symbol to several unrelated ids, so SAW's name is not
    used as the gene's name.
  - symbols only (older SAW, `geneID` holding symbols; `gene`): the index and geneName
    are the symbol, and var/geneID is the table's primary id for it ('' if none).
    Genes SAW's reference merged under one symbol are already summed and cannot be split.
uns/gene_key records which ("geneID" or "geneName"); uns/gene_name_source records where
geneName came from ("gene_table", "saw" when no table was given, or "id").

Coordinates stay in raw DNB units (1 unit = 0.5 um); `bin_size` is a raster size, not
the coordinate unit. The file is streamed and grouped with one on-disk sort, so a
300M-line section fits in a few GB of RAM.

Supported layouts (all bin-1 raw counts; extra columns are ignored):
    geneID x y MIDCount ExonCount                (+ '#' comment header)
    geneID x y MIDCount ExonCount ROI
    geneID xPos yPos UMICount cellN areaID region
    gene x y umi_count cell_label gene_area rx ry mask
    chip gene x y umi_count cell_id gene_area rx ry mask
and BGI "total_gene 2D" parquet exports (see stereo_parquet).

Command line:
    python -m smtools.io.gem --src FILE --out DIR --sample NAME --species mouse
           [--condition control] [--bin-size 10] [--chunk 20000000] [--tmp DIR]
"""
from __future__ import annotations

import argparse
import gzip
import json
import logging
import os
import shutil
import time

import h5py
import numpy as np
import pandas as pd

log = logging.getLogger(__name__)

GENE_COLUMNS = ("geneID", "gene", "geneName")
X_COLUMNS = ("x", "xPos")
Y_COLUMNS = ("y", "yPos")
COUNT_COLUMNS = ("MIDCount", "UMICount", "umi_count")
SAW_NAME_COLUMN = "geneName"     # read beside an Ensembl-id key column

# (bin_x, bin_y, gene) is packed into one int64 so the group-by is a single sort:
# 18 bits each for the bin coordinates and 18 for the gene id.
_SHIFT_Y, _SHIFT_X = 18, 36


def _pick(cands, header):
    for c in cands:
        if c in header:
            return c
    raise ValueError(f"none of {cands} in header {header}")


def _is_parquet(path) -> bool:
    return str(path).endswith(".parquet")


def read_header(src):
    """Return (header columns, metadata dict) for a GEM or parquet source."""
    meta = {}
    if _is_parquet(src):
        from .stereo_parquet import open_parquet, true_length

        n = true_length(src)
        meta["parquet_valid_bytes"] = str(n)
        meta["parquet_junk_bytes"] = str(os.path.getsize(src) - n)
        return list(open_parquet(src, n).schema_arrow.names), meta
    opener = gzip.open if str(src).endswith(".gz") else open
    with opener(src, "rt") as f:
        for ln in f:
            if ln.startswith("#"):
                if "=" in ln:
                    k, v = ln[1:].strip().split("=", 1)
                    meta[k] = v
                continue
            return ln.rstrip("\n").split("\t"), meta
    raise ValueError(f"{src} has no header line")


def holds_ensembl_ids(src, column, n=20_000) -> bool:
    """True when most distinct values in the first rows of `column` are Ensembl ids."""
    ch = next(_chunks(src, [column], {column: "str"}, n))
    u = pd.unique(ch[column].astype(str))
    return len(u) > 0 and sum(v.startswith("ENS") for v in u) > len(u) / 2


def _primary_ids(table: pd.DataFrame) -> dict:
    """symbol -> Ensembl id: the table's primary rows, else its first id per symbol."""
    t = table
    if "primary" in t.columns:
        t = t[t["primary"].astype(str).str.lower() == "true"]
    t = t.dropna(subset=["geneID", "geneName"]).drop_duplicates("geneName", keep="first")
    return dict(zip(t["geneName"], t["geneID"]))


def gene_var(keys, id_key: bool, saw_names: dict | None, gene_table: pd.DataFrame | None):
    """(index, {column: values}, uns) for the var table, by the rules in the module doc."""
    if id_key:
        cur = saw_names or {}
        if gene_table is not None:
            from ..reference.genes import gene_name_map

            m = gene_name_map(keys, gene_table, current=cur)
            names, src = [m[k] for k in keys], "gene_table"
        elif saw_names:
            names, src = [cur.get(k) or k for k in keys], "saw"
        else:
            names, src = list(keys), "id"
        cols = {"geneName": names}
        if saw_names is not None:
            cols["geneName_original"] = [cur.get(k, "") for k in keys]
        return list(keys), cols, {"gene_key": "geneID", "gene_name_source": src}
    cols = {"geneName": list(keys)}
    if gene_table is not None:
        s2i = _primary_ids(gene_table)
        cols["geneID"] = [s2i.get(k, "") for k in keys]
    return list(keys), cols, {"gene_key": "geneName", "gene_name_source": "saw"}


def _chunks(src, usecols, dtypes, chunk):
    """Yield DataFrames with exactly `usecols`, whatever the source."""
    if _is_parquet(src):
        from .stereo_parquet import open_parquet

        pf = open_parquet(src)
        buf, n = [], 0
        for i in range(pf.num_row_groups):
            t = pf.read_row_group(i, columns=usecols)
            buf.append(t.to_pandas())
            n += t.num_rows
            if n >= chunk:
                yield pd.concat(buf, ignore_index=True)
                buf, n = [], 0
        if buf:
            yield pd.concat(buf, ignore_index=True)
    else:
        yield from pd.read_csv(src, sep="\t", comment="#", usecols=usecols,
                               chunksize=chunk, dtype=dtypes)


def gem_to_h5ad(src, out_dir, sample, species, condition="control", bin_size=10,
                chunk=20_000_000, tmp_dir=None, gene_table: pd.DataFrame | None = None) -> dict:
    """Convert one GEM / parquet section to `<out_dir>/<sample>_gem.h5ad`.

    `gene_table`: geneID, geneName (+ primary) rows, e.g. reference/human_gene_ids.csv; it
    derives the label SAW did not count under (see the module doc). Without it an id-keyed
    file keeps SAW's names (flagged in uns/gene_name_source) and a symbol-keyed one gets
    no ids.
    Returns a summary dict: sample, rows, genes, counts, raw_lines, bytes, path, gene_key.
    """
    t0 = time.time()
    tmp_dir = tmp_dir or os.path.join(out_dir, f".tmp_{sample}")
    header, meta = read_header(src)
    gc_ = _pick(GENE_COLUMNS, header)
    xc = _pick(X_COLUMNS, header)
    yc = _pick(Y_COLUMNS, header)
    cc = _pick(COUNT_COLUMNS, header)
    has_exon = "ExonCount" in header
    id_key = holds_ensembl_ids(src, gc_)
    nc = SAW_NAME_COLUMN if id_key and SAW_NAME_COLUMN in header and gc_ != SAW_NAME_COLUMN else None
    usecols = [gc_, xc, yc, cc] + (["ExonCount"] if has_exon else []) + ([nc] if nc else [])
    dtypes = {gc_: "str", xc: "int64", yc: "int64", cc: "int32",
              **({"ExonCount": "int32"} if has_exon else {}), **({nc: "str"} if nc else {})}
    log.info("%s: %d columns %s; gene=%s (%s) x=%s y=%s count=%s exon=%s",
             sample, len(header), header, gc_, "Ensembl ids" if id_key else "symbols",
             xc, yc, cc, has_exon)
    saw_names = {} if nc else None
    saw_multi = set()

    os.makedirs(tmp_dir, exist_ok=True)
    os.makedirs(out_dir, exist_ok=True)

    # ---- pass 1: stream to raw binary files
    gene2i, genes = {}, []
    paths = {k: os.path.join(tmp_dir, k + ".npy") for k in ("key", "cnt", "x", "y", "exon")}
    fh = {k: open(v, "wb") for k, v in paths.items() if k != "exon" or has_exon}
    nrow = 0
    maxb = 0
    try:
        for ch in _chunks(src, usecols, dtypes, chunk):
            g = ch[gc_].astype(str).to_numpy()
            uq, inv = np.unique(g, return_inverse=True)
            newi = np.empty(len(uq), np.int64)
            for j, s in enumerate(uq):  # gene ids in order of first appearance
                i = gene2i.get(s)
                if i is None:
                    i = len(genes)
                    gene2i[s] = i
                    genes.append(s)
                newi[j] = i
            gi = newi[inv]
            if nc:
                for k, nm in ch[[gc_, nc]].drop_duplicates().itertuples(index=False):
                    k, nm = str(k), "" if pd.isna(nm) else str(nm)
                    if saw_names.setdefault(k, nm) != nm:
                        saw_multi.add(k)
            xv = ch[xc].to_numpy().astype(np.int64)
            yv = ch[yc].to_numpy().astype(np.int64)
            bx = xv // bin_size
            by = yv // bin_size
            maxb = max(maxb, int(bx.max()), int(by.max()))
            key = (bx << _SHIFT_X) | (by << _SHIFT_Y) | gi
            fh["key"].write(key.astype(np.int64).tobytes())
            fh["cnt"].write(ch[cc].to_numpy().astype(np.int32).tobytes())
            fh["x"].write(xv.astype(np.int32).tobytes())
            fh["y"].write(yv.astype(np.int32).tobytes())
            if has_exon:
                fh["exon"].write(ch["ExonCount"].to_numpy().astype(np.int32).tobytes())
            nrow += len(ch)
    finally:
        for v in fh.values():
            v.close()
    if nrow == 0:
        raise ValueError(f"{src}: no data rows")
    if maxb >= (1 << 18):
        raise ValueError(f"bin coordinate {maxb} exceeds the 18-bit pack")
    if len(genes) >= (1 << _SHIFT_Y):
        raise ValueError(f"{len(genes)} genes exceeds the 18-bit gene field")
    log.info("read %d raw lines, %d genes, max bin %d", nrow, len(genes), maxb)

    key = np.memmap(paths["key"], np.int64, "r", shape=(nrow,))
    cnt = np.memmap(paths["cnt"], np.int32, "r", shape=(nrow,))
    xs = np.memmap(paths["x"], np.int32, "r", shape=(nrow,))
    ys = np.memmap(paths["y"], np.int32, "r", shape=(nrow,))
    exo = np.memmap(paths["exon"], np.int32, "r", shape=(nrow,)) if has_exon else None

    # ---- group by (bin, gene); stable sort keeps each group's first line first
    order = np.argsort(key, kind="stable")
    sk = key[order]
    start = np.empty(nrow, bool)
    start[0] = True
    np.not_equal(sk[1:], sk[:-1], out=start[1:])
    gstart = np.flatnonzero(start)
    ng = len(gstart)
    data = np.add.reduceat(cnt[order].astype(np.int64), gstart)
    first = order[gstart]
    sx = xs[first].astype(np.float64)
    sy = ys[first].astype(np.float64)
    gkey = sk[gstart]
    gene_idx = (gkey & ((1 << _SHIFT_Y) - 1)).astype(np.int32)
    bin_x = (gkey >> _SHIFT_X).astype(np.int64)
    bin_y = ((gkey >> _SHIFT_Y) & ((1 << _SHIFT_X - _SHIFT_Y) - 1)).astype(np.int64)
    intron = (data - np.add.reduceat(exo[order].astype(np.int64), gstart)) if has_exon else None
    del order, sk, start, key, cnt, xs, ys, exo
    # shift so the minimum coordinate is 0
    x0, y0 = sx.min(), sy.min()
    sx -= x0
    sy -= y0
    bin_x -= int(x0) // bin_size
    bin_y -= int(y0) // bin_size
    log.info("%d unique (bin, gene) rows from %d lines; shift x-%.0f y-%.0f", ng, nrow, x0, y0)

    if saw_multi:
        log.warning("%d ids carry more than one SAW name; the first seen is kept", len(saw_multi))
    index, var_cols, gene_uns = gene_var(genes, id_key, saw_names, gene_table)
    out = os.path.join(out_dir, f"{sample}_gem.h5ad")
    _write_h5ad(out + ".part", data, gene_idx, intron, bin_x, bin_y, sx, sy, index, var_cols,
                uns={**gene_uns, "condition": condition, "species": species, "angle_degrees": 0.0,
                     "bin_size": bin_size, "source_gem": os.path.basename(str(src)),
                     "raw_gem_lines": int(nrow), "coord_shift_x": float(x0),
                     "coord_shift_y": float(y0),
                     **{"gem_" + k: v for k, v in meta.items()}})
    os.replace(out + ".part", out)
    shutil.rmtree(tmp_dir, ignore_errors=True)
    summary = {"sample": sample, "rows": int(ng), "genes": len(genes),
               "counts": int(data.sum()), "raw_lines": int(nrow),
               "bytes": os.path.getsize(out), "path": out, **gene_uns}
    log.info("wrote %s in %.1fs: %s", out, time.time() - t0, summary)
    return summary


def _csr(group, data, indices, n_rows, n_cols):
    group.attrs["encoding-type"] = "csr_matrix"
    group.attrs["encoding-version"] = "0.1.0"
    group.attrs["shape"] = np.array([n_rows, n_cols], np.int64)
    group.create_dataset("data", data=data.astype(np.int32))
    group.create_dataset("indices", data=indices)
    # one entry per row
    idt = np.int64 if n_rows + 1 > 2**31 - 1 else np.int32
    group.create_dataset("indptr", data=np.arange(n_rows + 1, dtype=idt))


def _enc(ds, kind):
    ds.attrs["encoding-type"] = kind
    ds.attrs["encoding-version"] = "0.2.0"
    return ds


def _write_h5ad(path, data, gene_idx, intron, bin_x, bin_y, sx, sy, index, var_cols, uns):
    ng, nv = len(data), len(index)
    st = h5py.special_dtype(vlen=str)
    with h5py.File(path, "w") as h:
        h.attrs["encoding-type"] = "anndata"
        h.attrs["encoding-version"] = "0.1.0"
        _csr(h.create_group("X"), data, gene_idx, ng, nv)
        lay = h.create_group("layers")
        lay.attrs["encoding-type"] = "dict"
        lay.attrs["encoding-version"] = "0.1.0"
        if intron is not None:
            _csr(lay.create_group("intron"), intron, gene_idx, ng, nv)
        o = h.create_group("obs")
        o.attrs.update({"encoding-type": "dataframe", "encoding-version": "0.2.0",
                        "_index": "_index",
                        "column-order": np.array(["bin_x", "bin_y"], dtype=object)})
        w = max(10, len(str(ng)) + 1)
        di = o.create_dataset("_index", shape=(ng,), dtype=f"S{w}")
        for a in range(0, ng, 10_000_000):
            b = min(a + 10_000_000, ng)
            di[a:b] = np.arange(a, b).astype(f"S{w}")
        _enc(di, "string-array")
        _enc(o.create_dataset("bin_x", data=bin_x.astype(np.int32)), "array")
        _enc(o.create_dataset("bin_y", data=bin_y.astype(np.int32)), "array")
        v = h.create_group("var")
        v.attrs.update({"encoding-type": "dataframe", "encoding-version": "0.2.0",
                        "_index": "_index",
                        "column-order": np.array(list(var_cols), dtype=object)})
        _enc(v.create_dataset("_index", data=np.array(index, dtype=object), dtype=st), "string-array")
        for name, vals in var_cols.items():
            _enc(v.create_dataset(name, data=np.array(vals, dtype=object), dtype=st), "string-array")
        om = h.create_group("obsm")
        om.attrs["encoding-type"] = "dict"
        om.attrs["encoding-version"] = "0.1.0"
        s = om.create_dataset("spatial", data=np.column_stack([sx, sy]).astype(np.float32))
        s.attrs["encoding-type"] = "array"
        s.attrs["encoding-version"] = "0.2.0"
        for name in ("varm", "obsp", "varp"):
            g = h.create_group(name)
            g.attrs["encoding-type"] = "dict"
            g.attrs["encoding-version"] = "0.1.0"
        u = h.create_group("uns")
        u.attrs["encoding-type"] = "dict"
        u.attrs["encoding-version"] = "0.1.0"
        for k, val in uns.items():
            d = u.create_dataset(k, data=val)
            d.attrs["encoding-type"] = "string" if isinstance(val, str) else "numeric-scalar"
            d.attrs["encoding-version"] = "0.2.0"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--src", required=True, help="GEM (.gem/.txt[.gz]) or .parquet")
    p.add_argument("--out", required=True, help="output directory")
    p.add_argument("--sample", required=True)
    p.add_argument("--species", required=True)
    p.add_argument("--condition", default="control")
    p.add_argument("--bin-size", type=int, default=10)
    p.add_argument("--chunk", type=int, default=20_000_000)
    p.add_argument("--tmp", default=None)
    p.add_argument("--gene-table", default=None, help="geneID,geneName[,primary] csv")
    a = p.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    gt = pd.read_csv(a.gene_table, dtype=str) if a.gene_table else None
    print(json.dumps(gem_to_h5ad(a.src, a.out, a.sample, a.species, a.condition,
                                 a.bin_size, a.chunk, a.tmp, gene_table=gt)))


if __name__ == "__main__":
    main()
