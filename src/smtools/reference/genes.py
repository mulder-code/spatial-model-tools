"""Human gene id table: Ensembl id <-> gene symbol, compatible with the Human Protein Atlas.

One table serves both directions:
  id -> symbol   every row; several Ensembl ids (alternate loci, newer re-annotations,
                 non-coding genes) may map to the same symbol
  symbol -> id   only rows with primary == True: exactly one id per symbol, used when
                 data keyed on symbols are given Ensembl ids (smtools.io.cells, remap)

The primary id of a symbol is chosen by priority, and the rule used is recorded:
  1. hpa        the id the Human Protein Atlas uses (its protein-coding list)
  2. ensembl    a symbol HPA doesn't list, with one id in the Ensembl table
  3. older_id   several ids: the one also in the older table (version suffix stripped)
  4. first      several ids, none shared: the first listed (ambiguous; flagged)
Ids are written without version suffix (ENSG00000256069.7 -> ENSG00000256069).

    python -m smtools.reference.genes --hpa HPA_protein_coding_genes.csv \
        --ensembl human_genes_ensembl_entrez_86k.csv --older human_genes_ensembl_entrez_42k.csv \
        --out human_gene_ids.csv
"""
from __future__ import annotations

import argparse
import hashlib
import os

import pandas as pd

COLUMNS = ["geneID", "geneName", "primary", "rule", "in_hpa"]


def _read(path):
    t = pd.read_csv(path, dtype=str, encoding="utf-8-sig")
    t = t.rename(columns={"ensembl_gene_id": "geneID", "gene_name": "geneName"})
    if not {"geneID", "geneName"} <= set(t.columns):
        raise ValueError(f"{path}: needs geneID/geneName (or ensembl_gene_id/gene_name)")
    t = t[["geneID", "geneName"]].dropna()
    t["geneID"] = t["geneID"].str.split(".").str[0].str.strip()
    t["geneName"] = t["geneName"].str.strip()
    return t[t["geneID"].str.startswith("ENS")].drop_duplicates()


def build(hpa_path, ensembl_path, older_path=None) -> pd.DataFrame:
    hpa, ens = _read(hpa_path), _read(ensembl_path)
    older = set(_read(older_path)["geneID"]) if older_path else set()
    hpa_ids = set(hpa["geneID"])
    rows = pd.concat([hpa.assign(order=0), ens.assign(order=1)], ignore_index=True)
    rows["pos"] = range(len(rows))
    rows = rows.drop_duplicates(["geneID", "geneName"], keep="first")
    hpa_by_symbol = hpa.drop_duplicates("geneName", keep="first").set_index("geneName")["geneID"]
    primary, rule = {}, {}
    for sym, grp in rows.sort_values("pos").groupby("geneName", sort=False):
        ids = list(dict.fromkeys(grp["geneID"]))
        if sym in hpa_by_symbol.index:
            primary[sym], rule[sym] = hpa_by_symbol[sym], "hpa"
        elif len(ids) == 1:
            primary[sym], rule[sym] = ids[0], "ensembl"
        else:
            shared = [i for i in ids if i in older]
            primary[sym], rule[sym] = (shared[0], "older_id") if shared else (ids[0], "first")
    out = rows[["geneID", "geneName"]].copy()
    out["primary"] = [primary[s] == i for i, s in zip(out["geneID"], out["geneName"])]
    out["rule"] = out["geneName"].map(rule)
    out["in_hpa"] = out["geneID"].isin(hpa_ids)
    return out.sort_values(["geneName", "primary"], ascending=[True, False]).reset_index(drop=True)


def symbol_to_id(table: pd.DataFrame) -> pd.Series:
    """The one-id-per-symbol map (primary rows)."""
    t = table[table["primary"].astype(str).str.lower() == "true"]
    return t.drop_duplicates("geneName").set_index("geneName")["geneID"]


def id_to_symbol(table: pd.DataFrame) -> pd.Series:
    return table.drop_duplicates("geneID").set_index("geneID")["geneName"]


def remap_h5ad(path, table: pd.DataFrame, dry_run: bool = True) -> dict:
    """Give an h5ad's genes the table's primary Ensembl id, in place (via h5py).

    The lookup goes through the EXISTING id: id -> its symbol in the table -> that symbol's
    primary id. (Going through var/geneName would be wrong where a source made a duplicate
    symbol unique, e.g. MATR3 / MATR3-1 are two different genes.) An id is never changed
    into one the file already has, so no duplicates are created; those are reported as
    kept_to_avoid_duplicate. Previous ids go to var/geneID_original. dry_run writes nothing.
    """
    import h5py
    import numpy as np

    with h5py.File(path, "r" if dry_run else "r+") as f:
        v = f["var"]
        field = _id_field(v)
        if field is None:
            n = len(v[v.attrs.get("_index", "_index")])
            return {"path": str(path), "layout": "no_ensembl_ids", "genes": n, "ids_changed": 0,
                    "kept_to_avoid_duplicate": 0, "duplicate_ids_after": None}
        old = _dec(v[field][:])
        new, blocked = remap_ids(list(old), table)
        new = np.array(new, dtype=object)
        changed = int((new != old).sum())
        if not dry_run and changed:
            st = h5py.special_dtype(vlen=str)
            if "geneID_original" not in v:
                d = v.create_dataset("geneID_original", data=old.astype(object), dtype=st)
                d.attrs["encoding-type"], d.attrs["encoding-version"] = "string-array", "0.2.0"
                co = [_s(x) for x in list(v.attrs.get("column-order", []))]
                v.attrs["column-order"] = np.array(co + ["geneID_original"], dtype=st)
            attrs = dict(v[field].attrs)
            del v[field]
            d = v.create_dataset(field, data=new, dtype=st)
            for k, val in attrs.items():
                d.attrs[k] = val
    layout = "ensembl_index" if field == v_index_name(path) else f"ensembl_in_var/{field}"
    return {"path": str(path), "layout": layout, "genes": int(len(old)), "ids_changed": changed,
            "kept_to_avoid_duplicate": blocked,
            "duplicate_ids_before": int(len(old) - len(set(old))),
            "duplicate_ids_after": int(len(new) - len(set(new)))}


def _s(x):
    return x.decode() if isinstance(x, bytes) else str(x)


def _dec(a):
    import numpy as np

    return np.array([_s(x) for x in a])


def _id_field(v):
    """Name of the var dataset holding Ensembl ids: the index, else a geneID column, else None."""
    import h5py

    idx = v.attrs.get("_index", "_index")
    for name in (idx, "geneID"):
        if name in v and not isinstance(v[name], h5py.Group):
            sample = _dec(v[name][:200])
            if len(sample) and sum(s.startswith("ENS") for s in sample) > len(sample) / 2:
                return name
    return None


def v_index_name(path):
    import h5py

    with h5py.File(path, "r") as f:
        return f["var"].attrs.get("_index", "_index")


def remap_ids(ids, table: pd.DataFrame):
    """(new ids, n kept to avoid a duplicate) for a list of DISTINCT existing ids.

    id -> its symbol in the table -> that symbol's primary id; an id is never changed into
    one already present (it keeps its old id instead).
    """
    s2i, i2s = symbol_to_id(table), id_to_symbol(table)
    taken, new, blocked = set(ids), [], 0
    for o in ids:
        tg = s2i.get(i2s.get(str(o).split(".")[0], ""), o)
        if tg != o and tg in taken:
            new.append(o)
            blocked += 1
        else:
            new.append(tg)
            taken.add(tg)
    return new, blocked


def _read_col(d) -> list:
    """A var column as a list of str, None where missing; plain or categorical."""
    import h5py

    if isinstance(d, h5py.Group):
        cats = [_s(x) for x in d["categories"][:]]
        return [cats[c] if c >= 0 else None for c in d["codes"][:]]
    return [_s(x) for x in d[:]]


def _write_elem():
    try:
        from anndata.io import write_elem
    except ImportError:  # anndata < 0.11
        from anndata.experimental import write_elem
    return write_elem


def _add_to_column_order(v, name):
    import h5py
    import numpy as np

    co = [_s(x) for x in list(v.attrs.get("column-order", [])) if _s(x)]
    if name not in co:
        v.attrs["column-order"] = np.array(co + [name], dtype=h5py.special_dtype(vlen=str))


ID_INDEX_NAMES = ("geneID", "ensembl_gene_id")


def add_ids_h5ad(path, table: pd.DataFrame, dry_run: bool = True, ids=None) -> dict:
    """Give every gene of an h5ad an Ensembl id where one can be found, in place (via h5py).

    For the layouts remap_h5ad leaves alone: ids in a categorical column with gaps, a
    symbol-only var, or an id index holding symbols where no id was found. The target is
    the index if it is named as an id (geneID / ensembl_gene_id), else var/geneID, created
    if absent.
      1. existing ids -> the table's primary id (remap_ids: never into an id already present)
      2. genes without an id -> ids[i] when `ids` is given (aligned with var, e.g. read from
         a sibling file holding the same genes in the same order), else the primary id of
         their symbol; an id already present is not given a second time (fill_blocked)
      3. the rest keep what they had: missing in a column, their symbol in an index
    A categorical or new column is written categorical. When the target existed, its
    previous values go to var/geneID_original ('' where there was none). Symbols come from
    var/geneName, var/gene_name, or else the index. dry_run writes nothing.
    """
    import h5py
    import numpy as np

    with h5py.File(path, "r" if dry_run else "r+") as f:
        v = f["var"]
        idx = _s(v.attrs.get("_index", "_index"))
        n = len(v[idx]) if not isinstance(v[idx], h5py.Group) else len(v[idx]["codes"])
        target = idx if idx in ID_INDEX_NAMES else "geneID"
        exists = target in v
        old = _read_col(v[target]) if exists else [None] * n
        sym_col = next((c for c in ("geneName", "gene_name") if c in v and c != target), None)
        sym = _read_col(v[sym_col]) if sym_col else (_read_col(v[idx]) if idx != target else old)
        if ids is not None and len(ids) != n:
            raise ValueError(f"{path}: ids has {len(ids)} entries for {n} genes")

        has = [o is not None and o.startswith("ENS") for o in old]
        remapped, blocked = remap_ids([o for o, h in zip(old, has) if h], table)
        new, it = list(old), iter(remapped)
        for i, h in enumerate(has):
            if h:
                new[i] = next(it)
        taken = {x for x, h in zip(new, has) if h}
        s2i = symbol_to_id(table)
        filled = fill_blocked = 0
        for i, h in enumerate(has):
            if h:
                continue
            c = ids[i] if ids is not None else s2i.get(sym[i]) if sym[i] is not None else None
            if c is None or (isinstance(c, float) and np.isnan(c)) or not str(c).startswith("ENS"):
                continue
            if c in taken:
                fill_blocked += 1
                continue
            new[i] = c
            taken.add(c)
            filled += 1
        changed = sum(h and a != b for h, a, b in zip(has, old, new))
        ens_old = [o for o in old if o is not None and o.startswith("ENS")]
        ens_new = [x for x in new if x is not None and x.startswith("ENS")]
        out = {"path": str(path), "target": target if exists and target != idx else
               ("index" if target == idx else "geneID (new)"),
               "genes": n, "had_id": len(ens_old), "ids_changed": changed,
               "kept_to_avoid_duplicate": blocked, "filled": filled, "fill_blocked": fill_blocked,
               "still_missing": n - len(ens_new),
               "duplicate_ids_before": len(ens_old) - len(set(ens_old)),
               "duplicate_ids_after": len(ens_new) - len(set(ens_new))}
        if dry_run or not (changed or filled):
            return out

        write_elem = _write_elem()
        st = h5py.special_dtype(vlen=str)
        if exists and "geneID_original" not in v:
            write_elem(v, "geneID_original", np.array(["" if o is None else o for o in old], dtype=object))
            _add_to_column_order(v, "geneID_original")
        if target == idx:                       # an index: plain strings, attrs kept
            attrs = dict(v[idx].attrs)
            del v[idx]
            d = v.create_dataset(idx, data=np.array(new, dtype=object), dtype=st)
            for k, val in attrs.items():
                d.attrs[k] = val
        elif not exists or isinstance(v[target], h5py.Group):
            if exists:
                del v[target]
            write_elem(v, target, pd.Categorical(new))
            _add_to_column_order(v, target)
        else:                                    # a plain column: '' where missing
            attrs = dict(v[target].attrs)
            del v[target]
            d = v.create_dataset(target, data=np.array(["" if x is None else x for x in new],
                                                       dtype=object), dtype=st)
            for k, val in attrs.items():
                d.attrs[k] = val
    return out


def h5ad_id_map(path) -> dict:
    """{old id: new id} recorded in an h5ad by remap_h5ad (empty if it was never remapped)."""
    import h5py

    with h5py.File(path, "r") as f:
        v = f["var"]
        field = _id_field(v)
        if "geneID_original" not in v or field is None:
            return {}
        return {o: n for o, n in zip(_dec(v["geneID_original"][:]), _dec(v[field][:])) if o != n}


def remap_hexbin_csv(path, table: pd.DataFrame, dry_run: bool = True,
                     chunksize: int = 5_000_000, id_map: dict | None = None) -> dict:
    """Rewrite the geneID column of a hexbin .csv(.gz) with the table's primary ids.

    The id set is read first and remapped with the same no-duplicate rule as remap_h5ad,
    then the file is streamed to <path>.tmp and swapped in only after the row counts match.
    A geneID_original column keeps the old id. Rows, columns and every other value are
    unchanged.
    """
    comp = "gzip" if str(path).endswith(".gz") else None
    ids = []
    seen = set()
    n_rows = 0
    for ch in pd.read_csv(path, usecols=["geneID"], dtype=str, chunksize=chunksize,
                          compression=comp):
        n_rows += len(ch)
        for g in ch["geneID"].unique():
            if g not in seen:
                seen.add(g)
                ids.append(g)
    if id_map is not None:   # the exact map its source h5ad got
        mp = {o: id_map[o] for o in ids if o in id_map}
        new, blocked = [mp.get(o, o) for o in ids], 0
    else:
        new, blocked = remap_ids(ids, table)
        mp = {o: n for o, n in zip(ids, new) if o != n}
    out = {"path": str(path), "rows": n_rows, "genes": len(ids), "ids_changed": len(mp),
           "kept_to_avoid_duplicate": blocked, "duplicate_ids_after": len(new) - len(set(new))}
    if dry_run or not mp:
        return out
    tmp = str(path) + ".tmp"
    written = 0
    first = True
    for ch in pd.read_csv(path, dtype=str, chunksize=chunksize, compression=comp,
                          keep_default_na=False):
        if "geneID_original" not in ch.columns:
            ch.insert(1, "geneID_original", ch["geneID"])
        ch["geneID"] = ch["geneID"].map(lambda g: mp.get(g, g))
        ch.to_csv(tmp, mode="w" if first else "a", header=first, index=False, compression=
                  {"method": "gzip", "compresslevel": 6} if comp else None)
        first = False
        written += len(ch)
    if written != n_rows:
        os.remove(tmp)
        raise RuntimeError(f"{path}: wrote {written} rows of {n_rows}; original kept")
    os.replace(tmp, path)
    return out


def alternate_merge_map(ids, table: pd.DataFrame) -> dict:
    """{alternate id: primary id} for ids in `ids` that the table calls the same gene as
    another id in `ids` (id -> its table symbol -> that symbol's primary id, present).

    Only the table decides; var/geneName is never used, since some sources name thousands
    of genes after another gene.
    """
    s2i, i2s = symbol_to_id(table), id_to_symbol(table)
    present = set(ids)
    out = {}
    for i in ids:
        tg = s2i.get(i2s.get(str(i).split(".")[0], ""))
        if tg is not None and tg != i and tg in present:
            out[i] = tg
    return out


def _subset_var(src, dst, keep, extra: dict):
    """Copy var group src -> dst keeping columns positions `keep`; add string columns `extra`."""
    import h5py
    import numpy as np

    st = h5py.special_dtype(vlen=str)
    for k, val in src.attrs.items():
        dst.attrs[k] = val
    for name in src:
        d = src[name]
        if isinstance(d, h5py.Group):           # categorical: subset codes, keep categories
            g = dst.create_group(name)
            for k, val in d.attrs.items():
                g.attrs[k] = val
            src.copy(d["categories"], g, "categories")
            g.create_dataset("codes", data=d["codes"][:][keep])
            for k, val in d["codes"].attrs.items():
                g["codes"].attrs[k] = val
        else:
            data = d[:][keep]
            nd = dst.create_dataset(name, data=data, dtype=st if d.dtype.kind == "O" else d.dtype)
            for k, val in d.attrs.items():
                nd.attrs[k] = val
    for name, values in extra.items():
        nd = dst.create_dataset(name, data=np.array(values, dtype=object), dtype=st)
        nd.attrs["encoding-type"], nd.attrs["encoding-version"] = "string-array", "0.2.0"
        _add_to_column_order(dst, name)


def _merged_csr(g, newcol, n_new):
    """CSR group g with column j moved to newcol[j], duplicates within a row summed."""
    import scipy.sparse as sp

    m = sp.csr_matrix((g["data"][:], newcol[g["indices"][:]], g["indptr"][:]),
                      shape=(int(g.attrs["shape"][0]), n_new))
    m.sum_duplicates()
    return m


def _write_csr(src, dst_parent, name, m):
    import numpy as np

    g = dst_parent.create_group(name)
    for k, val in src.attrs.items():
        g.attrs[k] = val
    g.attrs["shape"] = np.array(m.shape, dtype=np.int64)
    for k, arr in (("data", m.data), ("indices", m.indices), ("indptr", m.indptr)):
        s = src[k]
        arr = arr.astype(s.dtype, copy=False)
        g.create_dataset(k, data=arr, chunks=True if s.chunks else None,
                         compression=s.compression, compression_opts=s.compression_opts)


def merge_alternates_h5ad(path, table: pd.DataFrame, dry_run: bool = True,
                          only=None) -> dict:
    """Sum each alternate-id gene into its primary id and drop the alternate column.

    Applies only where the table says both ids are one gene and the primary id is already a
    column (alternate_merge_map). X and every CSR layer are rewritten; obs, obsm, uns and
    rows are unchanged. var/merged_from records the ids summed into each gene. The new file
    is written beside the old one and swapped in only after X and layer totals match.

    `only` (alternate ids) restricts the merge further. A shared symbol alone does not make
    two ids one gene: Ensembl gives hundreds of separate loci the same family label (Y_RNA,
    U6, SNORA70), so pass the ids confirmed as the same locus.
    """
    import h5py
    import numpy as np

    with h5py.File(path, "r") as f:
        v = f["var"]
        field = _id_field(v)
        ids = _read_col(v[field]) if field else []
        mp = alternate_merge_map(ids, table)
        if only is not None:
            only = set(only)
            mp = {a: t for a, t in mp.items() if a in only}
        res = {"path": str(path), "genes": len(ids), "merged_ids": len(mp), "merge_map": mp,
               "counts_moved": 0, "within_row_collisions": 0, "genes_after": len(ids) - len(mp)}
        if not mp:
            return res
        for k in ("varm", "varp"):
            if k in f and len(f[k]):
                raise ValueError(f"{path}: {k} is not empty; merging would misalign it")
        pos = {i: n for n, i in enumerate(ids)}
        keep = np.array([i not in mp for i in ids])
        new_index = np.cumsum(keep) - 1
        newcol = np.array([new_index[pos[mp.get(i, i)]] for i in ids], dtype=np.int64)
        X = f["X"]
        if X.attrs.get("encoding-type") != "csr_matrix":
            raise ValueError(f"{path}: X is not CSR")
        alt_cols = np.flatnonzero(~keep)
        ind, dat = X["indices"][:], X["data"][:]
        is_alt = np.isin(ind, alt_cols)
        res["counts_moved"] = int(dat[is_alt].sum())
        m = _merged_csr(X, newcol, int(keep.sum()))
        res["within_row_collisions"] = int(len(ind) - m.nnz)
        if dry_run:
            return res
        merged_from = {}
        for a, t in mp.items():
            merged_from.setdefault(t, []).append(a)
        extra = {"merged_from": [";".join(sorted(merged_from.get(i, []))) for i, k in zip(ids, keep) if k]}
        tmp = str(path) + ".merging"
        with h5py.File(tmp, "w") as o:
            for k, val in f.attrs.items():
                o.attrs[k] = val
            for name in f:
                if name not in ("X", "layers", "var"):
                    f.copy(f[name], o, name)
            _write_csr(X, o, "X", m)
            checks = [("X", int(dat.sum()), int(m.data.sum()))]
            del m, ind, dat
            if "layers" in f:
                lo = o.create_group("layers")
                for k, val in f["layers"].attrs.items():
                    lo.attrs[k] = val
                for name in f["layers"]:
                    L = f["layers"][name]
                    if L.attrs.get("encoding-type") != "csr_matrix":
                        raise ValueError(f"{path}: layer {name} is not CSR")
                    ml = _merged_csr(L, newcol, int(keep.sum()))
                    _write_csr(L, lo, name, ml)
                    checks.append((f"layers/{name}", int(L["data"][:].sum()), int(ml.data.sum())))
            _subset_var(v, o.create_group("var"), keep, extra)
    bad = [c for c in checks if c[1] != c[2]]
    if bad:
        os.remove(tmp)
        raise RuntimeError(f"{path}: totals changed {bad}; original kept")
    os.replace(tmp, path)
    res["totals"] = {c[0]: c[1] for c in checks}
    return res


def merge_alternates_hexbin_csv(path, merge_map: dict, dry_run: bool = True,
                                chunksize: int = 5_000_000) -> dict:
    """Apply an h5ad's merge map to a hexbin .csv(.gz): alternate rows take the primary id
    and rows sharing (geneID, hexbin, L1 region) are summed (MIDCount and median_normalized
    are both additive over genes within a hexbin). Other columns come from the primary
    gene's rows. Untouched rows are copied as text, in order; each merged gene's rows sit
    where its first row was. Swapped in only after both totals match.
    """
    comp = "gzip" if str(path).endswith(".gz") else None
    num = ["MIDCount", "median_normalized"]
    targets = set(merge_map.values())
    aff_ids = set(merge_map) | targets
    parts, first_pos, n_rows, cols = [], {}, 0, None
    tot_before = {c: 0.0 for c in num}
    for ch in pd.read_csv(path, dtype=str, chunksize=chunksize, compression=comp,
                          keep_default_na=False):
        cols = list(ch.columns)
        ch.index = range(n_rows, n_rows + len(ch))
        n_rows += len(ch)
        for c in num:
            tot_before[c] += pd.to_numeric(ch[c], errors="coerce").sum()
        a = ch[ch["geneID"].isin(aff_ids)]
        if len(a):
            parts.append(a)
            t = a["geneID"].map(lambda g: merge_map.get(g, g))
            for g, p in t.groupby(t).groups.items():
                first_pos.setdefault(g, min(p))
    res = {"path": str(path), "rows_before": n_rows, "alt_ids_present": 0, "rows_after": n_rows}
    if not parts:
        return res
    aff = pd.concat(parts)
    res["alt_ids_present"] = int(aff["geneID"].isin(set(merge_map)).groupby(aff["geneID"]).any().sum())
    if not res["alt_ids_present"]:
        return res
    aff["_is_alt"] = aff["geneID"].isin(set(merge_map))
    aff["geneID"] = aff["geneID"].map(lambda g: merge_map.get(g, g))
    aff = aff.sort_values("_is_alt", kind="stable")       # primary rows first -> their names win
    keys = ["geneID"] + [c for c in ("hexbin_id", "hexbin_i", "hexbin_j", "L1_region_cluster") if c in cols]
    other = [c for c in cols if c not in keys and c not in num]
    name_of = aff.drop_duplicates("geneID").set_index("geneID")[other]
    for c in num:
        aff[c] = pd.to_numeric(aff[c], errors="coerce")
    agg = aff.groupby(keys, sort=False, dropna=False)[num].sum(min_count=1).reset_index()
    for c in other:
        agg[c] = agg["geneID"].map(name_of[c])
    agg["MIDCount"] = agg["MIDCount"].round().astype("Int64").astype(str)
    agg["median_normalized"] = agg["median_normalized"].map(repr)
    agg = agg[cols]
    agg.index = agg["geneID"].map(first_pos).astype(float)
    res["rows_after"] = n_rows - len(aff) + len(agg)
    if dry_run:
        return res
    tmp = str(path) + ".tmp"
    first, written = True, 0
    tot_after = {c: 0.0 for c in num}
    start = 0
    for ch in pd.read_csv(path, dtype=str, chunksize=chunksize, compression=comp,
                          keep_default_na=False):
        ch.index = range(start, start + len(ch))
        end = start + len(ch)
        ch = ch[~ch["geneID"].isin(aff_ids)].copy()
        ch.index = ch.index.astype(float)
        blk = agg[(agg.index >= start) & (agg.index < end)]
        out = pd.concat([ch, blk]).sort_index(kind="stable")
        for c in num:
            tot_after[c] += pd.to_numeric(out[c], errors="coerce").sum()
        out.to_csv(tmp, mode="w" if first else "a", header=first, index=False,
                   compression={"method": "gzip", "compresslevel": 6} if comp else None)
        first, written, start = False, written + len(out), end
    ok = written == res["rows_after"] and abs(tot_after["MIDCount"] - tot_before["MIDCount"]) < 0.5 \
        and abs(tot_after["median_normalized"] - tot_before["median_normalized"]) <= 1e-9 * max(1.0, abs(tot_before["median_normalized"]))
    if not ok:
        os.remove(tmp)
        raise RuntimeError(f"{path}: rows {written}/{res['rows_after']} or totals changed; original kept")
    os.replace(tmp, path)
    res["totals"] = tot_before
    return res


def gene_name_map(ids, table: pd.DataFrame, ensembl_symbols: dict | None = None,
                  current: dict | None = None) -> dict:
    """{id: name} for a list of Ensembl ids, naming each gene after its own id.

    For files whose geneName column is untrustworthy (SAW references that give one symbol to
    several unrelated ids, see docs): the table's symbol for the id, else the symbol Ensembl
    gives it (`ensembl_symbols`, looked up by the caller), else the id itself. Where the
    table lists several symbols for one id (an HPA name and a newer Ensembl one), a
    `current` name ({id: name}) that is one of them is kept.
    """
    i2s = id_to_symbol(table)
    names = table.dropna(subset=["geneName"]).groupby("geneID")["geneName"].agg(set).to_dict()
    ens = ensembl_symbols or {}
    cur = current or {}
    out = {}
    for i in ids:
        if cur.get(i) in names.get(i, ()):
            out[i] = cur[i]
            continue
        s = i2s.get(i)
        if s is None or (isinstance(s, float) and s != s) or s == "":
            s = ens.get(i) or i
        out[i] = s
    return out


def rename_genes_h5ad(path, name_of: dict, dry_run: bool = True) -> dict:
    """Rewrite var/geneName from the var index ids with `name_of`, in place (via h5py).

    Ids missing from `name_of` keep their name. The first rename stores the previous names in
    var/geneName_original; a later one leaves that column alone, so it always holds the
    names the file was imported with. X, layers, obs and the ids are not touched.
    """
    import h5py

    with h5py.File(path, "r" if dry_run else "r+") as f:
        v = f["var"]
        idx = _s(v.attrs.get("_index", "_index"))
        ids = _read_col(v[idx])
        old = _read_col(v["geneName"])
        new = [name_of.get(i, o) for i, o in zip(ids, old)]
        changed = sum(a != b for a, b in zip(old, new))
        out = {"path": str(path), "genes": len(ids), "renamed": changed,
               "duplicate_names_before": len(old) - len(set(old)),
               "duplicate_names_after": len(new) - len(set(new))}
        if dry_run or not changed:
            return out
        write_elem = _write_elem()
        if "geneName_original" not in v:
            write_elem(v, "geneName_original", pd.Categorical(old))
            _add_to_column_order(v, "geneName_original")
        del v["geneName"]
        write_elem(v, "geneName", pd.Categorical(new))
    return out


def rename_genes_hexbin_csv(path, name_of: dict, dry_run: bool = True,
                            chunksize: int = 5_000_000) -> dict:
    """Rewrite the geneName column of a hexbin .csv(.gz) from its geneID column.

    Same rule as rename_genes_h5ad; a geneName_original column (added after geneName on the
    first rename) keeps the previous names. Streamed to <path>.tmp and swapped in only after
    the row count and the MIDCount total match. Every other value is copied as text.
    """
    comp = "gzip" if str(path).endswith(".gz") else None
    n_rows, mid, pairs = 0, 0.0, set()
    for ch in pd.read_csv(path, usecols=["geneID", "geneName", "MIDCount"], dtype=str,
                          chunksize=chunksize, compression=comp, keep_default_na=False):
        n_rows += len(ch)
        mid += pd.to_numeric(ch["MIDCount"], errors="coerce").sum()
        pairs.update(zip(ch["geneID"], ch["geneName"]))
    renamed = {(i, o) for i, o in pairs if name_of.get(i, o) != o}
    out = {"path": str(path), "rows": n_rows, "genes": len({i for i, _ in pairs}),
           "renamed": len({i for i, _ in renamed}), "MIDCount": mid}
    if dry_run or not renamed:
        return out
    tmp = str(path) + ".tmp"
    first, written, mid2 = True, 0, 0.0
    for ch in pd.read_csv(path, dtype=str, chunksize=chunksize, compression=comp,
                          keep_default_na=False):
        if "geneName_original" not in ch.columns:
            ch.insert(ch.columns.get_loc("geneName") + 1, "geneName_original", ch["geneName"])
        ch["geneName"] = [name_of.get(i, o) for i, o in zip(ch["geneID"], ch["geneName"])]
        mid2 += pd.to_numeric(ch["MIDCount"], errors="coerce").sum()
        ch.to_csv(tmp, mode="w" if first else "a", header=first, index=False, compression=
                  {"method": "gzip", "compresslevel": 6} if comp else None)
        first = False
        written += len(ch)
    if written != n_rows or abs(mid2 - mid) >= 0.5:
        os.remove(tmp)
        raise RuntimeError(f"{path}: rows {written}/{n_rows} or MIDCount changed; original kept")
    os.replace(tmp, path)
    return out


def _md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--hpa", required=True)
    ap.add_argument("--ensembl", required=True)
    ap.add_argument("--older")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    t = build(a.hpa, a.ensembl, a.older)
    t.to_csv(a.out, index=False)
    with open(os.path.splitext(a.out)[0] + "_PROVENANCE.txt", "w") as f:
        for k, p in (("hpa", a.hpa), ("ensembl", a.ensembl), ("older", a.older)):
            if p:
                f.write(f"{k}: {os.path.basename(p)} md5 {_md5(p)}\n")
    prim = t[t["primary"]]
    print(f"{len(t):,} id rows, {prim.geneName.nunique():,} symbols; primary id chosen by:")
    print(prim["rule"].value_counts().to_string())


if __name__ == "__main__":
    main()
