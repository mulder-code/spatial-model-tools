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

    s2i, i2s = symbol_to_id(table), id_to_symbol(table)
    with h5py.File(path, "r" if dry_run else "r+") as f:
        v = f["var"]
        idx = v.attrs.get("_index", "_index")
        dec = lambda a: np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a])  # noqa: E731
        old = dec(v[idx][:])
        target = [s2i.get(i2s.get(o.split(".")[0], ""), o) for o in old]
        taken, new, blocked = set(old), [], 0
        for o, tg in zip(old, target):
            if tg != o and tg in taken:
                new.append(o)
                blocked += 1
            else:
                new.append(tg)
                taken.add(tg)
        new = np.array(new, dtype=object)
        changed = int((new != old).sum())
        if not dry_run and changed:
            st = h5py.special_dtype(vlen=str)
            if "geneID_original" not in v:
                d = v.create_dataset("geneID_original", data=old.astype(object), dtype=st)
                d.attrs["encoding-type"], d.attrs["encoding-version"] = "string-array", "0.2.0"
                co = [x.decode() if isinstance(x, bytes) else str(x)
                      for x in list(v.attrs.get("column-order", []))]
                v.attrs["column-order"] = np.array(co + ["geneID_original"], dtype=st)
            attrs = dict(v[idx].attrs)
            del v[idx]
            d = v.create_dataset(idx, data=new, dtype=st)
            for k, val in attrs.items():
                d.attrs[k] = val
    return {"path": str(path), "genes": int(len(old)), "ids_changed": changed,
            "kept_to_avoid_duplicate": blocked,
            "duplicate_ids_after": int(len(new) - len(set(new)))}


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
