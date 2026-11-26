"""Turn an orthogroup source into the gene-level table cross-species label transfer uses.

An orthogroup is the right unit for cross-species projection: 1:1 orthologs throw away
every gene that duplicated in one lineage, while an orthogroup keeps the whole set, and
the feature becomes the GROUP, summed over whichever members each species has. That only
works if a gene belongs to exactly one orthogroup, which this module guarantees.

OUTPUT  one row per (species, gene): orthogroup, species, gene_id, gene_symbol,
        n_proteins, purity. `purity` is the fraction of the gene's proteins in the
        orthogroup it was assigned to (1.0 for gene-level sources). It is the only handle
        on how much a protein-level source had to be forced.

INPUT, three shapes, auto-detected
  1. OrthoFinder Orthogroups.tsv: Orthogroup + one column per species, members ", "-separated.
     Run OrthoFinder on ONE PROTEIN PER GENE; then every orthogroup is gene-level already.
  2. a wide csv with <species>ID columns plus an orthogroup column
  3. a long csv with columns orthogroup, species, gene_id

PROTEIN-LEVEL INPUT IS COLLAPSED, AND THAT COSTS SOMETHING. Ensembl protein ids are mapped
to genes through BioMart (cached), and each gene gets the orthogroup holding most of its
proteins. Measured on an all-isoform OrthoFinder run (121,766 human proteins): only 43.6%
of genes had all proteins in one orthogroup, median purity of template HVGs 0.64. The
report printed here makes that cost visible before anything is built on it.

    python -m smtools.reference.orthogroups --in SOURCE --out orthogroups_<name>.csv
        [--species human=hsapiens_gene_ensembl,...] [--min-purity 0]
"""
from __future__ import annotations

import argparse
import os
import subprocess

import pandas as pd

from . import writable_dir

DEFAULT_DATASETS = {"human": "hsapiens_gene_ensembl", "macaque": "mmulatta_gene_ensembl",
                    "marmoset": "cjacchus_gene_ensembl", "mouse": "mmusculus_gene_ensembl"}
PROT_PREFIX = ("ENSP", "ENSMMUP", "ENSCJAP", "ENSMUSP", "ENSRNOP", "ENSSSCP", "ENSBTAP")


def biomart_pep2gene(dataset: str, cache_dir) -> pd.DataFrame:
    """ensembl_peptide_id -> (gene id, symbol) for one species, cached on disk."""
    os.makedirs(cache_dir, exist_ok=True)
    fp = os.path.join(cache_dir, f"{dataset}_pep2gene.tsv")
    if not os.path.exists(fp):
        q = ('<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query>'
             '<Query virtualSchemaName="default" formatter="TSV" header="0" uniqueRows="1" '
             'count="" datasetConfigVersion="0.6">'
             f'<Dataset name="{dataset}" interface="default">'
             '<Attribute name="ensembl_gene_id"/><Attribute name="ensembl_peptide_id"/>'
             '<Attribute name="external_gene_name"/></Dataset></Query>')
        r = subprocess.run(["curl", "-sL", "--get", "-m", "900", "--data-urlencode",
                            f"query={q}", "https://www.ensembl.org/biomart/martservice"],
                           capture_output=True)
        if r.returncode != 0 or len(r.stdout) < 1000 or b"ERROR" in r.stdout[:400]:
            raise RuntimeError(f"BioMart fetch failed for {dataset}; put a TSV (gene id, "
                               f"protein id, symbol) at {fp} and rerun offline")
        with open(fp, "wb") as f:
            f.write(r.stdout)
    t = pd.read_csv(fp, sep="\t", header=None, names=["gene", "prot", "sym"], dtype=str)
    return t.dropna(subset=["prot"])


def read_source(path) -> pd.DataFrame:
    """Long (orthogroup, species, gene_id) from any of the three input shapes."""
    with open(path, "rb") as f:
        head = f.read(4096).decode("utf8", "replace").split("\n", 1)[0]
    if head.lower().startswith("orthogroup\t") or ("\t" in head and "Orthogroup" in head):
        w = pd.read_csv(path, sep="\t", dtype=str)
        idc = w.columns[0]
        long = w.melt(id_vars=[idc], var_name="species", value_name="members").dropna()
        long["gene_id"] = long["members"].str.split(r",\s*")
        long = long.explode("gene_id").rename(columns={idc: "orthogroup"})
    else:
        w = pd.read_csv(path, dtype=str)
        if {"orthogroup", "species", "gene_id"} <= set(w.columns.str.lower()):
            w.columns = [c.lower() for c in w.columns]
            long = w
        else:
            ogc = [c for c in w.columns if "orthogroup" in c.lower()]
            if not ogc:
                raise ValueError(f"no orthogroup column in {path}")
            parts = []
            for s in (c[:-2] for c in w.columns if c.endswith("ID") and c != ogc[0]):
                sub = w[[f"{s}ID", ogc[0]]].dropna().drop_duplicates()
                sub.columns = ["gene_id", "orthogroup"]
                sub["species"] = s
                parts.append(sub)
            long = pd.concat(parts, ignore_index=True)
    long = long[["orthogroup", "species", "gene_id"]].drop_duplicates()
    multi = long.groupby(["species", "gene_id"])["orthogroup"].nunique()
    if int((multi > 1).sum()):
        raise ValueError(f"{int((multi > 1).sum()):,} ids sit in more than one orthogroup; "
                         f"not an orthogroup partition")
    return long


def to_gene_level(long: pd.DataFrame, datasets: dict | None = None, cache_dir=None,
                  min_purity: float = 0.0) -> pd.DataFrame:
    datasets = datasets or DEFAULT_DATASETS
    cache_dir = cache_dir or os.path.join(writable_dir(), "_biomart")
    rows = []
    for s, sub in long.groupby("species"):
        first = str(sub["gene_id"].iloc[0])
        is_prot = first.startswith(PROT_PREFIX) and not first.startswith(
            tuple(p.replace("P", "G") for p in PROT_PREFIX))
        if not is_prot:
            rows.append(sub.assign(gene_symbol="", n_proteins=1, purity=1.0))
            print(f"  {s}: gene-level already, {len(sub):,} genes")
            continue
        key = s if s in datasets else s.lower()
        if key not in datasets:
            raise ValueError(f"{s} is protein-level but has no BioMart dataset configured")
        mp = biomart_pep2gene(datasets[key], cache_dir)
        j = sub.merge(mp, left_on="gene_id", right_on="prot", how="left")
        miss = j["gene"].isna().mean()
        j = j.dropna(subset=["gene"])
        cnt = j.groupby(["gene", "orthogroup"])["gene_id"].nunique().rename("n").reset_index()
        tot = cnt.groupby("gene")["n"].sum()
        top = cnt.sort_values("n", ascending=False).drop_duplicates("gene")
        sym = j.dropna(subset=["sym"]).drop_duplicates("gene").set_index("gene")["sym"]
        out = pd.DataFrame({"orthogroup": top["orthogroup"].to_numpy(), "species": s,
                            "gene_id": top["gene"].to_numpy(),
                            "gene_symbol": sym.reindex(top["gene"]).fillna("").to_numpy(),
                            "n_proteins": tot.reindex(top["gene"]).to_numpy(),
                            "purity": top["n"].to_numpy() / tot.reindex(top["gene"]).to_numpy()})
        print(f"  {s}: {len(sub):,} proteins -> {len(out):,} genes ({100*(1-miss):.1f}% mapped); "
              f"all isoforms in one orthogroup for {100*(out.purity == 1).mean():.1f}%, "
              f"median purity {out.purity.median():.2f}")
        rows.append(out)
    res = pd.concat(rows, ignore_index=True)
    if min_purity > 0:
        res = res[res["purity"] >= min_purity]
    return res


def coverage_report(res: pd.DataFrame) -> str:
    pv = res.pivot_table(index="orthogroup", columns="species", values="gene_id",
                         aggfunc="count").fillna(0)
    lines = [f"{len(pv):,} orthogroups with at least one gene"]
    for s in sorted(pv.columns):
        lines.append(f"  {s:<10} in {int((pv[s] > 0).sum()):,} orthogroups "
                     f"({100*(pv[s] > 0).mean():.1f}%), {int(pv[s].sum()):,} genes")
    allsp = (pv > 0).all(axis=1)
    lines.append(f"  holding every species: {int(allsp.sum()):,} ({100*allsp.mean():.1f}%)")
    return "\n".join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--in", dest="src", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--species", help="name=biomart_dataset,... for protein-level sources")
    ap.add_argument("--min-purity", type=float, default=0.0)
    a = ap.parse_args(argv)
    ds = dict(kv.split("=", 1) for kv in a.species.split(",")) if a.species else None
    long = read_source(a.src)
    print(f"source: {long.orthogroup.nunique():,} orthogroups, {len(long):,} memberships")
    res = to_gene_level(long, ds, min_purity=a.min_purity)
    print(coverage_report(res))
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    res.to_csv(a.out, index=False)
    print(f"wrote {a.out} ({len(res):,} rows)")


if __name__ == "__main__":
    main()
