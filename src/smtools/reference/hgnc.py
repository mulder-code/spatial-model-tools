"""Build the mitochondrial/ribosomal exclusion list from HGNC, and cache it.

WHY NOT JUST A REGEX. Symbol patterns are guesses about nomenclature, and this
project has now hit real errors in both directions:
    RPS6KA1/RPS6KB1  S6 kinases            -- pattern excluded them, wrongly
    MTTP             triglyceride transfer -- pattern excluded it, wrongly
    RPS19BP1         S19 BINDING protein   -- pattern read it as a pseudogene
    RPL22L1 RPL26L1  real ribosomal        -- pattern missed them (two trailing
    RPL36AL RPL7L1                            characters after the number)
    RPS4Y1
HGNC curates the answer, and usefully separates "Ribosome biogenesis factors"
and "Ribosomal protein S6 kinase family" into their own groups, so the
distinctions this project had to hand-code are made upstream by people who
maintain them.

WHAT THIS TAKES FROM HGNC (source: hgnc_complete_set.txt)
  gene_group  in  L/S ribosomal proteins, the three mitochondrial ribosomal
                  protein groups, and the 5S/5.8S/18S/28S/45S rRNA groups
  location    ==  mitochondria                  -> mitochondrially ENCODED genes
  locus_type  ==  RNA, ribosomal
  pseudogenes whose NAME says "ribosomal" or "mitochondrially encoded"
              -- HGNC's curated groups cover functional genes only, and 856 of
              the pseudogenes in the pons panel sit outside them

WHAT IT DOES NOT COVER, and why the pattern is still used as a supplement:
  - symbols absent from HGNC entirely (the literal 5S_rRNA / 5_8S_rRNA names,
    and some MT pseudogenes): 178 of 862 in the pons panel
  - non-human species -- HGNC is human nomenclature. For mouse/zebrafish/fly the
    pattern in gene_pool.py carries the load until an equivalent table (MGI,
    ZFIN) is added here.

DELIBERATE DISAGREEMENT WITH HGNC: RACK1 is excluded here although HGNC groups
it under "WD repeat domain containing / SSU processome" rather than with the
ribosomal proteins. It is a structural component of the 40S subunit, so by
"ribosomal gene product" it belongs in the list. Remove it from ALIAS_KEEP below
to follow HGNC instead.

Usage: python -m smtools.reference.hgnc [--hgnc hgnc_complete_set.txt] [--out-dir DIR]
       writes gene_pool_human.csv and gene_locus_human.csv. Without --hgnc the HGNC
       complete set (~15 MB, CC0) is downloaded into the reference folder first.
"""
from __future__ import annotations

import argparse
import os
import urllib.request

import pandas as pd

from . import writable_dir

HGNC_URL = ("https://storage.googleapis.com/public-download-files/hgnc/"
            "tsv/tsv/hgnc_complete_set.txt")
COLUMNS = ["hgnc_id", "symbol", "name", "locus_group", "locus_type", "location",
           "gene_group", "ensembl_gene_id"]

RIBO_GROUPS = [
    "L ribosomal proteins",
    "S ribosomal proteins",
    "Mitochondrial ribosomal proteins",
    "Large subunit mitochondrial ribosomal proteins",
    "Small subunit mitochondrial ribosomal proteins",
    "5S ribosomal RNAs",
    "5.8S ribosomal RNAs",
    "18S ribosomal RNAs",
    "28S ribosomal RNAs",
    "Ribosomal 45S rRNA genes outside of clusters",
]
# HGNC groups that must NOT be swept in, listed so the intent is explicit
RIBO_GROUPS_EXCLUDED_ON_PURPOSE = [
    "Ribosome biogenesis factors",
    "Large ribosomal subunit biogenesis complex",
    "Ribosomal protein S6 kinase family",
]
# structural ribosome components HGNC does not put in a ribosomal group
ALIAS_KEEP = ["RACK1"]
# HGNC-verified NON-ribosomal genes a symbol pattern gets wrong
KNOWN_FALSE_POSITIVES = ["RPS19BP1", "RPS6KA1", "RPS6KA2", "RPS6KB1", "RPS6KB2",
                         "MTTP", "MTOR", "RPTOR", "CHCHD10"]



def read_hgnc(path=None) -> pd.DataFrame:
    """The HGNC complete set; downloaded into the reference folder if `path` is not given."""
    if path is None:
        path = writable_dir() / "hgnc_complete_set.txt"
        if not os.path.exists(path) or os.path.getsize(path) < 1_000_000:
            print(f"downloading HGNC complete set -> {path}", flush=True)
            urllib.request.urlretrieve(HGNC_URL, path)
    return pd.read_csv(path, sep="\t", low_memory=False, usecols=COLUMNS)


def derive_gene_pool(h):
    gg = h.gene_group.fillna("").astype(str)
    in_group = gg.apply(lambda v: any(g in [p.strip() for p in v.split("|")]
                                      for g in RIBO_GROUPS))
    is_mito = h.location.astype(str).str.contains("mitochond", case=False, na=False)
    is_rrna = h.locus_type.astype(str).eq("RNA, ribosomal")
    nm = h.name.fillna("").astype(str).str.lower()
    # "contains ribosomal" is too loose: it takes RIMKLBP2 (RIMKLB = "ribosomal
    # MODIFICATION protein rimK like") and RRP7BP ("ribosomal RNA PROCESSING 7"),
    # which are modification and biogenesis factors, not ribosome components.
    # Require the phrase that names a component, and veto the process words.
    is_component_name = (nm.str.contains("ribosomal protein")
                         | nm.str.contains("mitochondrially encoded")
                         | nm.str.contains(r"\d+s ribosomal rna", regex=True))
    not_process = ~nm.str.contains(
        "processing|modification|biogenesis|binding|kinase|assembly|maturation")
    is_ps = h.locus_type.astype(str).eq("pseudogene") & is_component_name & not_process
    keep_alias = h.symbol.astype(str).isin(ALIAS_KEEP)

    reason = pd.Series("", index=h.index, dtype=object)
    for mask, label in ((in_group, "ribosomal_protein_group"),
                        (is_mito, "mitochondrially_encoded"),
                        (is_rrna, "rRNA"),
                        (is_ps, "pseudogene_by_name"),
                        (keep_alias, "structural_component_not_grouped_by_hgnc")):
        reason = reason.mask(mask & reason.eq(""), label)

    sel = in_group | is_mito | is_rrna | is_ps | keep_alias
    sel &= ~h.symbol.astype(str).isin(KNOWN_FALSE_POSITIVES)
    # category lets a run switch MT and ribosomal independently; without it the
    # reference would drop both whatever the caller asked for
    cat = pd.Series("ribosomal", index=h.index, dtype=object)
    cat = cat.mask(is_mito, "mito")
    cat = cat.mask(is_ps & nm.str.contains("mitochondrially encoded"), "mito")
    out = h.loc[sel, ["symbol", "ensembl_gene_id", "name", "locus_type",
                      "location", "gene_group"]].copy()
    out["reason"] = reason[sel]
    out["category"] = cat[sel]
    return out.sort_values(["reason", "symbol"]).reset_index(drop=True)



def derive_locus(h) -> pd.DataFrame:
    """symbol -> locus_group, locus_type, gene_group (gene_locus_human.csv)."""
    return h[["symbol", "locus_group", "locus_type", "gene_group"]].sort_values(
        "symbol").reset_index(drop=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description="Build human reference tables from HGNC")
    ap.add_argument("--hgnc", help="local hgnc_complete_set.txt (else downloaded)")
    ap.add_argument("--out-dir", default=None)
    a = ap.parse_args(argv)
    out = a.out_dir or str(writable_dir())
    os.makedirs(out, exist_ok=True)
    h = read_hgnc(a.hgnc)
    print(f"HGNC records: {len(h):,}")
    d = derive_gene_pool(h)
    d.to_csv(os.path.join(out, "gene_pool_human.csv"), index=False)
    print(f"gene_pool_human.csv: {len(d):,} symbols")
    print(d.groupby(["category", "reason"]).size().to_string())
    derive_locus(h).to_csv(os.path.join(out, "gene_locus_human.csv"), index=False)
    print(f"gene_locus_human.csv: {len(h):,} symbols -> {out}")


if __name__ == "__main__":
    main()
