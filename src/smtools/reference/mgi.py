"""Mouse symbol -> MGI feature type (gene_biotype_mouse.csv), the mouse analogue of HGNC.

Why a curated table and not a pattern: patterns guess at nomenclature, and the GO
annotation file is no substitute (mgi.gaf has no entry for Malat1, Meg3, Neat1, Norad,
Gas5 or Pvt1, so "absent from the GAF" lumps the most abundant brain lncRNAs in with
Gm#### predicted genes). MGI's marker list gives every marker an explicit Feature Type.

Source: https://www.informatics.jax.org/downloads/reports/MRK_List2.rpt (~75 MB);
column 7 Marker Symbol, 10 Marker Type, 11 Feature Type, 12 synonyms; restricted to
Marker Type Gene / Pseudogene. Synonyms are a fallback key (marked `synonym`) and never
override a direct symbol match.

    python -m smtools.reference.mgi [--rpt MRK_List2.rpt] [--out-dir DIR]
"""
from __future__ import annotations

import argparse
import os
import urllib.request

import pandas as pd

from . import writable_dir

URL = "https://www.informatics.jax.org/downloads/reports/MRK_List2.rpt"


def derive_biotypes(rpt_path) -> pd.DataFrame:
    rows, syn = {}, {}
    with open(rpt_path, errors="replace") as f:
        next(f)
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) < 12:
                continue
            s, mt, ft = c[6], c[9], c[10]
            if mt not in ("Gene", "Pseudogene"):  # skip TSS clusters, enhancers, QTLs ...
                continue
            ft = ft or ("Pseudogene" if mt == "Pseudogene" else mt)
            rows[s] = (ft, "symbol")
            for y in c[11].split("|"):
                if y and y not in syn:
                    syn[y] = (ft, "synonym")
    for k, v in syn.items():
        rows.setdefault(k, v)
    return pd.DataFrame([(k, v[0], v[1]) for k, v in sorted(rows.items())],
                        columns=["symbol", "feature_type", "match"])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--rpt")
    ap.add_argument("--out-dir")
    a = ap.parse_args(argv)
    out = a.out_dir or str(writable_dir())
    rpt = a.rpt or os.path.join(out, "MRK_List2.rpt")
    if not os.path.exists(rpt):
        print(f"downloading MGI marker list -> {rpt}", flush=True)
        urllib.request.urlretrieve(URL, rpt)
    df = derive_biotypes(rpt)
    df.to_csv(os.path.join(out, "gene_biotype_mouse.csv"), index=False)
    print(f"gene_biotype_mouse.csv: {len(df):,} symbols -> {out}")
    print(df.feature_type.value_counts().head(12).to_string())


if __name__ == "__main__":
    main()
