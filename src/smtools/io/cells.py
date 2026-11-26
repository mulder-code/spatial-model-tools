"""Import single-cell / single-nucleus data into the project cell h5ad.

    <experiments>/<project>/cell_h5ad/<sample_id>.h5ad
      X      raw counts, cells x genes, CSR. NEVER normalised: nuclei of different
             cell types differ in transcriptional activity, and library-size
             normalisation would erase that biology
      var    index = Ensembl gene id (geneID), column geneName
      obs    index = cell id; dataset, condition, sample_origin
      uns    sample_id, condition, sex, sample_origin, bias, free_text

Gene ids: sources keyed on symbols are mapped to Ensembl ids through a cached gene table
(geneID, geneName; first id per symbol). Genes without an Ensembl id are dropped, and so
are genes whose symbol starts with "mt-" (any case). The full mito/ribosomal gene pool is
applied later, by the analysis, not here.

Load protocols (`load_protocol` in design.json cell_samples):
    default          X = counts, var_names = symbols
    default_scanpy   raw.X = counts, var_names = symbols
    Linnarsson       X = counts, var_names = Ensembl ids, var['Gene'] = symbols
    BGI_ICH_C4       layers['counts'] = counts, var_names = symbols
Everything stays sparse.
"""
from __future__ import annotations

import logging
import os

import numpy as np
import pandas as pd
import scipy.sparse as sp

log = logging.getLogger(__name__)

PROTOCOLS = ("default", "default_scanpy", "Linnarsson", "BGI_ICH_C4")


def load_gene_table(path) -> pd.DataFrame:
    """Symbol -> Ensembl id, one id per symbol.

    A table with a `primary` column (smtools.reference.genes, HPA-priority) uses its
    primary rows; an older two-column table uses the first id listed per symbol.
    """
    t = pd.read_csv(path)
    if not {"geneID", "geneName"} <= set(t.columns):
        raise ValueError(f"{path}: gene table needs columns geneID, geneName")
    if "primary" in t.columns:
        t = t[t["primary"].astype(str).str.lower() == "true"]
    return t.drop_duplicates(subset="geneName", keep="first")


def _counts_and_genes(adata, protocol: str, gene_table: pd.DataFrame | None):
    """(cells x genes CSR counts, geneID array, geneName array), before filtering."""
    if protocol == "Linnarsson":
        X = adata.X
        gid = adata.var_names.to_numpy().astype(str)
        gname = adata.var["Gene"].astype(str).to_numpy()
    else:
        if protocol == "default":
            X = adata.X
        elif protocol == "default_scanpy":
            X = adata.raw.X
        elif protocol == "BGI_ICH_C4":
            X = adata.layers["counts"]
        else:
            raise ValueError(f"unknown load_protocol {protocol!r} (known: {PROTOCOLS})")
        if gene_table is None:
            raise ValueError(f"protocol {protocol} needs a gene table to map symbols to Ensembl ids")
        gname = adata.var_names.to_numpy().astype(str)
        m = pd.Series(gene_table["geneID"].to_numpy(), index=gene_table["geneName"].to_numpy())
        gid = m.reindex(gname).to_numpy().astype(object)
        gid = np.where(pd.isna(gid), gname, gid).astype(str)  # unmapped keep the symbol
    X = sp.csr_matrix(X)
    return X, gid, gname


def import_cell_sample(src, out_path, sample: dict, gene_table: pd.DataFrame | None = None,
                       drop_mt_prefix: bool = True) -> dict:
    """Convert one source file; `sample` is a design.json cell_samples entry."""
    import anndata

    protocol = sample.get("load_protocol", "default")
    ad = anndata.read_h5ad(src)
    X, gid, gname = _counts_and_genes(ad, protocol, gene_table)
    keep = np.char.startswith(gid.astype(str), "ENS")
    if drop_mt_prefix:
        keep &= ~np.char.startswith(np.char.lower(gname.astype(str)), "mt-")
    X = X[:, np.flatnonzero(keep)].tocsr()
    obs = pd.DataFrame({"dataset": sample["sample_id"],
                        "condition": sample.get("condition", ""),
                        "sample_origin": sample.get("sample_origin", "")},
                       index=pd.Index(ad.obs_names.astype(str), name="cell_id"))
    var = pd.DataFrame({"geneName": gname[keep]}, index=pd.Index(gid[keep], name="geneID"))
    out = anndata.AnnData(X=X, obs=obs, var=var)
    for k, default in (("sample_id", sample["sample_id"]), ("condition", ""), ("sex", ""),
                       ("sample_origin", ""), ("bias", ""), ("note", "")):
        out.uns["free_text" if k == "note" else k] = str(sample.get(k, default) or "")
    os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)
    out.write_h5ad(out_path, compression="gzip")
    s = {"sample": sample["sample_id"], "cells": int(out.n_obs), "genes": int(out.n_vars),
         "genes_dropped": int((~keep).sum()), "counts": float(X.sum()), "path": str(out_path)}
    log.info("%s", s)
    return s
