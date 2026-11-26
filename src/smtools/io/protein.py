"""Convert a Stereo-CITE protein .gem into a `<sample>_protein.h5ad` in the mRNA frame.

The project mRNA h5ad stores one row per detection, so protein is simply more
detections with antibody targets as vars. It cannot be a layer (a layer must match X's
shape) and it doesn't belong in obsm. It is written as a separate file, non-destructively.

Coordinates: the mRNA h5ad was shifted to start at 0 on import, so protein x/y get the
SAME shift as the mRNA section: spatial = protein_xy - (x_min, y_min) of that mRNA GEM.
Pass the shift explicitly, or let it be read from the mRNA h5ad's uns/coord_shift_x,y
(written by smtools.io.gem).
"""
from __future__ import annotations

import logging
import os

import h5py
import numpy as np
import pandas as pd

log = logging.getLogger(__name__)


def mrna_shift(mrna_h5ad):
    """(x_min, y_min) the mRNA h5ad was shifted by, from its uns."""
    with h5py.File(mrna_h5ad, "r") as f:
        if "uns/coord_shift_x" not in f:
            raise KeyError(f"{mrna_h5ad} records no coord_shift; pass x_min/y_min explicitly")
        return float(f["uns/coord_shift_x"][()]), float(f["uns/coord_shift_y"][()])


def protein_gem_to_h5ad(protein_gem, out_path, x_min=None, y_min=None, mrna_h5ad=None,
                        bin_size: int = 10, chunk: int = 5_000_000) -> dict:
    """Write the protein detections of `protein_gem` to `out_path` in the mRNA frame."""
    import anndata
    from scipy import sparse

    if x_min is None or y_min is None:
        if mrna_h5ad is None:
            raise ValueError("give x_min and y_min, or mrna_h5ad to read them from")
        x_min, y_min = mrna_shift(mrna_h5ad)
    parts = [c for c in pd.read_csv(protein_gem, sep="\t", comment="#", chunksize=chunk,
                                    usecols=["geneName", "x", "y", "MIDCount"],
                                    dtype={"geneName": "str", "x": np.int64, "y": np.int64,
                                           "MIDCount": np.int32})]
    df = pd.concat(parts, ignore_index=True)
    df["x"] = df["x"] - int(x_min)
    df["y"] = df["y"] - int(y_min)
    neg = (df["x"] < 0) | (df["y"] < 0)
    if neg.any():
        log.warning("dropping %d detections with negative coordinates after the shift",
                    int(neg.sum()))
        df = df.loc[~neg]
    targets = sorted(df["geneName"].unique())
    codes = pd.Categorical(df["geneName"], categories=targets).codes
    n = len(df)
    x = sparse.csr_matrix((df["MIDCount"].to_numpy(np.int32), (np.arange(n), codes)),
                          shape=(n, len(targets)))
    ad = anndata.AnnData(X=x)
    ad.var_names = targets
    ad.var["geneName"] = targets
    ad.obs_names = np.arange(n).astype(str)
    ad.obsm["spatial"] = df[["x", "y"]].to_numpy(np.float32)
    ad.obs["bin_x"] = (df["x"].to_numpy() // bin_size).astype(np.int32)
    ad.obs["bin_y"] = (df["y"].to_numpy() // bin_size).astype(np.int32)
    ad.uns["modality"] = "protein"
    ad.uns["bin_size"] = bin_size
    ad.uns["source_gem"] = os.path.basename(str(protein_gem))
    ad.uns["coord_shift_x"] = float(x_min)
    ad.uns["coord_shift_y"] = float(y_min)
    ad.write_h5ad(out_path, compression="gzip")
    summary = {"detections": n, "targets": len(targets), "counts": int(df["MIDCount"].sum()),
               "path": str(out_path)}
    log.info("%s", summary)
    return summary
