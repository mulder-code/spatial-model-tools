"""Reconcile the four lane-bin votes of every raster bin into one niche label.

A raster bin takes the label at least `min_votes` of its lane bins agree on. Bins
without such agreement take the most common label among their `fill_k` nearest
clearly-labelled bins.
"""
from __future__ import annotations

import os

import h5py
import numpy as np
import pandas as pd
from scipy.spatial import KDTree

from .lanes import Section, melt_layout


def create_consensus_bin(votes: pd.DataFrame, min_votes: int = 3, fill_k: int = 10,
                         label: str = "leiden", out: str = "L1_region_cluster") -> pd.DataFrame:
    """`votes`: one row per (bin_x, bin_y, lane vote) with an integer `label` column.

    Returns bin_x, bin_y, <out>, sorted by (bin_x, bin_y); -1 where nothing can be assigned.
    """
    v = votes[["bin_x", "bin_y", label]].copy()
    v[label] = pd.to_numeric(v[label], errors="coerce")
    v = v.dropna(subset=[label])
    v[label] = v[label].astype(int)
    grouped = v.groupby(["bin_x", "bin_y"])[label].apply(list).reset_index()
    lab = np.full(len(grouped), np.nan)
    for i, labels in enumerate(grouped[label].to_numpy()):
        u, c = np.unique(labels, return_counts=True)
        if c.max() >= min_votes:
            lab[i] = u[np.argmax(c)]
    df = grouped[["bin_x", "bin_y"]].copy()
    df[out] = lab
    clear = df.dropna(subset=[out]).copy()
    amb = df[df[out].isna()].copy()
    if not amb.empty and not clear.empty:
        k = min(fill_k, len(clear))
        _, idx = KDTree(clear[["bin_x", "bin_y"]].to_numpy()).query(
            amb[["bin_x", "bin_y"]].to_numpy(), k=k)
        nb = clear[out].to_numpy()[np.asarray(idx).reshape(len(amb), k)]

        def mode(a):
            u, c = np.unique(a, return_counts=True)
            return u[np.argmax(c)]

        amb[out] = np.apply_along_axis(mode, 1, nb)
    elif not amb.empty:
        amb[out] = -1
    res = pd.concat([clear, amb]).sort_values(["bin_x", "bin_y"]).reset_index(drop=True)
    res[out] = res[out].astype(int)
    return res


def bins_from_lanes(layout: pd.DataFrame, lane_labels: pd.Series, min_votes: int = 3,
                    fill_k: int = 10, confidence: pd.Series | None = None) -> pd.DataFrame:
    """Raster-bin labels from lane-bin labels (Series indexed by lane bin id)."""
    mel = melt_layout(layout)
    mel["leiden"] = lane_labels.reindex(mel["bin_ID"]).to_numpy()
    cons = create_consensus_bin(mel, min_votes, fill_k)
    if confidence is not None:
        mel["confidence"] = confidence.reindex(mel["bin_ID"]).to_numpy()
        cf = mel.groupby(["bin_x", "bin_y"], as_index=False)["confidence"].mean()
        cons = cons.merge(cf, on=["bin_x", "bin_y"], how="left")
    return cons


def lanes_from_bins(section: Section, layout: pd.DataFrame, column: str = "L1_region_cluster"):
    """Majority of a section's raster-bin labels within each lane bin.

    Returns a DataFrame indexed by bin_ID with `label` and `purity` (share of the
    lane bin's raster bins that carry the winning label).
    """
    lab = section.read_obs_int(column)
    cell = pd.DataFrame({"bin_x": section.bin_x, "bin_y": section.bin_y, "lab": lab})
    cell = cell[cell.lab >= 0].drop_duplicates(["bin_x", "bin_y"])
    mel = melt_layout(layout).merge(cell, on=["bin_x", "bin_y"], how="inner")
    if mel.empty:
        return pd.DataFrame(columns=["label", "purity"])
    cd, uq = pd.factorize(mel["bin_ID"].to_numpy())
    L = mel["lab"].to_numpy()
    w = int(L.max()) + 1
    cnt = np.bincount(cd * w + L, minlength=len(uq) * w).reshape(len(uq), w)
    return pd.DataFrame({"label": cnt.argmax(1), "purity": cnt.max(1) / cnt.sum(1)},
                        index=pd.Index(uq, name="bin_ID"))


def write_bin_labels(h5ad, cons: pd.DataFrame, column: str = "L1_region_cluster",
                     keep_previous: bool = True, uns: dict | None = None) -> dict:
    """Write raster-bin labels into obs/<column> of a project h5ad, in place.

    Rows whose bin has no label get -1. An existing column is kept as
    `<column>_prev` (one level) when keep_previous is set. Only obs/<column>,
    obs/<column>_prev, obs column-order and the given uns keys change.
    """
    with h5py.File(h5ad, "r+") as f:
        bx = f["obs/bin_x"][:].astype(np.int64)
        by = f["obs/bin_y"][:].astype(np.int64)
        key = bx * 1_000_000 + by
        ck = cons["bin_x"].to_numpy(np.int64) * 1_000_000 + cons["bin_y"].to_numpy(np.int64)
        s = pd.Series(cons[column].to_numpy(np.int64), index=ck)
        v = s[~s.index.duplicated()].reindex(key).fillna(-1).to_numpy(np.int64).astype(np.int32)
        obs = f["obs"]
        if column in obs:
            if keep_previous:
                prev = f"{column}_prev"
                if prev in obs:
                    del obs[prev]
                obs.move(column, prev)
            else:
                del obs[column]
        d = obs.create_dataset(column, data=v, compression="gzip", compression_opts=1)
        d.attrs["encoding-type"] = "array"
        d.attrs["encoding-version"] = "0.2.0"
        co = [x.decode() if isinstance(x, bytes) else str(x)
              for x in list(obs.attrs.get("column-order", []))]
        for c in (column, f"{column}_prev"):
            if c in obs and c not in co:
                co.append(c)
        obs.attrs["column-order"] = np.array(co, dtype=h5py.special_dtype(vlen=str))
        for k, val in (uns or {}).items():
            if k in f["uns"]:
                del f[f"uns/{k}"]
            ds = f["uns"].create_dataset(k, data=val)
            ds.attrs["encoding-type"] = "string" if isinstance(val, str) else "numeric-scalar"
            ds.attrs["encoding-version"] = "0.2.0"
    labelled = v >= 0
    return {"rows": int(len(v)), "rows_labelled": int(labelled.sum()),
            "path": os.path.abspath(str(h5ad))}
