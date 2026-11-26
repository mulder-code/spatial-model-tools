"""Adaptive lane bins: the unit that L1 niches are clustered on.

Each raster bin (obs/bin_x, obs/bin_y) is assigned to lanes `lane_width` bins wide in
four orientations:

    h1  lanes of fixed bin_x, cut top -> bottom        h2  half-lane offset, bottom -> top
    v1  lanes of fixed bin_y, cut left -> right        v2  half-lane offset, right -> left

Along each lane, a new lane bin starts every `target_counts` transcripts. Lane bins
therefore hold roughly equal counts, whatever the local density, and every raster bin
sits in four overlapping lane bins whose votes are later reconciled
(smtools.niches.consensus).

`lane_counts` builds the (lane bin x feature) count matrix in one streaming pass over
the h5ad. L1 clustering, template building and projection all bin through it, so
reference and new sections are always binned identically.
"""
from __future__ import annotations

import logging
import os

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

log = logging.getLogger(__name__)

ORIENTATIONS = ("h1", "h2", "v1", "v2")
LANE_COLUMNS = tuple(f"{o}_bin" for o in ORIENTATIONS)
_KEY = 1_000_000  # bin_x * _KEY + bin_y


def generate_bin_layout(bins: pd.DataFrame, sample: str, lane_width: int,
                        target_counts: float) -> pd.DataFrame:
    """Lane assignment for every raster bin.

    `bins` needs bin_x, bin_y and MIDCount (rows of the same bin are summed). Returns
    one row per raster bin with the four lane-bin ids (`<sample>_<ori>_<a>_<b>`) and
    their integer coordinates.
    """
    missing = {"bin_x", "bin_y", "MIDCount"} - set(bins.columns)
    if missing:
        raise ValueError(f"bins needs columns {missing}")
    half = lane_width // 2
    lay = bins[["bin_x", "bin_y", "MIDCount"]].groupby(["bin_x", "bin_y"], as_index=False)[
        "MIDCount"].sum()
    lay["h1_x"] = lay["bin_x"] // lane_width
    lay["h2_x"] = np.maximum(0, (lay["bin_x"] + half) // lane_width - 1)
    lay["v1_y"] = lay["bin_y"] // lane_width
    lay["v2_y"] = np.maximum(0, (lay["bin_y"] + half) // lane_width - 1)

    def cut(lane, along, ascending, name):
        t = lay.groupby([lane, along], as_index=False)["MIDCount"].sum()
        t = t.sort_values([lane, along], ascending=[True, ascending]).reset_index(drop=True)
        t[name] = t.groupby(lane)["MIDCount"].cumsum() // target_counts
        return lay.merge(t[[lane, along, name]], on=[lane, along], how="left")

    lay = cut("h1_x", "bin_y", True, "h1_y")
    lay = cut("h2_x", "bin_y", False, "h2_y")
    lay = cut("v1_y", "bin_x", True, "v1_x")
    lay = cut("v2_y", "bin_x", False, "v2_x")
    for c in ("bin_x", "bin_y", "h1_x", "h1_y", "h2_x", "h2_y", "v1_x", "v1_y", "v2_x", "v2_y"):
        lay[c] = lay[c].astype("int64")
    for o, a, b in (("h1", "h1_x", "h1_y"), ("h2", "h2_x", "h2_y"),
                    ("v1", "v1_x", "v1_y"), ("v2", "v2_x", "v2_y")):
        lay[f"{o}_bin"] = sample + f"_{o}_" + lay[a].astype(str) + "_" + lay[b].astype(str)
    return lay[["bin_x", "bin_y", *LANE_COLUMNS, "h1_x", "h1_y", "h2_x", "h2_y",
                "v1_x", "v1_y", "v2_x", "v2_y"]]


class Section:
    """Streaming access to one project h5ad (rows = detections, CSR X)."""

    def __init__(self, path, obs_filter: str | None = None):
        self.path = str(path)
        self.f = h5py.File(self.path, "r")
        f = self.f
        self.n_obs, self.n_var = (int(v) for v in f["X"].attrs["shape"])
        gi = f["var"].attrs.get("_index", "_index")
        self.var_index = _strings(f[f"var/{gi}"])
        self.gene_names = _strings(f["var/geneName"]) if "geneName" in f["var"] else self.var_index
        self.bin_x = f["obs/bin_x"][:].astype(np.int64)
        self.bin_y = f["obs/bin_y"][:].astype(np.int64)
        self.keep = np.ones(self.n_obs, bool)
        if obs_filter:
            if obs_filter not in f["obs"]:
                raise KeyError(f"{path}: obs filter column {obs_filter} not found")
            self.keep = f[f"obs/{obs_filter}"][:].astype(bool)
        self.ptr = f["X/indptr"][:]
        self.nnz = int(f["X/data"].shape[0])

    def close(self):
        self.f.close()

    def __enter__(self):
        return self

    def __exit__(self, *a):
        self.close()

    def chunks(self, chunk: int = 20_000_000):
        """Yield (row, column, value) for consecutive slices of the nonzeros."""
        dat, ind, ptr = self.f["X/data"], self.f["X/indices"], self.ptr
        for s in range(0, self.nnz, chunk):
            e = min(s + chunk, self.nnz)
            r0 = int(np.searchsorted(ptr, s, side="right") - 1)
            r1 = int(np.searchsorted(ptr, e, side="left"))
            rows = np.repeat(np.arange(r0, r1, dtype=np.int64), np.diff(ptr[r0:r1 + 1]))
            yield rows[(s - ptr[r0]):(e - ptr[r0])], ind[s:e], dat[s:e]

    def bin_totals(self) -> pd.DataFrame:
        """Counts per raster bin (rows outside the obs filter count as zero)."""
        spot = np.zeros(self.n_obs, np.float64)
        for r, _, w in self.chunks():
            spot += np.bincount(r, weights=w.astype(np.float64), minlength=self.n_obs)
        spot = np.where(self.keep, spot, 0.0)
        return pd.DataFrame({"bin_x": self.bin_x, "bin_y": self.bin_y, "MIDCount": spot})

    def read_obs_int(self, column: str) -> np.ndarray:
        o = self.f[f"obs/{column}"]
        if isinstance(o, h5py.Group):
            cats = np.array([int(float(_s(c))) for c in o["categories"][:]])
            codes = o["codes"][:]
            return np.where(codes >= 0, cats[np.maximum(codes, 0)], -1)
        v = o[:]
        if v.dtype.kind == "f":
            return np.where(np.isnan(v), -1, v).astype(np.int64)
        return v.astype(np.int64)


def _s(x):
    return x.decode() if isinstance(x, bytes) else str(x)


def _strings(ds):
    if isinstance(ds, h5py.Group):  # categorical
        cats = np.array([_s(c) for c in ds["categories"][:]])
        return cats[ds["codes"][:]]
    return np.array([_s(x) for x in ds[:]])


def layout_for(section: Section, sample: str, lane_width: int, target_counts: float,
               cache_csv: str | None = None) -> pd.DataFrame:
    """The section's lane layout, read from `cache_csv` if present, else generated and saved."""
    if cache_csv and os.path.exists(cache_csv):
        return pd.read_csv(cache_csv)
    lay = generate_bin_layout(section.bin_totals(), sample, lane_width, target_counts)
    if cache_csv:
        os.makedirs(os.path.dirname(cache_csv) or ".", exist_ok=True)
        lay.to_csv(cache_csv, index=False)
    return lay


def lane_counts(section: Section, layout: pd.DataFrame, feature_slots: np.ndarray | None = None,
                n_features: int | None = None, axis_mask: np.ndarray | None = None,
                fold_at: int = 150_000_000):
    """(lane bin x feature) counts for one section, in one pass.

    feature_slots  var index -> feature column, -1 to drop (default: identity, all genes)
    axis_mask      var index -> True if the gene counts toward `axis_totals`
    Returns dict(X=csr float32, lanes=lane ids, totals=all counts per lane,
                 axis_totals=counts on the axis per lane or None). Lanes with no counts are
    dropped. Several genes mapping to one feature are summed.
    """
    if feature_slots is None:
        feature_slots = np.arange(section.n_var)
        n_features = section.n_var
    key = section.bin_x * _KEY + section.bin_y
    lk = layout["bin_x"].to_numpy(np.int64) * _KEY + layout["bin_y"].to_numpy(np.int64)
    pos = pd.Series(np.arange(len(layout)), index=lk)
    slot = pos[~pos.index.duplicated()].reindex(key).to_numpy()
    inside = ~np.isnan(slot) & section.keep
    slot = np.where(inside, np.nan_to_num(slot, nan=0), 0).astype(np.int64)
    lab = np.concatenate([layout[c].astype(str).to_numpy() for c in LANE_COLUMNS])
    codes, uniq = pd.factorize(lab)
    lanes = codes.reshape(4, len(layout))
    nl = len(uniq)
    tot = np.zeros(nl, np.float64)
    tot_axis = np.zeros(nl, np.float64) if axis_mask is not None else None
    A = sp.csr_matrix((nl, n_features), dtype=np.float32)
    buf_r, buf_c, buf_d, nbuf = [], [], [], 0

    def fold(A):
        if not buf_d:
            return A
        A = (A + sp.coo_matrix((np.concatenate(buf_d), (np.concatenate(buf_r),
                                                         np.concatenate(buf_c))),
                               shape=(nl, n_features)).tocsr()).tocsr()
        buf_r.clear(), buf_c.clear(), buf_d.clear()
        return A

    for r, c, w in section.chunks():
        ok = inside[r]
        r, c, w = r[ok], c[ok], w[ok].astype(np.float32)
        sl = slot[r]
        wd = w.astype(np.float64)
        for j in range(4):
            tot += np.bincount(lanes[j][sl], weights=wd, minlength=nl)
        if tot_axis is not None:
            m = axis_mask[c]
            if m.any():
                for j in range(4):
                    tot_axis += np.bincount(lanes[j][sl[m]], weights=wd[m], minlength=nl)
        fs = feature_slots[c]
        m = fs >= 0
        if m.any():
            sl_, f_, w_ = sl[m], fs[m].astype(np.int32), w[m]
            for j in range(4):
                buf_r.append(lanes[j][sl_].astype(np.int32))
                buf_c.append(f_)
                buf_d.append(w_)
                nbuf += len(w_)
        if nbuf > fold_at:
            A = fold(A)
            nbuf = 0
    A = fold(A)
    A.sum_duplicates()
    keep = tot > 0
    return {"X": A[keep], "lanes": uniq[keep].astype(str), "totals": tot[keep],
            "axis_totals": tot_axis[keep] if tot_axis is not None else None}


def melt_layout(layout: pd.DataFrame) -> pd.DataFrame:
    """One row per (raster bin, lane bin): bin_x, bin_y, bin_ID."""
    return layout.melt(id_vars=["bin_x", "bin_y"], value_vars=list(LANE_COLUMNS),
                       var_name="t", value_name="bin_ID").drop(columns="t")
