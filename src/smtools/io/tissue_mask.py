"""Tissue mask from the cell segmentation that ships with BGI parquet exports.

Why not UMI density: within tissue, density varies more than the step from bare chip
to tissue, so no density threshold separates them (an Otsu cut keeps only the densest
layer). `cell_label` is non-zero where a detection falls inside a cell segmented from
the staining image, so "are there cells near here" is a tissue test that does not
depend on how dense the tissue is.

Bins match `smtools.io.gem` exactly (bin = x // bin_size, origin at the section's own
minimum), so the mask indexes a converted h5ad without re-conversion.

    mask = cell_mask_from_parquet(parquet)       # 2-D boolean grid + origin
    write_in_tissue(h5ad, mask)                  # adds obs/in_tissue, removes nothing
    drop_outside(h5ad)                           # optional: rewrite keeping in-tissue rows
"""
from __future__ import annotations

import logging
import os
from dataclasses import dataclass, field

import h5py
import numpy as np

log = logging.getLogger(__name__)


@dataclass
class TissueMask:
    mask: np.ndarray          # (H, W) bool, indexed [bin_x - ox, bin_y - oy]
    ox: int                   # origin, in bins
    oy: int
    bin_size: int
    in_cell: np.ndarray = field(repr=False, default=None)   # in-cell detections per bin
    umi: np.ndarray = field(repr=False, default=None)       # UMI per bin
    components: int = 0

    def stats(self) -> dict:
        occ = self.umi > 0
        kept = self.mask & occ
        return {"bins_kept": float(kept.sum() / max(occ.sum(), 1)),
                "umi_kept": float(self.umi[self.mask].sum() / max(self.umi.sum(), 1)),
                "components": int(self.components)}

    def save(self, path):
        np.savez_compressed(path, mask=self.mask, ox=self.ox, oy=self.oy, bin_size=self.bin_size)


def cell_mask_from_parquet(parquet, bin_size: int = 10, sigma: float = 10.0,
                           min_cell: float = 0.5, min_frac: float = 0.05) -> TissueMask:
    """Build the tissue mask for one BGI parquet section.

    sigma     Gaussian smoothing in bins (10 bins = 100 px = 50 um)
    min_cell  smoothed in-cell detections per bin needed to count as tissue
    min_frac  drop connected components smaller than this fraction of the largest
    """
    from scipy import ndimage as ndi

    from .stereo_parquet import scan_parquet

    x0 = y0 = x1 = y1 = None
    for b in scan_parquet(parquet, columns=["x", "y"]):
        x = b.column("x").to_numpy()
        y = b.column("y").to_numpy()
        x0 = x.min() if x0 is None else min(x0, x.min())
        x1 = x.max() if x1 is None else max(x1, x.max())
        y0 = y.min() if y0 is None else min(y0, y.min())
        y1 = y.max() if y1 is None else max(y1, y.max())
    ox, oy = int(x0) // bin_size, int(y0) // bin_size
    h, w = int(x1) // bin_size - ox + 1, int(y1) // bin_size - oy + 1
    cell = np.zeros(h * w, np.int64)
    umi = np.zeros(h * w, np.int64)
    for b in scan_parquet(parquet, columns=["x", "y", "umi_count", "cell_label"]):
        k = ((b.column("x").to_numpy() // bin_size) - ox) * w + \
            ((b.column("y").to_numpy() // bin_size) - oy)
        cell += np.bincount(k, weights=(b.column("cell_label").to_numpy() != 0),
                            minlength=h * w).astype(np.int64)
        umi += np.bincount(k, weights=b.column("umi_count").to_numpy(),
                           minlength=h * w).astype(np.int64)
    c = cell.reshape(h, w).astype(np.float32)
    u = umi.reshape(h, w)
    msk = ndi.gaussian_filter(c, sigma) > min_cell
    msk = ndi.binary_closing(msk, np.ones((7, 7)))
    msk = ndi.binary_fill_holes(msk)
    lab, nl = ndi.label(msk)
    if nl:
        sz = np.bincount(lab.ravel())
        sz[0] = 0
        msk = np.isin(lab, np.flatnonzero(sz >= min_frac * sz.max()))
    tm = TissueMask(msk, ox, oy, bin_size, c, u, int(nl))
    log.info("%s: %s", os.path.basename(str(parquet)), tm.stats())
    return tm


def plot_mask(tm: TissueMask, title: str, path):
    """Three panels: UMI density, in-cell detections with the mask outline, kept UMI."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    u, c, msk = tm.umi, tm.in_cell, tm.mask
    st = tm.stats()
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.4))
    ax[0].imshow(np.log10(np.ma.masked_where(u == 0, u) + 1), cmap="magma", origin="lower")
    ax[0].set_title(f"{title}\nUMI density")
    ax[1].imshow(np.log10(np.ma.masked_where(c == 0, c) + 1), cmap="viridis", origin="lower")
    ax[1].contour(msk, levels=[0.5], colors="red", linewidths=0.8)
    ax[1].set_title("in-cell detections + mask")
    ax[2].imshow(np.log10(np.ma.masked_where(~(msk & (u > 0)), u) + 1), cmap="magma", origin="lower")
    ax[2].set_title(f"kept: {st['bins_kept']:.0%} of bins, {st['umi_kept']:.0%} of UMI")
    for a in ax:
        a.invert_yaxis()
        a.set_xticks([])
        a.set_yticks([])
    fig.tight_layout()
    fig.savefig(path, dpi=120, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def _str_attr_list(attrs, key):
    return [c.decode() if isinstance(c, bytes) else str(c) for c in list(attrs.get(key, []))]


def write_in_tissue(h5ad, tm: TissueMask, column: str = "in_tissue") -> float:
    """Add obs/<column> (int8 0/1) to a converted h5ad. Nothing is removed.

    Returns the fraction of rows in tissue.
    """
    with h5py.File(h5ad, "r+") as f:
        bx = f["obs/bin_x"][:].astype(np.int64)
        by = f["obs/bin_y"][:].astype(np.int64)
        h, w = tm.mask.shape
        if bx.max() >= h or by.max() >= w or bx.min() < 0 or by.min() < 0:
            raise ValueError(f"{h5ad}: h5ad bins up to {bx.max()}x{by.max()} "
                             f"do not fit the mask grid {h}x{w}")
        v = tm.mask[bx, by].astype(np.int8)
        if column in f["obs"]:
            del f[f"obs/{column}"]
        d = f.create_dataset(f"obs/{column}", data=v, compression="gzip", compression_opts=1)
        d.attrs["encoding-type"] = "array"
        d.attrs["encoding-version"] = "0.2.0"
        co = _str_attr_list(f["obs"].attrs, "column-order")
        if column not in co:
            f["obs"].attrs["column-order"] = np.array(co + [column],
                                                      dtype=h5py.special_dtype(vlen=str))
    return float(v.mean())


def _sum_chunked(ds, chunk):
    n = ds.shape[0]
    return sum(int(ds[a:min(a + chunk, n)].astype(np.int64).sum()) for a in range(0, n, chunk))


def _copy_csr_rows(src, dst, keep, nk, gz, block=5_000_000):
    """Copy the rows of CSR group `src` where `keep` is true into the empty group `dst`."""
    ptr = src["indptr"][:]
    cnt = np.diff(ptr)
    keep_nnz = int(cnt[keep].sum())
    for k, v in src.attrs.items():
        dst.attrs[k] = v
    dst.attrs["shape"] = np.array([nk, int(src.attrs["shape"][1])], dtype=np.int64)
    d_data = dst.create_dataset("data", shape=(keep_nnz,), dtype=src["data"].dtype, **gz)
    d_ind = dst.create_dataset("indices", shape=(keep_nnz,), dtype=src["indices"].dtype, **gz)
    newptr = np.zeros(nk + 1, np.int64)
    newptr[1:] = np.cumsum(cnt[keep])
    dst.create_dataset("indptr", data=newptr.astype(src["indptr"].dtype), **gz)
    wpos = 0
    for a in range(0, keep.size, block):
        b = min(a + block, keep.size)
        km = keep[a:b]
        if not km.any():
            continue
        s0, s1 = int(ptr[a]), int(ptr[b])
        sel = np.repeat(km, cnt[a:b])
        dd = src["data"][s0:s1][sel]
        d_data[wpos:wpos + dd.size] = dd
        d_ind[wpos:wpos + dd.size] = src["indices"][s0:s1][sel]
        wpos += dd.size
    assert wpos == keep_nnz, (wpos, keep_nnz)
    return keep_nnz


def drop_outside(h5ad, column: str = "in_tissue", chunk: int = 20_000_000) -> dict:
    """Rewrite `h5ad` keeping only rows where obs/<column> is true.

    Writes `<h5ad>.new`, verifies it, and only then replaces the original, so a half
    written file can never take the place of a good one. Rows are sliced through
    indptr, so this stays correct for rows with more than one nonzero.
    """
    with h5py.File(h5ad, "r") as f:
        if column not in f["obs"]:
            raise KeyError(f"{h5ad}: no obs/{column}")
        keep = f[f"obs/{column}"][:].astype(bool)
        n, nk = keep.size, int(keep.sum())
        ptr = f["X/indptr"][:]
        before = _sum_chunked(f["X/data"], chunk)
    cnt = np.diff(ptr)
    keep_nnz = int(cnt[keep].sum())
    out = str(h5ad) + ".new"
    if os.path.exists(out):
        os.remove(out)
    gz = {"compression": "gzip", "compression_opts": 1}
    with h5py.File(h5ad, "r") as f, h5py.File(out, "w") as o:
        for k, v in f.attrs.items():
            o.attrs[k] = v
        for g in ("var", "uns", "varm", "obsp", "varp"):
            if g in f:
                f.copy(g, o)
        lay = o.create_group("layers")
        lay.attrs["encoding-type"] = "dict"
        lay.attrs["encoding-version"] = "0.1.0"
        _copy_csr_rows(f["X"], o.create_group("X"), keep, nk, gz)
        for k in (f["layers"] if "layers" in f else []):
            if f[f"layers/{k}"].attrs.get("encoding-type") == "csr_matrix":
                _copy_csr_rows(f[f"layers/{k}"], lay.create_group(k), keep, nk, gz)
            else:
                log.warning("%s: layer %s is not CSR and is not carried over", h5ad, k)
        og = o.create_group("obs")
        for k, v in f["obs"].attrs.items():
            og.attrs[k] = v
        idx = f["obs"].attrs.get("_index", "_index")
        for k in f["obs"]:
            if k in (idx, column):
                continue
            src = f[f"obs/{k}"]
            if isinstance(src, h5py.Group):  # categorical: slice codes, keep categories
                d = og.create_group(k)
                d.create_dataset("codes", data=src["codes"][:][keep], **gz)
                src.copy("categories", d)
            else:
                d = og.create_dataset(k, data=src[:][keep], **gz)
            for ak, av in src.attrs.items():
                d.attrs[ak] = av
        wid = max(10, len(str(nk)) + 1)
        di = og.create_dataset("_index", shape=(nk,), dtype=f"S{wid}")
        for a in range(0, nk, 10_000_000):
            b = min(a + 10_000_000, nk)
            di[a:b] = np.arange(a, b).astype(f"S{wid}")
        di.attrs["encoding-type"] = "string-array"
        di.attrs["encoding-version"] = "0.2.0"
        og.attrs["column-order"] = np.array(
            [c for c in _str_attr_list(og.attrs, "column-order") if c != column],
            dtype=h5py.special_dtype(vlen=str))
        if "obsm" in f:
            mg = o.create_group("obsm")
            for k, v in f["obsm"].attrs.items():
                mg.attrs[k] = v
            for k in f["obsm"]:
                d = mg.create_dataset(k, data=f[f"obsm/{k}"][:][keep], **gz)
                for ak, av in f[f"obsm/{k}"].attrs.items():
                    d.attrs[ak] = av
        if "tissue_mask" in o["uns"]:
            del o["uns/tissue_mask"]
        ds = o["uns"].create_dataset(
            "tissue_mask", data=f"rows with obs/{column} == 0 removed",
            dtype=h5py.special_dtype(vlen=str))
        ds.attrs["encoding-type"] = "string"
        ds.attrs["encoding-version"] = "0.2.0"
    with h5py.File(out, "r") as o:
        rn = int(o["X"].attrs["shape"][0])
        on = o["obs/bin_x"].shape[0] if "obs/bin_x" in o else rn
        nz = o["X/data"].shape[0]
        after = _sum_chunked(o["X/data"], chunk)
    ok = rn == nk and on == nk and nz == keep_nnz and 0 < after <= before
    if not ok:
        raise RuntimeError(f"verification failed; original kept, bad file left at {out}")
    os.replace(out, h5ad)
    return {"rows_before": n, "rows_after": nk, "counts_before": before, "counts_after": after}
