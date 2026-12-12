"""The frozen S2 transform, and the niche TEMPLATE file built from it.

The transform that turns lane-bin counts into the PCA embedding L1 clusters in is

    X_pca = ( clip( log1p(count / den * target_sum) / std , max_value ) - cmean ) @ PCs

    den       the lane bin's total counts (or its counts on the feature axis, for an
              orthogroup template: normalisation "within the feature axis")
    std       per-gene std used by scale(zero_center=False); no mean is subtracted there
    cmean     column means of the SCALED matrix: the centring sc.tl.pca applies but does
              not save. It is recomputed exactly; dropping it gives an error larger than
              the signal (rms 2.98 vs signal 2.30, measured on a human brain set)
    PCs       loadings, genes x n_comps

target_sum is passed explicitly (= target_counts), so the transform is fully defined by
what the template stores. Harmony and Leiden are NOT invertible: projection refits
harmony and transfers labels by kNN (smtools.niches.project).

The template .npz keeps the key layout of claude_spatial's S2_template.py, so templates
written by either tool are read by both.
"""
from __future__ import annotations

import json
import logging
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp

log = logging.getLogger(__name__)


@dataclass
class Transform:
    genes: np.ndarray          # template feature ids (after HVG selection)
    std: np.ndarray
    cmean: np.ndarray
    PCs: np.ndarray            # (n_genes, n_comps)
    target_sum: float
    max_value: float = 10.0
    variance_ratio: np.ndarray = field(default_factory=lambda: np.zeros(0))
    axis_features: np.ndarray | None = None   # full pre-HVG feature axis (orthogroup templates)
    within_axis: bool = False                 # normalise within the feature axis

    def apply(self, A: sp.csr_matrix, den: np.ndarray, present: np.ndarray | None = None):
        """A: lanes x template genes (raw counts); den: per-lane normalisation total."""
        A = sp.csr_matrix(A, dtype=np.float64)
        A = A.multiply((self.target_sum / den)[:, None]).tocsr()
        A.data = np.log1p(A.data)
        A = A.multiply((1.0 / self.std)[None, :]).tocsr()
        A.data = np.minimum(A.data, self.max_value)
        cm = self.cmean if present is None else self.cmean * present
        return np.asarray(A @ self.PCs - cm @ self.PCs)


def fit(adata, target_sum: float, n_comps: int = 50, hvg_batch_key: str | None = "batch",
        hvg_genes=None, max_value: float = 10.0, seed: int = 0):
    """Run the S2 chain on raw counts (in place) and return the frozen Transform.

    normalize_total(target_sum) -> log1p -> highly_variable_genes(batch_key, subset)
    [or subset to `hvg_genes`] -> scale(max_value, zero_center=False) -> pca(arpack).
    Checks that the frozen transform reproduces the stored X_pca.
    """
    import scanpy as sc

    sc.pp.normalize_total(adata, target_sum=target_sum)
    sc.pp.log1p(adata)
    if hvg_genes is None:
        sc.pp.highly_variable_genes(adata, batch_key=hvg_batch_key, subset=True)
    else:
        adata._inplace_subset_var(np.isin(adata.var_names, list(hvg_genes)))
    sc.pp.scale(adata, max_value=max_value, zero_center=False)
    n_comps = min(n_comps, adata.n_vars - 1, adata.n_obs - 1)
    sc.tl.pca(adata, n_comps=n_comps, svd_solver="arpack", random_state=seed)
    X = adata.X.tocsr() if sp.issparse(adata.X) else sp.csr_matrix(adata.X)
    cmean = np.asarray(X.sum(axis=0)).ravel() / X.shape[0]
    std = adata.var["std"].to_numpy(np.float64).copy()
    std[std == 0] = 1.0
    PCs = adata.varm["PCs"][:, :n_comps].astype(np.float64)
    n = min(3000, X.shape[0])
    err = np.sqrt((((X[:n].toarray() - cmean) @ PCs - adata.obsm["X_pca"][:n]) ** 2).mean())
    sig = np.sqrt((adata.obsm["X_pca"][:n] ** 2).mean())
    if sig > 0 and err / sig > 1e-3:
        raise RuntimeError(f"frozen transform does not reproduce X_pca (relative rms {err/sig:.3g})")
    log.info("transform: %d genes, %d comps, self-check relative rms %.2g",
             adata.n_vars, n_comps, err / max(sig, 1e-12))
    return Transform(genes=adata.var_names.to_numpy().astype(str), std=std, cmean=cmean,
                     PCs=PCs, target_sum=float(target_sum), max_value=max_value,
                     variance_ratio=np.asarray(adata.uns["pca"]["variance_ratio"][:n_comps]))


@dataclass
class Template:
    transform: Transform
    X_pca: np.ndarray            # reference lane bins in PCA space
    labels: np.ndarray           # niche label per reference lane bin (str of int)
    batch: np.ndarray            # sample per reference lane bin
    bin_ID: np.ndarray
    X_pca_harmony: np.ndarray = field(default_factory=lambda: np.zeros((0, 0), np.float32))
    purity: np.ndarray | None = None
    symbols: np.ndarray | None = None
    params: dict = field(default_factory=dict)

    def save(self, path):
        t = self.transform
        p = dict(self.params)
        p.update(n_bins=int(len(self.labels)), n_genes=int(len(t.genes)),
                 n_comps=int(t.PCs.shape[1]), max_value=float(t.max_value),
                 zero_center_scale=False, target_sum=float(t.target_sum),
                 clusters=sorted({str(x) for x in self.labels}, key=lambda x: int(x)))
        p.setdefault("target_sum_source", "target_counts")
        if t.within_axis:
            p["normalisation"] = "within the feature axis, not the whole transcriptome"
        np.savez_compressed(
            path, genes=t.genes.astype(str),
            symbols=(self.symbols if self.symbols is not None
                     else np.array([""] * len(t.genes))).astype(str),
            std=t.std, cmean=t.cmean, PCs=t.PCs, variance_ratio=t.variance_ratio,
            X_pca=self.X_pca.astype(np.float32),
            X_pca_harmony=self.X_pca_harmony.astype(np.float32),
            leiden=self.labels.astype(str), leiden_ref=self.labels.astype(str),
            purity=(self.purity if self.purity is not None
                    else np.ones(len(self.labels), np.float32)).astype(np.float32),
            batch=self.batch.astype(str), bin_ID=self.bin_ID.astype(str),
            axis_features=(t.axis_features.astype(str) if t.axis_features is not None
                           else np.array([], dtype=str)),
            params=json.dumps(p))

    @classmethod
    def load(cls, path) -> "Template":
        T = np.load(path, allow_pickle=True)
        P = json.loads(str(T["params"]))
        s = lambda k: np.array([str(x) for x in T[k]])  # noqa: E731
        axis = s("axis_features") if "axis_features" in T.files and T["axis_features"].size else None
        tr = Transform(genes=s("genes"), std=T["std"].astype(np.float64),
                       cmean=T["cmean"].astype(np.float64), PCs=T["PCs"].astype(np.float64),
                       target_sum=float(P["target_sum"]), max_value=float(P.get("max_value", 10.0)),
                       variance_ratio=T["variance_ratio"].astype(np.float64),
                       axis_features=axis,
                       within_axis="within the feature axis" in str(P.get("normalisation", "")))
        return cls(transform=tr, X_pca=T["X_pca"].astype(np.float32), labels=s("leiden"),
                   batch=s("batch"), bin_ID=s("bin_ID"),
                   X_pca_harmony=T["X_pca_harmony"].astype(np.float32),
                   purity=T["purity"] if "purity" in T.files else None,
                   symbols=s("symbols") if "symbols" in T.files else None, params=P)
