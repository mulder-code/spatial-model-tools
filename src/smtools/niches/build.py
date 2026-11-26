"""Build a niche template for sections that were labelled before (or outside) segment_l1.

template_from_sections   from labelled sections + their lane layouts, on the gene axis or
                         an ORTHOGROUP axis (for cross-species transfer). Redoes the S2
                         transform from raw counts; labels are read back from the sections
                         (majority per lane bin), so niches keep identity and numbering.
template_from_reference  from an old clustered lane-bin matrix (claude_spatial
                         S2_adaptive's combined_adata_raw.h5ad after clustering), with the
                         labels optionally taken from the sections themselves.

A segment_l1 run writes its own template; neither builder is needed for new runs.
"""
from __future__ import annotations

import logging
import os

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

from .consensus import lanes_from_bins
from .lanes import Section, lane_counts, layout_for
from .template import Template, Transform, fit

log = logging.getLogger(__name__)


def template_from_sections(sections: dict, out: str, layouts: dict | None = None,
                           column: str = "L1_region_cluster", lane_width: int = 10,
                           target_counts: float = 5000, n_comps: int = 50,
                           orthogroups=None, species: str = "human", og_key: str = "gene_id",
                           require_species=None, harmony: bool = True, seed: int = 0) -> Template:
    """sections {sample: h5ad}; layouts {sample: bins csv} (generated if missing).

    With `orthogroups` (csv: orthogroup, species, gene_id / gene_symbol / ncbi_id, odb),
    the feature axis is the orthogroup: counts of member genes are summed, and
    normalisation is within that axis.
    """
    import anndata

    layouts = layouts or {}
    if orthogroups is not None:
        o = pd.read_csv(orthogroups, dtype=str) if isinstance(orthogroups, str) else orthogroups
        if require_species:
            pv = o.pivot_table(index="orthogroup", columns="species", values="odb",
                               aggfunc="count").fillna(0)
            o = o[o["orthogroup"].isin(set(pv.index[(pv[list(require_species)] > 0).all(axis=1)]))]
        o = o[o["species"] == species].dropna(subset=[og_key])
        feats = np.array(sorted(o["orthogroup"].unique()))
        fpos = pd.Series(np.arange(len(feats)), index=feats)
        g2f = pd.Series(fpos.reindex(o["orthogroup"]).to_numpy(), index=o[og_key].to_numpy())
        g2f = g2f[~g2f.index.duplicated()]
    mats, bids, bats, labs, purs = [], [], [], [], []
    axis = None
    for s, path in sections.items():
        with Section(path) as sec:
            lay = layout_for(sec, s, lane_width, target_counts, layouts.get(s))
            if orthogroups is not None:
                key = sec.var_index if og_key in ("gene_id", "ncbi_id") else sec.gene_names
                slots = g2f.reindex(key).fillna(-1).to_numpy(np.int64)
                nf = len(feats)
                axis = feats
            else:
                if axis is None:
                    axis = sec.var_index
                pos = pd.Series(np.arange(len(axis)), index=axis)
                slots = pos.reindex(sec.var_index).fillna(-1).to_numpy(np.int64)
                nf = len(axis)
            r = lane_counts(sec, lay, slots, nf)
            lab = lanes_from_bins(sec, lay, column)
        al = lab.reindex(r["lanes"])
        ok = al["label"].notna().to_numpy() & (np.asarray(r["X"].sum(1)).ravel() > 0)
        mats.append(r["X"][ok])
        bids.append(r["lanes"][ok])
        bats.append(np.repeat(s, int(ok.sum())))
        labs.append(al["label"].to_numpy()[ok].astype(int))
        purs.append(al["purity"].to_numpy()[ok])
        log.info("%s: %d labelled lane bins", s, ok.sum())
    X = sp.vstack(mats, format="csr")
    ad = anndata.AnnData(X=X, obs=pd.DataFrame({"batch": pd.Categorical(np.concatenate(bats))},
                                               index=pd.Index(np.concatenate(bids), name="bin_ID")),
                         var=pd.DataFrame(index=pd.Index(np.asarray(axis).astype(str))))
    tr = fit(ad, target_counts, n_comps, "batch", seed=seed)
    tr.axis_features, tr.within_axis = np.asarray(axis).astype(str), True
    xh = np.zeros((0, 0), np.float32)
    if harmony:
        import harmonypy
        ho = harmonypy.run_harmony(ad.obsm["X_pca"].astype(np.float64), ad.obs[["batch"]].astype(str),
                                   ["batch"], max_iter_harmony=50, random_state=seed, verbose=False)
        xh = np.asarray(ho.Z_corr)
        xh = (xh if xh.shape[0] == ad.n_obs else xh.T).astype(np.float32)
    tpl = Template(transform=tr, X_pca=ad.obsm["X_pca"], labels=np.concatenate(labs).astype(str),
                   batch=ad.obs["batch"].astype(str).to_numpy(), bin_ID=ad.obs_names.to_numpy(),
                   X_pca_harmony=xh, purity=np.concatenate(purs).astype(np.float32),
                   params={"mode": "rebuilt from labelled sections on axis: "
                                   + ("orthogroup" if orthogroups is not None else "gene"),
                           "set_counts": float(target_counts), "lane_width": int(lane_width),
                           "gene_key": "orthogroup" if orthogroups is not None else "var_index",
                           "orthogroup_species": species if orthogroups is not None else None,
                           "samples": list(sections), "label_source": f"{column}, majority per lane bin"})
    tpl.save(out)
    return tpl


def template_from_reference(reference_h5ad: str, out: str, labels_from: dict | None = None,
                            column: str = "L1_region_cluster", lane_width: int = 10,
                            target_counts: float = 5000, chunk: int = 20_000_000) -> Template:
    """Freeze an old clustered lane-bin matrix (scaled X, varm/PCs, var/std, obs/leiden).

    labels_from {sample: (gem h5ad, bins csv)} takes the niche labels from the sections
    (majority per lane bin) instead of the matrix's own obs/leiden, which is not always
    the run that labelled the sections (on cerebellum_pons the two agree at ARI 0.31).
    """
    from .lanes import _strings

    f = h5py.File(reference_h5ad, "r")
    n, g = (int(v) for v in f["X"].attrs["shape"])
    genes = _strings(f[f"var/{f['var'].attrs.get('_index', '_index')}"])
    std = f["var/std"][:].astype(np.float64)
    std[std == 0] = 1.0
    PCs = f["varm/PCs"][:].astype(np.float64)
    dat, ind = f["X/data"], f["X/indices"]
    csum = np.zeros(g)
    for s in range(0, dat.shape[0], chunk):
        e = min(s + chunk, dat.shape[0])
        csum += np.bincount(ind[s:e], weights=dat[s:e].astype(np.float64), minlength=g)
    cmean = csum / n
    nv = min(3000, n)
    ptr = f["X/indptr"][:nv + 1]
    sub = sp.csr_matrix((dat[:ptr[-1]], ind[:ptr[-1]], ptr), shape=(nv, g)).toarray()
    xp = f["obsm/X_pca"][:nv].astype(np.float64)
    err = np.sqrt((((sub - cmean) @ PCs - xp) ** 2).mean()) / np.sqrt((xp ** 2).mean())
    if err > 1e-3:
        raise RuntimeError(f"the reference's X is not the matrix its PCA was fit on (rel rms {err:.3g})")
    labels = _strings(f["obs/leiden"])
    batch = _strings(f["obs/batch"])
    bin_id = _strings(f[f"obs/{f['obs'].attrs.get('_index', '_index')}"])
    xpca = f["obsm/X_pca"][:].astype(np.float32)
    xh = f["obsm/X_pca_harmony"][:].astype(np.float32) if "X_pca_harmony" in f["obsm"] \
        else np.zeros((0, 0), np.float32)
    vr = f["uns/pca/variance_ratio"][:]
    f.close()
    purity = np.ones(n, np.float32)
    keep = np.ones(n, bool)
    source = "reference obs/leiden"
    if labels_from:
        frames = []
        for s, (h5, bins) in labels_from.items():
            with Section(h5) as sec:
                frames.append(lanes_from_bins(sec, pd.read_csv(bins), column))
        r = pd.concat(frames)
        r = r[~r.index.duplicated()].reindex(bin_id)
        keep = r["label"].notna().to_numpy()
        if keep.mean() < 0.5:
            raise ValueError("fewer than half the reference lane bins match a section label; "
                             "the layouts are not the ones the reference was binned with")
        labels = r["label"].to_numpy()[keep].astype(int).astype(str)
        purity = r["purity"].to_numpy()[keep].astype(np.float32)
        source = f"{column} from the sections (majority per lane bin)"
    tr = Transform(genes=genes, std=std, cmean=cmean, PCs=PCs, target_sum=float(target_counts),
                   variance_ratio=vr)
    tpl = Template(transform=tr, X_pca=xpca[keep], labels=labels if labels_from else labels[keep],
                   batch=batch[keep], bin_ID=bin_id[keep],
                   X_pca_harmony=xh[keep] if xh.size else xh, purity=purity,
                   params={"mode": "frozen from a clustered reference matrix",
                           "reference": os.path.abspath(reference_h5ad),
                           "set_counts": float(target_counts), "lane_width": int(lane_width),
                           "gene_key": "var_index", "label_source": source,
                           "target_sum_source": "set_counts"})
    tpl.save(out)
    return tpl
