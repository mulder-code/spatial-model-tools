"""L1 niche segmentation: cluster adaptive lane bins across sections, write L1_region_cluster.

    lane bins (smtools.niches.lanes, one pass per section)
      -> gene axis = genes measured in EVERY section
      -> normalize_total(target_counts) -> log1p -> HVG -> scale -> PCA   (frozen Transform)
      -> harmony (batch = section)
      -> Leiden                              mode "basic": on every lane bin
         Leiden on a 1/downsample subsample, kNN to every lane bin      mode "large"
      -> consensus of the four lane votes per raster bin -> obs/L1_region_cluster

Mode "large" is for many sections (it was built for the 55-section mouse stroke set). HVGs
are chosen per sub-batch (sections split round-robin by condition, x orientation) and
intersected, and the graph steps run on a subsample. Its transform is the same as
"basic", so every run, either mode, can be frozen into a template.

Every run writes <out_dir>/: template.npz (for label transfer into new sections),
labels/<sample>_L1.csv, lanes/<sample>_bins.csv, figures, qc.json and run.json (the
parameters used). The template carries the labels as written into the sections
(majority per lane bin), so projection uses the same vocabulary as the sections.
"""
from __future__ import annotations

import datetime
import json
import logging
import os
import time
from collections import defaultdict

import numpy as np
import pandas as pd
import scipy.sparse as sp

from .consensus import bins_from_lanes, write_bin_labels
from .lanes import ORIENTATIONS, Section, lane_counts, layout_for, melt_layout
from .template import Template, fit

log = logging.getLogger(__name__)

DEFAULTS = {"lane_width": 10, "target_counts": 5000, "resolution": 0.8, "mode": "basic",
            "n_comps": 50, "n_neighbors": 15, "harmony_max_iter": 50, "seed": 0,
            "min_votes": 3, "fill_k": 10, "column": "L1_region_cluster", "obs_filter": None,
            "stability_seeds": 5,
            "large": {"n_batches": 2, "downsample": 10, "knn_k": 15, "harmony_max_iter": 20}}


def resolve_params(p: dict | None) -> dict:
    out = json.loads(json.dumps(DEFAULTS))
    for k, v in (p or {}).items():
        if k == "large":
            out["large"].update(v)
        elif k != "note":
            out[k] = v
    if out["mode"] not in ("basic", "large"):
        raise ValueError(f"l1 mode must be basic or large, not {out['mode']!r}")
    return out


def _lanes_from_cons(layout, cons, column):
    mel = melt_layout(layout).merge(cons[["bin_x", "bin_y", column]], on=["bin_x", "bin_y"])
    mel = mel[mel[column] >= 0]
    cd, uq = pd.factorize(mel["bin_ID"].to_numpy())
    L = mel[column].to_numpy()
    w = int(L.max()) + 1
    cnt = np.bincount(cd * w + L, minlength=len(uq) * w).reshape(len(uq), w)
    return pd.DataFrame({"label": cnt.argmax(1), "purity": cnt.max(1) / cnt.sum(1)},
                        index=pd.Index(uq, name="bin_ID"))


def segment_l1(sections: dict, out_dir: str, params: dict | None = None,
               conditions: dict | None = None, write: bool = True) -> dict:
    """Run L1 on `sections` ({sample: h5ad path}). Returns the qc dict.

    write=False computes everything (including the template and label csvs) but leaves
    the h5ad files untouched.
    """
    import anndata
    import scanpy as sc
    import scanpy.external as sce

    p = resolve_params(params)
    t0 = time.time()
    os.makedirs(os.path.join(out_dir, "lanes"), exist_ok=True)
    os.makedirs(os.path.join(out_dir, "labels"), exist_ok=True)
    samples = list(sections)
    conditions = conditions or {}

    # ---- common gene axis: genes measured in every section
    secs = {s: Section(sections[s], p["obs_filter"]) for s in samples}
    first = secs[samples[0]].var_index
    common = set(first)
    for s in samples[1:]:
        common &= set(secs[s].var_index)
    axis = np.array([g for g in first if g in common])
    pos = pd.Series(np.arange(len(axis)), index=axis)
    log.info("%d sections, %d genes measured in all of them", len(samples), len(axis))

    # ---- lane bins and counts
    mats, lanes, batch, layouts = [], [], [], {}
    for s in samples:
        sec = secs[s]
        lay = layout_for(sec, s, p["lane_width"], p["target_counts"],
                         os.path.join(out_dir, "lanes", f"{s}_bins.csv"))
        layouts[s] = lay
        slots = pos.reindex(sec.var_index).fillna(-1).to_numpy(np.int64)
        r = lane_counts(sec, lay, slots, len(axis))
        keep = np.asarray(r["X"].sum(axis=1)).ravel() > 0
        mats.append(r["X"][keep])
        lanes.append(r["lanes"][keep])
        batch.append(np.repeat(s, int(keep.sum())))
        log.info("  %s: %d raster bins -> %d lane bins [%.0fs]", s, len(lay), keep.sum(),
                 time.time() - t0)
        sec.close()
    X = sp.vstack(mats, format="csr")
    del mats
    obs = pd.DataFrame({"batch": pd.Categorical(np.concatenate(batch)),
                        "condition": pd.Categorical([str(conditions.get(b, "")) for b in
                                                     np.concatenate(batch)])},
                       index=pd.Index(np.concatenate(lanes), name="bin_ID"))
    ad = anndata.AnnData(X=X, obs=obs, var=pd.DataFrame(index=pd.Index(axis, name="gene")))
    log.info("lane matrix %d x %d, %d nonzeros", *ad.shape, ad.X.nnz)

    # ---- transform (+ HVG choice), harmony, graph
    qc = {"mode": p["mode"], "n_sections": len(samples), "n_genes_axis": int(len(axis)),
          "n_lane_bins": int(ad.n_obs)}
    if p["mode"] == "basic":
        tr = fit(ad, p["target_counts"], p["n_comps"], "batch", seed=p["seed"])
        hiter = p["harmony_max_iter"]
    else:
        hvg = _large_mode_hvgs(ad, samples, conditions, p)
        qc["hvg_consensus"] = len(hvg)
        tr = fit(ad, p["target_counts"], p["n_comps"], hvg_genes=hvg, seed=p["seed"])
        hiter = p["large"]["harmony_max_iter"]
    tr.axis_features, tr.within_axis = axis, True
    sce.pp.harmony_integrate(ad, key="batch", max_iter_harmony=hiter,
                             random_state=p["seed"], verbose=False)
    if p["mode"] == "basic":
        sc.pp.neighbors(ad, use_rep="X_pca_harmony", n_neighbors=p["n_neighbors"],
                        random_state=p["seed"])
        sc.tl.umap(ad, random_state=p["seed"])
        sc.tl.leiden(ad, p["resolution"], flavor="igraph", n_iterations=2, directed=False,
                     random_state=p["seed"])
        graph = ad
    else:
        graph = _large_mode_cluster(ad, p)
    log.info("%d niches [%.1f min]", ad.obs["leiden"].nunique(), (time.time() - t0) / 60)
    if p["stability_seeds"]:
        qc["stability"] = leiden_stability(graph, p["resolution"], p["seed"],
                                           p["stability_seeds"])

    # ---- consensus per raster bin, write, collect template labels
    lane_lab = ad.obs["leiden"].astype(int)
    tlab = []
    qc["samples"] = {}
    for s in samples:
        cons = bins_from_lanes(layouts[s], lane_lab, p["min_votes"], p["fill_k"])
        cons = cons.rename(columns={"L1_region_cluster": p["column"]})
        cons.to_csv(os.path.join(out_dir, "labels", f"{s}_L1.csv"), index=False)
        tlab.append(_lanes_from_cons(layouts[s], cons, p["column"]))
        info = {"raster_bins": int(len(cons)),
                "niche_shares": {int(k): float(v) for k, v in
                                 cons[p["column"]].value_counts(normalize=True).sort_index().items()}}
        if write:
            info["written"] = write_bin_labels(sections[s], cons, p["column"],
                                               uns={"L1_run": os.path.abspath(out_dir)})
        qc["samples"][s] = info
    tl = pd.concat(tlab)
    tl = tl[~tl.index.duplicated()].reindex(ad.obs_names)
    ok = tl["label"].notna().to_numpy()
    agree = float((tl["label"][ok].astype(int).to_numpy()
                   == ad.obs["leiden"].astype(int).to_numpy()[ok]).mean())
    qc["lane_vs_written_agreement"] = agree
    tpl = Template(transform=tr, X_pca=ad.obsm["X_pca"][ok, :tr.PCs.shape[1]],
                   labels=tl["label"][ok].astype(int).astype(str).to_numpy(),
                   batch=ad.obs["batch"].astype(str).to_numpy()[ok],
                   bin_ID=ad.obs_names.to_numpy()[ok].astype(str),
                   X_pca_harmony=ad.obsm["X_pca_harmony"][ok, :tr.PCs.shape[1]],
                   purity=tl["purity"][ok].to_numpy(np.float32),
                   params={"mode": f"L1 run ({p['mode']})", "reference": os.path.abspath(out_dir),
                           "set_counts": float(p["target_counts"]),
                           "lane_width": int(p["lane_width"]), "resolution": p["resolution"],
                           "gene_key": "var_index", "samples": samples,
                           "label_source": f"{p['column']} as written by this run "
                                           f"(majority per lane bin)"})
    tpl.save(os.path.join(out_dir, "template.npz"))
    qc["niches"] = int(ad.obs["leiden"].nunique())
    qc["minutes"] = round((time.time() - t0) / 60, 2)
    _figures(graph, layouts, out_dir, p["column"])
    run = {"when": datetime.datetime.now().isoformat(timespec="seconds"), "params": p,
           "sections": {s: os.path.abspath(v) for s, v in sections.items()},
           "conditions": conditions, "wrote_h5ad": write}
    for name, obj in (("qc.json", qc), ("run.json", run)):
        with open(os.path.join(out_dir, name), "w") as f:
            json.dump(obj, f, indent=1, default=str)
    log.info("L1 done: %d niches, template + labels in %s [%.1f min]", qc["niches"], out_dir,
             qc["minutes"])
    return qc


def leiden_stability(graph, resolution: float, seed: int, n_seeds: int) -> dict:
    """Rerun Leiden on the same graph with other seeds and report how stable the partition is.

    Diagnostic only: the written labels are always the main seed's. For each niche, the
    best Jaccard overlap with any niche of each alternative run is averaged over the
    runs: near 1 means the niche reappears, low means it splits or merges between runs.
    """
    import scanpy as sc
    from sklearn.metrics import adjusted_rand_score

    main = graph.obs["leiden"].astype(int).to_numpy()
    aris, jac = [], {int(c): [] for c in np.unique(main)}
    counts = []
    for s in range(seed + 1, seed + 1 + n_seeds):
        sc.tl.leiden(graph, resolution, flavor="igraph", n_iterations=2, directed=False,
                     random_state=s, key_added="_leiden_alt")
        alt = graph.obs["_leiden_alt"].astype(int).to_numpy()
        aris.append(float(adjusted_rand_score(main, alt)))
        counts.append(int(len(np.unique(alt))))
        ct = pd.crosstab(main, alt)
        inter = ct.to_numpy()
        union = ct.sum(1).to_numpy()[:, None] + ct.sum(0).to_numpy()[None, :] - inter
        best = (inter / union).max(axis=1)
        for c, b in zip(ct.index, best):
            jac[int(c)].append(float(b))
    del graph.obs["_leiden_alt"]
    per = {c: round(float(np.mean(v)), 3) for c, v in jac.items()}
    unstable = sorted((c for c, v in per.items() if v < 0.5), key=lambda c: per[c])
    out = {"seeds": n_seeds, "ari_median": round(float(np.median(aris)), 3),
           "ari_min": round(float(np.min(aris)), 3), "niche_counts": counts,
           "per_niche_jaccard": per, "unstable_niches": unstable,
           "note": "labels are the main seed's; this only reports how a different seed "
                   "would have partitioned the same graph. per_niche_jaccard < 0.5: the "
                   "niche usually splits or merges"}
    log.info("Leiden stability over %d seeds: ARI median %.3f (min %.3f), niche counts %s, "
             "unstable niches %s", n_seeds, out["ari_median"], out["ari_min"], counts, unstable)
    return out


def _large_mode_hvgs(ad, samples, conditions, p):
    """HVGs per sub-batch (round-robin by condition x orientation), intersected."""
    import scanpy as sc

    nb = p["large"]["n_batches"]
    pairs = sorted(((str(conditions.get(s, "")), s) for s in samples), key=lambda x: x[0])
    batches = defaultdict(list)
    for i, (_, s) in enumerate(pairs):
        batches[i % nb].append(s)
    ori = np.array([b.rsplit("_", 3)[-3] for b in ad.obs_names])  # <sample>_<ori>_<a>_<b>
    sets = []
    for bi, ss in batches.items():
        for o in ORIENTATIONS:
            m = ad.obs["batch"].isin(ss).to_numpy() & (ori == o)
            if m.sum() < 50:
                continue
            sub = ad[m].copy()
            sc.pp.normalize_total(sub, target_sum=p["target_counts"])
            sc.pp.log1p(sub)
            bk = "batch" if sub.obs["batch"].nunique() > 1 else None
            sc.pp.highly_variable_genes(sub, batch_key=bk)
            sets.append(set(sub.var_names[sub.var["highly_variable"].to_numpy()]))
            log.info("  sub-batch %d/%s: %d sections, %d lane bins, %d HVGs",
                     bi + 1, o, len(ss), m.sum(), len(sets[-1]))
    hvg = sorted(set.intersection(*sets))
    log.info("consensus HVGs over %d sub-batches: %d", len(sets), len(hvg))
    need = p["n_comps"] + 1  # PCA needs more genes than components
    if len(hvg) < need:
        raise ValueError(f"large mode: only {len(hvg)} genes are highly variable in all "
                         f"{len(sets)} sub-batches, fewer than n_comps + 1 = {need}; use "
                         f"fewer large.n_batches, a smaller n_comps, or mode 'basic'")
    smallest = min(len(x) for x in sets)
    if len(hvg) < 0.25 * smallest:
        log.warning("large mode: the sub-batches agree on only %d of their >= %d HVGs; the "
                    "embedding rests on a small gene set", len(hvg), smallest)
    return hvg


def _large_mode_cluster(ad, p):
    """Leiden on a subsample in harmony space, kNN (distance-weighted) to every lane bin."""
    import scanpy as sc
    from sklearn.neighbors import KNeighborsClassifier

    rng = np.random.default_rng(p["seed"])
    n = ad.n_obs
    idx = np.sort(rng.choice(n, size=max(n // p["large"]["downsample"], 50), replace=False))
    sub = ad[idx].copy()
    sc.pp.neighbors(sub, use_rep="X_pca_harmony", n_neighbors=p["n_neighbors"],
                    random_state=p["seed"])
    sc.tl.umap(sub, random_state=p["seed"])
    sc.tl.leiden(sub, p["resolution"], flavor="igraph", n_iterations=2, directed=False,
                 random_state=p["seed"])
    knn = KNeighborsClassifier(n_neighbors=p["large"]["knn_k"], weights="distance", n_jobs=-1)
    knn.fit(sub.obsm["X_pca_harmony"], sub.obs["leiden"].astype(str).to_numpy())
    pred = np.empty(n, dtype=object)
    for a in range(0, n, 100_000):
        pred[a:a + 100_000] = knn.predict(ad.obsm["X_pca_harmony"][a:a + 100_000])
    ad.obs["leiden"] = pd.Categorical(pred.astype(str))
    log.info("leiden on %d of %d lane bins, transferred by %d-NN", len(idx), n,
             p["large"]["knn_k"])
    return sub


def _figures(graph, layouts, out_dir, column):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cm = plt.get_cmap("tab20")
    if "X_umap" in graph.obsm:
        u = graph.obsm["X_umap"]
        lab = graph.obs["leiden"].astype(int).to_numpy()
        bcodes = graph.obs["batch"].cat.codes.to_numpy()
        fig, ax = plt.subplots(1, 2, figsize=(13, 6))
        ax[0].scatter(u[:, 0], u[:, 1], s=1, lw=0, c=[cm(v % 20) for v in lab], rasterized=True)
        ax[0].set_title(f"lane bins by niche ({len(np.unique(lab))})")
        ax[1].scatter(u[:, 0], u[:, 1], s=1, lw=0, c=bcodes, cmap="tab20", rasterized=True)
        ax[1].set_title("lane bins by section")
        for a in ax:
            a.set_xticks([])
            a.set_yticks([])
        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, "umap.png"), dpi=120)
        plt.close(fig)
    for s in layouts:
        cons = pd.read_csv(os.path.join(out_dir, "labels", f"{s}_L1.csv"))
        fig, ax = plt.subplots(figsize=(7, 7))
        ax.scatter(cons.bin_x, cons.bin_y, s=0.3, lw=0, rasterized=True,
                   c=[cm(int(v) % 20) if v >= 0 else (0.85, 0.85, 0.85) for v in cons[column]])
        ax.set_title(f"{s}: {column}")
        ax.invert_yaxis()
        ax.set_aspect("equal")
        ax.axis("off")
        fig.savefig(os.path.join(out_dir, f"L1_{s}.png"), dpi=120, bbox_inches="tight")
        plt.close(fig)
