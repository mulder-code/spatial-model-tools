"""Place NEW sections into an existing niche template: bin -> frozen transform -> harmony -> kNN.

The niches are never re-clustered, so they keep their identity and numbering, and
everything downstream keyed to a niche id stays valid.

  1. bin the section exactly as the reference was binned (same lane_width/target_counts)
  2. push it through the template's frozen transform (std, cmean, PCs)
  3. REFIT harmony on [reference ; new] with batch = section. harmonypy keeps no
     transferable model, so the reference moves too; that drift is measured
  4. transfer labels by kNN in the refitted space, then reconcile the four lane votes

Fidelity QC: a subsample of reference lane bins gets its label transferred back,
leave-self-out, in the refitted space. Poor fidelity means the transfer isn't trustworthy.

Vote rule "prior" (default) divides each niche's votes by its reference frequency. Plain
majority favours whichever niche is largest in the reference (measured on the pons
2011_114 holdout: balanced accuracy 73.3% -> 80.1%, largest-niche precision 62.7% -> 80.3%).

Genes the section doesn't measure are imputed at the reference mean (they contribute
nothing to the PC score), and the covered loading mass per PC is reported; below
`min_coverage` the run stops, because the scores would be mostly missing data. For
another species, map genes with a 1:1 ortholog table, uppercase symbols, or an
orthogroup table (for templates built on an orthogroup axis).
"""
from __future__ import annotations

import json
import logging
import os
import time

import numpy as np
import pandas as pd

from .consensus import bins_from_lanes, write_bin_labels
from .lanes import Section, lane_counts, layout_for
from .template import Template

log = logging.getLogger(__name__)


class GeneMatcher:
    """Map a section's genes onto the template's feature axis (and its pre-HVG axis)."""

    def __init__(self, tpl: Template, gene_key: str = "var_index", ortholog_map=None,
                 orthogroups=None, species=None, og_key="gene_id", section_key=None):
        self.tpl = tpl
        self.gene_key = gene_key
        self.omap = None
        if ortholog_map is not None:
            mp = pd.read_csv(ortholog_map) if isinstance(ortholog_map, str) else ortholog_map
            a, b = mp.columns[:2]
            mp = mp[[a, b]].dropna().astype(str).drop_duplicates()
            mp = mp[~mp[a].duplicated(keep=False) & ~mp[b].duplicated(keep=False)]
            self.omap = dict(zip(mp[b], mp[a]))        # section gene -> template gene
        self.og = None
        if orthogroups is not None:
            o = pd.read_csv(orthogroups, dtype=str) if isinstance(orthogroups, str) else orthogroups
            if species:
                o = o[o["species"] == species]
            o = o.dropna(subset=[og_key])
            m = pd.Series(o["orthogroup"].to_numpy(), index=o[og_key].to_numpy())
            self.og = m[~m.index.duplicated()]
            self.section_key = section_key or {"gene_id": "var_index",
                                               "ncbi_id": "var_index"}.get(og_key, "geneName")

    def _keys(self, sec: Section):
        if self.og is not None:
            k = sec.var_index if self.section_key == "var_index" else sec.gene_names
            return self.og.reindex(k).to_numpy()
        if self.gene_key == "geneName":
            k = np.array([s.upper() for s in sec.gene_names])
        else:
            k = sec.var_index
        if self.omap is not None:
            k = np.array([self.omap.get(x, x) for x in k])
        return k

    def _slots(self, keys, axis):
        if self.gene_key == "geneName" and self.og is None:
            axis = np.array([s.upper() for s in axis])
        pos = pd.Series(np.arange(len(axis)), index=axis)
        pos = pos[~pos.index.duplicated()]
        return np.nan_to_num(pos.reindex(pd.Index(keys)).to_numpy().astype(float),
                             nan=-1).astype(np.int64)

    def slots(self, sec: Section):
        """(template-gene slot per var, axis mask per var or None)."""
        keys = self._keys(sec)
        tg = self.tpl.transform.genes
        if self.gene_key == "geneName" and self.og is None and self.tpl.symbols is not None \
                and (self.tpl.symbols != "").any():
            tg = self.tpl.symbols
        gs = self._slots(keys, tg)
        ax = self.tpl.transform.axis_features
        axis_mask = (self._slots(keys, ax) >= 0) if ax is not None else None
        return gs, axis_mask


def project_sections(template, sections: dict, out_prefix: str, k: int = 25,
                     theta: float = 1.0, max_iter: int = 50, vote: str = "prior",
                     min_coverage: float = 0.5, qc_bins: int = 50_000, seed: int = 0,
                     ref_subsample: int = 0, holdout: str | None = None,
                     obs_filter: str | None = None, min_votes: int = 3, fill_k: int = 10,
                     column: str = "L1_region_cluster", write: bool = False,
                     matcher_kwargs: dict | None = None) -> dict:
    """Project `sections` ({sample: h5ad}) into `template` (path or Template).

    holdout: a sample that is IN the template; it is removed from the reference and
    projected back, and scored against its recorded labels (an optimistic bound, since
    the template's transform was fit with it).
    write: write labels into the h5ads (an existing column is kept as <column>_prev).
    Always writes <out_prefix>_<sample>_L1.csv, <out_prefix>_qc.json and _qc.png.
    """
    import harmonypy
    from pynndescent import NNDescent

    t0 = time.time()
    tpl = template if isinstance(template, Template) else Template.load(template)
    tr, P = tpl.transform, tpl.params
    nc = tr.PCs.shape[1]
    lane_width, target = int(P["lane_width"]), float(P["set_counts"])
    matcher = GeneMatcher(tpl, **(matcher_kwargs or {}))
    os.makedirs(os.path.dirname(out_prefix) or ".", exist_ok=True)

    keep = np.ones(len(tpl.labels), bool)
    if holdout:
        keep = tpl.batch != holdout
        if keep.all():
            raise ValueError(f"holdout {holdout} is not a section of the template")
    ref_pca, ref_lab, ref_bat = tpl.X_pca[keep], tpl.labels[keep], tpl.batch[keep]
    ref_h0 = tpl.X_pca_harmony[keep] if tpl.X_pca_harmony.size else tpl.X_pca_harmony

    qc = {"template_params": P, "k": k, "theta": theta, "vote": vote, "holdout": holdout,
          "samples": {}}
    new = []
    for s, path in sections.items():
        with Section(path, obs_filter) as sec:
            lay = layout_for(sec, s, lane_width, target,
                             f"{out_prefix}_lanes/{s}_bins.csv")
            gs, axis_mask = matcher.slots(sec)
            present = np.zeros(len(tr.genes), bool)
            present[gs[gs >= 0]] = True
            r = lane_counts(sec, lay, gs, len(tr.genes), axis_mask)
        den = r["axis_totals"] if tr.within_axis else r["totals"]
        if tr.within_axis and den is None:
            raise ValueError("template normalises within its feature axis but has no axis_features")
        ok = den > 0
        Z = tr.apply(r["X"][ok], den[ok], present).astype(np.float32)
        cov = (tr.PCs[present] ** 2).sum(axis=0)
        vr = tr.variance_ratio[:nc] / tr.variance_ratio[:nc].sum()
        wm = float((cov * vr).sum())
        med = float(np.median(r["totals"][ok]))
        log.info("%s: %d lane bins, %d/%d template genes, coverage %.3f, median depth %.0f",
                 s, ok.sum(), present.sum(), len(tr.genes), wm, med)
        qc["samples"][s] = {"lane_bins": int(ok.sum()), "genes_present": int(present.sum()),
                            "genes_total": int(len(tr.genes)), "coverage_weighted": wm,
                            "coverage_per_pc": cov.round(4).tolist(), "median_depth": med}
        if wm < min_coverage:
            raise ValueError(f"{s} covers only {wm:.3f} of the template's loading mass "
                             f"(min_coverage {min_coverage}); rebuild the template on the "
                             f"shared genes instead")
        new.append({"sample": s, "Z": Z, "lanes": r["lanes"][ok], "layout": lay, "cov": cov,
                    "present": present, "path": path})

    # ---- harmony refit on reference + new
    rng = np.random.default_rng(seed)
    ridx = np.arange(len(ref_pca))
    if ref_subsample and ref_subsample < len(ridx):
        take = []
        for c in np.unique(ref_lab):
            i = np.flatnonzero(ref_lab == c)
            n = min(len(i), max(1, int(round(ref_subsample * len(i) / len(ridx)))))
            take.append(rng.choice(i, n, replace=False))
        ridx = np.sort(np.concatenate(take))
    Zs = np.vstack([ref_pca[ridx]] + [d["Z"] for d in new]).astype(np.float64)
    bat = np.concatenate([ref_bat[ridx]] + [np.repeat(d["sample"], len(d["Z"])) for d in new])
    isnew = np.concatenate([np.zeros(len(ridx), bool)] + [np.ones(len(d["Z"]), bool) for d in new])
    ho = harmonypy.run_harmony(Zs, pd.DataFrame({"batch": bat}), ["batch"], theta=theta,
                               max_iter_harmony=max_iter, random_state=seed, verbose=False)
    Zh = np.asarray(ho.Z_corr)
    if Zh.shape[0] != Zs.shape[0]:
        Zh = Zh.T
    Zh = Zh.astype(np.float32)
    del ho, Zs
    href, lab_ref = Zh[~isnew], ref_lab[ridx]

    if ref_h0.size:
        old = ref_h0[ridx]
        rr = [float(np.corrcoef(old[:, j], href[:, j])[0, 1]) for j in range(nc)]
        disp = np.linalg.norm(href - old, axis=1)
        spread = float(np.median(np.linalg.norm(old - old.mean(0), axis=1)))
        qc["drift"] = {"per_dim_r_median": float(np.median(rr)), "per_dim_r_min": float(np.min(rr)),
                       "displacement_over_radius": float(np.median(disp) / spread)}
    else:
        qc["drift"] = None

    # ---- kNN transfer
    nnd = NNDescent(href, n_neighbors=max(k, 30), metric="euclidean", random_state=seed,
                    low_memory=True)
    nnd.prepare()
    cats = np.array(sorted(np.unique(lab_ref), key=lambda x: int(x)))
    code = pd.Series(np.arange(len(cats)), index=cats).reindex(lab_ref).to_numpy()
    prior = np.bincount(code, minlength=len(cats)).astype(np.float64)
    prior = np.maximum(prior / prior.sum(), 1e-9)

    def transfer(Q, self_rows=None):
        idx, _ = nnd.query(Q, k=k + (1 if self_rows is not None else 0))
        v = code[idx]
        use = np.ones_like(idx, bool) if self_rows is None else idx != self_rows[:, None]
        if self_rows is not None:  # keep exactly k per row
            ex = use.sum(1) > k
            if ex.any():
                last = (use.shape[1] - 1) - np.argmax(use[ex][:, ::-1], axis=1)
                use[np.flatnonzero(ex), last] = False
        cnt = np.zeros((len(Q), len(cats)))
        for j in range(v.shape[1]):
            m = use[:, j]
            np.add.at(cnt, (np.flatnonzero(m), v[m, j]), 1)
        sc_ = cnt / prior[None, :] if vote == "prior" else cnt
        win = sc_.argmax(1)
        return cats[win], cnt[np.arange(len(Q)), win] / np.maximum(use.sum(1), 1)

    nq = min(qc_bins, len(href))
    qi = rng.choice(len(href), nq, replace=False)
    pl, pc = transfer(href[qi], self_rows=qi)
    per = {c: float((pl[lab_ref[qi] == c] == c).mean()) for c in cats if (lab_ref[qi] == c).sum() >= 20}
    qc["fidelity"] = {"n": int(nq), "agreement": float((pl == lab_ref[qi]).mean()),
                      "balanced_agreement": float(np.mean(list(per.values()))) if per else None,
                      "per_niche_recall": per, "median_confidence": float(np.median(pc))}
    log.info("fidelity: %.1f%% (balanced %.1f%%)", 100 * qc["fidelity"]["agreement"],
             100 * (qc["fidelity"]["balanced_agreement"] or 0))

    off, results = len(ridx), {}
    for d in new:
        Q = Zh[off:off + len(d["Z"])]
        off += len(d["Z"])
        lab, conf = transfer(Q)
        cons = bins_from_lanes(d["layout"], pd.Series(lab.astype(int), index=d["lanes"]),
                               min_votes, fill_k, pd.Series(conf, index=d["lanes"]))
        cons = cons.rename(columns={"L1_region_cluster": column})
        cons.to_csv(f"{out_prefix}_{d['sample']}_L1.csv", index=False)
        q = qc["samples"][d["sample"]]
        q.update(cells=int(len(cons)), mean_confidence=float(np.nanmean(cons["confidence"])),
                 niche_shares={int(c): float(v) for c, v in
                               cons[column].value_counts(normalize=True).sort_index().items()})
        if holdout == d["sample"]:
            qc["holdout_score"] = _score_holdout(d["path"], cons, column)
        if write:
            q["written"] = write_bin_labels(d["path"], cons, column,
                                            uns={"L1_projected_from": str(template)
                                                 if not isinstance(template, Template) else ""})
        results[d["sample"]] = cons
    qc["minutes"] = round((time.time() - t0) / 60, 2)
    _figure(results, qc, out_prefix, column)
    with open(f"{out_prefix}_qc.json", "w") as f:
        json.dump(qc, f, indent=1, default=str)
    return qc


def _score_holdout(path, cons, column):
    with Section(path) as sec:
        truth = pd.DataFrame({"bin_x": sec.bin_x, "bin_y": sec.bin_y,
                              "truth": sec.read_obs_int(column)})
    truth = truth[truth.truth >= 0].drop_duplicates(["bin_x", "bin_y"])
    m = cons.merge(truth, on=["bin_x", "bin_y"])
    rec = {int(c): float((m[column][m.truth == c] == c).mean())
           for c in sorted(m.truth.unique()) if (m.truth == c).sum() >= 50}
    acc = float((m[column] == m.truth).mean())
    log.info("holdout: %.1f%% of %d raster bins recover their recorded label", 100 * acc, len(m))
    return {"cells_compared": int(len(m)), "accuracy": acc,
            "balanced_accuracy": float(np.mean(list(rec.values()))) if rec else None,
            "per_niche_recall": rec}


def _figure(results, qc, out_prefix, column):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cm = plt.get_cmap("tab20")
    n = len(results)
    fig, axes = plt.subplots(n, 2, figsize=(11, 5 * n), squeeze=False)
    for i, (s, cons) in enumerate(results.items()):
        a, b = axes[i]
        a.scatter(cons.bin_x, cons.bin_y, s=0.3, lw=0, rasterized=True,
                  c=[cm(int(v) % 20) if v >= 0 else (0.85, 0.85, 0.85) for v in cons[column]])
        a.set_title(f"{s}: projected {column}")
        sc_ = b.scatter(cons.bin_x, cons.bin_y, s=0.3, lw=0, c=cons["confidence"],
                        cmap="magma", vmin=0.3, vmax=1, rasterized=True)
        b.set_title(f"vote confidence (mean {np.nanmean(cons['confidence']):.2f})")
        plt.colorbar(sc_, ax=b, fraction=0.04)
        for ax in (a, b):
            ax.invert_yaxis()
            ax.set_aspect("equal")
            ax.axis("off")
    t = f"fidelity {100*qc['fidelity']['agreement']:.1f}%"
    if qc.get("holdout_score"):
        t += f" | holdout accuracy {100*qc['holdout_score']['accuracy']:.1f}%"
    fig.suptitle(t)
    fig.savefig(f"{out_prefix}_qc.png", dpi=110, bbox_inches="tight", facecolor="white")
    plt.close(fig)
