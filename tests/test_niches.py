"""L1 niches on synthetic sections with known domains."""
import json

import anndata
import h5py
import numpy as np
import pandas as pd
import pytest
from sklearn.metrics import adjusted_rand_score

from smtools.io.gem import gem_to_h5ad
from smtools.niches import Template, project_sections, segment_l1, template_from_sections
from smtools.niches.consensus import create_consensus_bin
from smtools.niches.lanes import Section, generate_bin_layout, lane_counts

pytest.importorskip("scanpy")
pytest.importorskip("harmonypy")

GENES = [f"G{i:04d}" for i in range(1000)]
P = {"lane_width": 4, "target_counts": 600, "resolution": 0.3, "n_comps": 10,
     "large": {"downsample": 2, "n_batches": 1}}


def _profiles(rng):
    """Three domains, each enriched for its own 40 genes over a shared background."""
    base = rng.lognormal(0.0, 1.0, len(GENES))  # background genes at varied means
    prof = []
    for d in range(3):
        p = base.copy()
        p[d * 40:(d + 1) * 40] *= np.linspace(40.0, 4.0, 40)  # graded, like real markers
        prof.append(p / p.sum())
    return prof


def _domain(x, y):
    return np.where(x < 700, 0, np.where(y < 700, 1, 2))


def _section(tmp_path, name, seed, n=400_000, shift=0):
    rng = np.random.default_rng(seed)
    prof = _profiles(np.random.default_rng(0))
    x = rng.integers(0, 1400, n) + shift
    y = rng.integers(0, 1400, n)
    dom = _domain(x - shift, y)
    gene = np.empty(n, dtype=object)
    for d in range(3):
        m = dom == d
        gene[m] = rng.choice(GENES, m.sum(), p=prof[d])
    gem = tmp_path / f"{name}.gem"
    pd.DataFrame({"geneID": gene, "x": x, "y": y, "MIDCount": 1}).to_csv(gem, sep="\t", index=False)
    s = gem_to_h5ad(str(gem), str(tmp_path / "h5"), name, "mouse", tmp_dir=str(tmp_path / "t"))
    return s["path"]


def _purity(lab, dom):
    """Share of bins whose niche's majority domain is their own domain."""
    df = pd.DataFrame({"lab": lab, "dom": dom})
    maj = df.groupby("lab")["dom"].agg(lambda x: x.value_counts().index[0])
    return float((df["lab"].map(maj) == df["dom"]).mean())


def _truth(path):
    a = anndata.read_h5ad(path)
    xy = a.obsm["spatial"]
    return a, _domain(xy[:, 0], xy[:, 1])


@pytest.fixture(scope="module")
def project(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("niche")
    secs = {f"S{i}": _section(tmp, f"S{i}", i) for i in range(3)}
    new = _section(tmp, "NEW", 99, shift=37)
    return tmp, secs, new


def test_layout_counts_conserved(project):
    tmp, secs, _ = project
    with Section(secs["S0"]) as sec:
        lay = generate_bin_layout(sec.bin_totals(), "S0", 4, 600)
        r = lane_counts(sec, lay)
        # every count is in exactly 4 lane bins
        assert np.isclose(r["totals"].sum(), 4 * sec.bin_totals()["MIDCount"].sum())
        assert np.isclose(r["X"].sum(), r["totals"].sum())
    # lane bins hold about target_counts
    assert 450 < np.median(r["totals"]) < 750


def test_consensus_votes_and_fill():
    v = pd.DataFrame({"bin_x": [0] * 4 + [1] * 4 + [5] * 4,
                      "bin_y": [0] * 4 + [0] * 4 + [0] * 4,
                      "leiden": [1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 4, 4]})
    c = create_consensus_bin(v, min_votes=3, fill_k=1).set_index("bin_x")["L1_region_cluster"]
    assert c[0] == 1 and c[1] == 2 and c[5] == 2  # bin 5 has no 3-vote majority -> nearest


@pytest.mark.parametrize("mode", ["basic", "large"])
def test_segment(project, mode):
    tmp, secs, _ = project
    out = tmp / f"run_{mode}"
    qc = segment_l1(secs, str(out), dict(P, mode=mode), write=(mode == "basic"))
    for s, path in secs.items():
        cons = pd.read_csv(out / "labels" / f"{s}_L1.csv")
        dom = _domain(cons.bin_x.to_numpy() * 10 + 5, cons.bin_y.to_numpy() * 10 + 5)
        # niches must not straddle domains (splitting a domain is tolerated)
        assert _purity(cons.L1_region_cluster.to_numpy(), dom) > 0.9, (mode, s)
        if mode == "basic":
            assert adjusted_rand_score(dom, cons.L1_region_cluster) > 0.8, s
    tpl = Template.load(out / "template.npz")
    assert tpl.transform.within_axis and len(tpl.labels) == len(tpl.bin_ID)
    if mode == "basic":
        assert qc["lane_vs_written_agreement"] > 0.8
    st = qc["stability"]
    assert st["seeds"] == 5 and 0 <= st["ari_min"] <= st["ari_median"] <= 1
    if mode == "basic":
        assert st["ari_median"] > 0.8 and not st["unstable_niches"]
    run = json.loads((out / "run.json").read_text())
    assert run["params"]["mode"] == mode
    assert ("written" in qc["samples"]["S0"]) == (mode == "basic")  # write=False touches nothing


def test_large_mode_refuses_tiny_hvg_overlap(project):
    tmp, secs, _ = project
    with pytest.raises(ValueError, match="highly variable in all"):
        segment_l1(secs, str(tmp / "run_tiny"), dict(P, mode="large", n_comps=200), write=False)


def test_rewrite_keeps_previous(project):
    tmp, secs, _ = project
    segment_l1({"S0": secs["S0"], "S1": secs["S1"]}, str(tmp / "run_again"), P)
    with h5py.File(secs["S0"]) as f:
        assert "L1_region_cluster_prev" in f["obs"]
    a, dom = _truth(secs["S0"])
    assert adjusted_rand_score(dom, a.obs["L1_region_cluster"]) > 0.8


def test_project_new_section_and_holdout(project):
    tmp, secs, new = project
    tpl_path = tmp / "run_basic" / "template.npz"
    qc = project_sections(str(tpl_path), {"NEW": new}, str(tmp / "proj" / "p"), k=15)
    assert qc["fidelity"]["agreement"] > 0.85
    cons = pd.read_csv(tmp / "proj" / "p_NEW_L1.csv")
    dom = _domain(cons.bin_x.to_numpy() * 10 + 5, cons.bin_y.to_numpy() * 10 + 5)
    assert adjusted_rand_score(dom, cons.L1_region_cluster) > 0.8
    # holdout: S0's written labels are now run_again's, so use run_again's template
    qh = project_sections(str(tmp / "run_again" / "template.npz"), {"S0": secs["S0"]},
                          str(tmp / "proj" / "h"), k=15, holdout="S0")
    assert qh["holdout_score"]["accuracy"] > 0.85


def test_template_from_sections_orthogroup(project, tmp_path):
    tmp, secs, new = project
    og = pd.DataFrame({"orthogroup": [f"OG{i // 2}" for i in range(1000)],  # pairs of genes
                       "species": "mouse", "gene_id": GENES, "odb": GENES})
    out = tmp_path / "og_template.npz"
    tpl = template_from_sections({s: secs[s] for s in ("S0", "S1")}, str(out),
                                 lane_width=4, target_counts=600, n_comps=8, orthogroups=og,
                                 species="mouse")
    assert len(tpl.transform.axis_features) == 500 and tpl.transform.within_axis
    qc = project_sections(str(out), {"NEW": new}, str(tmp_path / "pog"), k=15,
                          matcher_kwargs={"orthogroups": og, "species": "mouse"})
    cons = pd.read_csv(tmp_path / "pog_NEW_L1.csv")
    dom = _domain(cons.bin_x.to_numpy() * 10 + 5, cons.bin_y.to_numpy() * 10 + 5)
    assert adjusted_rand_score(dom, cons.L1_region_cluster) > 0.75
    assert qc["samples"]["NEW"]["genes_present"] > 0


def test_cli_segment_and_project(project, tmp_path):
    from smtools.config import write_json
    from smtools.config.convert import machine_template
    from smtools.niches.__main__ import main

    tmp, secs, new = project
    exp = tmp_path / "exp"
    h5 = exp / "proj" / "spatial_h5ad"
    h5.mkdir(parents=True)
    import shutil
    for s in ("S1", "S2", "NEW"):
        shutil.copy(secs[s] if s != "NEW" else new, h5 / f"{s}_gem.h5ad")
    design = {"schema": "smtools.design/1", "project": "proj", "species": "mouse",
              "spatial_samples": [{"sample_id": s, "file": "x", "status": "include",
                                   "condition": "c"} for s in ("S1", "S2")]
              + [{"sample_id": "NEW", "file": "x", "status": "exclude",
                  "exclude_reason": "projected, not clustered"}]}
    params = {"schema": "smtools.params/1", "l1_niches": {k: v for k, v in P.items()}}
    write_json(design, tmp_path / "design.json", "design")
    write_json(params, tmp_path / "params.json", "params")
    write_json(machine_template(str(exp), str(tmp_path)), tmp_path / "m.json", "machine")
    base = ["--design", str(tmp_path / "design.json"), "--params", str(tmp_path / "params.json"),
            "--machine", str(tmp_path / "m.json")]
    assert main(["segment", *base, "--run", "r1"]) == 0
    tpl = exp / "proj" / "niches" / "r1" / "template.npz"
    assert tpl.exists()
    with pytest.raises(SystemExit):  # refuses to overwrite a run
        main(["segment", *base, "--run", "r1"])
    assert main(["project", *base, "--template", str(tpl), "--samples", "NEW", "--out", "p1",
                 "--k", "15"]) == 0
    assert (exp / "proj" / "niches" / "p1" / "projected_NEW_L1.csv").exists()
