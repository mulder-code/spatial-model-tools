import anndata
import numpy as np
import pandas as pd
import pytest

from smtools.io.gem import gem_to_h5ad
from smtools.io.protein import protein_gem_to_h5ad
from smtools.io.tissue_mask import (TissueMask, cell_mask_from_parquet, drop_outside,
                                    write_in_tissue)


def _section(tmp_path, n=6000, seed=1):
    """A parquet section: a tissue disc with cells, plus bare chip with no cells."""
    pa = pytest.importorskip("pyarrow")
    import pyarrow.parquet as pq

    rng = np.random.default_rng(seed)
    x = rng.integers(0, 3000, n)
    y = rng.integers(0, 3000, n)
    tissue = (x - 1500) ** 2 + (y - 1500) ** 2 < 900 ** 2
    t = pa.table({"gene": rng.choice(["A", "B", "C"], n), "x": x, "y": y,
                  "umi_count": np.ones(n, np.int32),
                  "cell_label": np.where(tissue, rng.integers(1, 99, n), 0).astype(np.int32)})
    p = tmp_path / "total_gene_T1_x.parquet"
    pq.write_table(t, p)
    return p, x, y, tissue


def test_mask_marks_tissue_and_drop_keeps_it(tmp_path):
    p, x, y, tissue = _section(tmp_path)
    s = gem_to_h5ad(str(p), str(tmp_path), "T1", "macaque", tmp_dir=str(tmp_path / "t"))
    tm = cell_mask_from_parquet(p, sigma=3, min_cell=0.05)
    frac = write_in_tissue(s["path"], tm)
    a = anndata.read_h5ad(s["path"])
    xy = a.obsm["spatial"] + np.array([x.min(), y.min()])
    inside = (xy[:, 0] - 1500) ** 2 + (xy[:, 1] - 1500) ** 2 < 800 ** 2
    outside = (xy[:, 0] - 1500) ** 2 + (xy[:, 1] - 1500) ** 2 > 1100 ** 2
    flag = a.obs["in_tissue"].to_numpy().astype(bool)
    assert flag[inside].mean() > 0.99 and flag[outside].mean() < 0.01
    assert 0.1 < frac < 0.9

    r = drop_outside(s["path"])
    b = anndata.read_h5ad(s["path"])
    assert b.n_obs == r["rows_after"] == int(flag.sum())
    assert "in_tissue" not in b.obs
    keep = np.flatnonzero(flag)
    np.testing.assert_array_equal(b.obsm["spatial"], a.obsm["spatial"][keep])
    np.testing.assert_array_equal(b.X.toarray(), a.X[keep].toarray())
    np.testing.assert_array_equal(b.obs["bin_x"], a.obs["bin_x"].to_numpy()[keep])


def test_write_in_tissue_rejects_wrong_grid(tmp_path):
    p, *_ = _section(tmp_path)
    s = gem_to_h5ad(str(p), str(tmp_path), "T1", "macaque", tmp_dir=str(tmp_path / "t"))
    with pytest.raises(ValueError):
        write_in_tissue(s["path"], TissueMask(np.ones((3, 3), bool), 0, 0, 10))


def test_protein_uses_mrna_shift(tmp_path):
    mrna = tmp_path / "m.gem"
    pd.DataFrame({"geneID": ["A", "B"], "x": [500, 900], "y": [300, 700],
                  "MIDCount": [1, 2]}).to_csv(mrna, sep="\t", index=False)
    s = gem_to_h5ad(str(mrna), str(tmp_path), "S", "human", tmp_dir=str(tmp_path / "t"))
    prot = tmp_path / "p.gem"
    pd.DataFrame({"geneName": ["CD68", "GFAP", "CD68", "GFAP"], "x": [520, 600, 400, 900],
                  "y": [310, 700, 300, 701], "MIDCount": [3, 1, 5, 2]}
                 ).to_csv(prot, sep="\t", index=False)
    r = protein_gem_to_h5ad(prot, tmp_path / "S_protein.h5ad", mrna_h5ad=s["path"])
    a = anndata.read_h5ad(r["path"])
    assert r["detections"] == 3  # x=400 falls left of the mRNA frame and is dropped
    np.testing.assert_array_equal(a.obsm["spatial"], [[20, 10], [100, 400], [400, 401]])
    assert list(a.var["geneName"]) == ["CD68", "GFAP"]
    assert int(a.X.sum()) == 6
