import json

import anndata
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from smtools.config import write_json
from smtools.config.convert import machine_template
from smtools.io.cells import import_cell_sample
from smtools.io.run_import import run_cells

SYM = ["GFAP", "MT-CO1", "mt-Nd1", "NOVEL1", "SNAP25", "GFAP"]  # duplicate + unmapped + mt
TABLE = pd.DataFrame({"geneID": ["ENSG1", "ENSG2", "ENSG3", "ENSG9", "ENSG4"],
                      "geneName": ["GFAP", "MT-CO1", "mt-Nd1", "GFAP", "SNAP25"]})


def _source(path, protocol):
    rng = np.random.default_rng(0)
    X = sp.csr_matrix(rng.poisson(1.0, (20, len(SYM))).astype(np.float32))
    if protocol == "Linnarsson":
        a = anndata.AnnData(X=X, var=pd.DataFrame({"Gene": ["GFAP", "MT-CO1", "mt-Nd1", "X", "SNAP25", "G2"]},
                                                  index=["ENSG1", "ENSG2", "ENSG3", "LOC1", "ENSG4", "ENSG8"]))
    else:
        a = anndata.AnnData(X=sp.csr_matrix(X.shape) if protocol != "default" else X,
                            var=pd.DataFrame(index=SYM))
        if protocol == "default_scanpy":
            a.raw = anndata.AnnData(X=X, var=pd.DataFrame(index=SYM))
        if protocol == "BGI_ICH_C4":
            a.layers["counts"] = X
    a.obs_names = [f"c{i}" for i in range(20)]
    a.write_h5ad(path)
    return X


@pytest.mark.parametrize("protocol", ["default", "default_scanpy", "Linnarsson", "BGI_ICH_C4"])
def test_protocols(tmp_path, protocol):
    X = _source(tmp_path / "src.h5ad", protocol)
    s = {"sample_id": "S", "load_protocol": protocol, "condition": "ctrl", "sex": "f"}
    r = import_cell_sample(tmp_path / "src.h5ad", tmp_path / "S.h5ad", s,
                           TABLE.drop_duplicates("geneName"))
    a = anndata.read_h5ad(r["path"])
    if protocol == "Linnarsson":
        assert list(a.var_names) == ["ENSG1", "ENSG4", "ENSG8"]  # MT-/mt- and non-ENS dropped
    else:  # first id per symbol; NOVEL1 unmapped -> dropped; MT-CO1 and mt-Nd1 dropped
        assert list(a.var_names) == ["ENSG1", "ENSG4", "ENSG1"]
    cols = [0, 4, 5]
    np.testing.assert_array_equal(a.X.toarray(), X[:, cols].toarray())  # raw counts, untouched
    assert a.uns["sex"] == "f" and (a.obs["dataset"] == "S").all()


def test_run_cells(tmp_path):
    (tmp_path / "in").mkdir()
    _source(tmp_path / "in" / "a.h5ad", "default")
    ref = tmp_path / "ref"
    ref.mkdir()
    TABLE.to_csv(ref / "genes.csv", index=False)
    design = {"schema": "smtools.design/1", "project": "p", "species": "human",
              "references": {"gene_ids": "genes.csv"}, "spatial_samples": [],
              "cell_samples": [{"sample_id": "A", "file": "a.h5ad", "status": "include",
                                "file_type": "h5ad", "load_protocol": "default"},
                               {"sample_id": "B", "file": "b.mtx", "status": "include",
                                "file_type": "mtx", "load_protocol": "gene_name_only"}]}
    write_json(design, tmp_path / "d.json", "design")
    m = machine_template(str(tmp_path / "exp"), str(tmp_path), cell_input=str(tmp_path / "in"))
    m["roots"]["reference"] = str(ref)
    write_json(m, tmp_path / "m.json", "machine")
    import os
    os.environ["SMTOOLS_REFERENCE"] = str(ref)
    try:
        rows = {r["sample_id"]: r for r in run_cells(tmp_path / "d.json", tmp_path / "m.json")}
    finally:
        del os.environ["SMTOOLS_REFERENCE"]
    assert rows["A"]["action"] == "imported" and rows["B"]["action"] == "refuse"
    log = [json.loads(x) for x in (tmp_path / "exp/p/cell_h5ad/import_log.jsonl").read_text().splitlines()]
    assert log[0]["gene_table"] == "genes.csv"
