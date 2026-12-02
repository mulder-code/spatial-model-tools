import json

import anndata
import pytest
import yaml

from smtools.config import ConfigError, load_design, load_machine, load_params, validate, write_json
from smtools.config.convert import machine_template, yaml_to_json
from smtools.io.run_import import run

LEGACY = {
    "tissue": "pons", "species": "human", "project": "proj", "experiment_id": "proj",
    "ensembl_data_file": "genes.csv", "server_dataset": "hsapiens_gene_ensembl",
    "M2_models": [{"M2_model_name": "x"}],
    "spatial_data_files": [
        {"sample_id": "S1", "file_path": "raw/s1.gem", "url": "", "rotation": 0,
         "file_type": "csv", "datatype": "Stereo", "chip_id": "C1", "sex": "f",
         "condition": "control", "sample_origin": "pons", "free_text": "_", "donor": "D7"},
        {"sample_id": "S2", "file_path": "raw/s2.gem", "url": "", "rotation": 90,
         "file_type": "gem", "datatype": "Stereo", "chip_id": "C2", "sex": "m",
         "condition": "control", "sample_origin": "pons", "free_text": "_"},
        {"sample_id": "S1", "file_path": "raw/s1b.gem", "url": "", "rotation": 0,
         "file_type": "gem", "datatype": "Stereo", "chip_id": "C9", "sex": "f",
         "condition": "control", "sample_origin": "pons", "free_text": "_"},
    ],
    "spatial_not_include": [
        {"sample_id": "S3", "file_path": "raw/s3.gem", "url": "", "rotation": 0,
         "file_type": "gem", "datatype": "Stereo", "chip_id": "C3", "sex": "m",
         "condition": "x", "sample_origin": "pons", "free_text": "_"}],
    "cell_data_files": [
        {"file_path": "a.h5ad", "file_type": "h5ad", "load_protocol": "default",
         "sample_id": "N1", "sex": "m", "condition": "control", "sample_origin": "pons",
         "split": "no", "bias": "_", "free_text": "_"},
        {"file_path": "", "file_type": "h5ad", "load_protocol": "", "sample_id": "", "sex": "",
         "condition": "", "sample_origin": "", "split": "", "bias": "", "free_text": "_"}],
}


@pytest.fixture
def converted(tmp_path):
    yp = tmp_path / "proj.yaml"
    yp.write_text(yaml.safe_dump(LEGACY))
    return yaml_to_json(str(yp))


def test_convert(converted):
    design, params, rep = converted
    ids = [s["sample_id"] for s in design["spatial_samples"]]
    assert ids == ["S1", "S2", "S1_C9", "S3"]
    s1 = design["spatial_samples"][0]
    assert s1["metadata"] == {"donor": "D7"} and "note" not in s1 and "rotation_degrees" not in s1
    assert design["spatial_samples"][1]["rotation_degrees"] == 90.0
    assert design["spatial_samples"][2]["metadata"]["original_sample_id"] == "S1"
    assert design["spatial_samples"][3]["status"] == "exclude"
    assert [c["sample_id"] for c in design["cell_samples"]] == ["N1"]
    assert design["references"]["gene_ids"] == "genes.csv"
    assert "M2_models" in rep["not_converted"]
    assert any("placeholder" in w for w in rep["warnings"])


def test_schema_rules(converted):
    design = json.loads(json.dumps(converted[0]))
    design["spatial_samples"][0]["status"] = "exclude"  # no exclude_reason
    with pytest.raises(ConfigError, match="exclude_reason"):
        validate(design, "design")
    design = json.loads(json.dumps(converted[0]))
    design["spatial_samples"][0]["colour"] = "red"  # unknown field: belongs in metadata
    with pytest.raises(ConfigError):
        validate(design, "design")
    design = json.loads(json.dumps(converted[0]))
    design["spatial_samples"][1]["sample_id"] = "S1"
    with pytest.raises(ConfigError, match="duplicate"):
        validate(design, "design")


def test_params_defaults():
    assert load_params()["import"]["bin_size"] == 10


def test_missing_machine(tmp_path, monkeypatch):
    monkeypatch.setenv("SMTOOLS_MACHINE", str(tmp_path / "none.json"))
    with pytest.raises(ConfigError, match="no machine file"):
        load_machine()


def test_run_import(tmp_path, converted, monkeypatch):
    design = converted[0]
    ref = tmp_path / "ref"
    ref.mkdir()
    (ref / "genes.csv").write_text("geneID,geneName\nENSG0A,A\n")
    monkeypatch.setenv("SMTOOLS_REFERENCE", str(ref))
    raw = tmp_path / "in" / "raw"
    raw.mkdir(parents=True)
    (raw / "s1.gem").write_text("geneID\tx\ty\tMIDCount\nA\t5\t5\t1\nB\t25\t5\t2\n")
    (raw / "s2.gem").write_text("geneID\tx\ty\tMIDCount\nA\t5\t5\t1\n")
    write_json(design, tmp_path / "design.json", "design")
    write_json(machine_template(str(tmp_path / "exp"), str(tmp_path / "in"),
                                scratch=str(tmp_path / "scratch")),
               tmp_path / "machine.json", "machine")
    rows = run(tmp_path / "design.json", machine_path=tmp_path / "machine.json")
    act = {r["sample_id"]: (r["action"], r["reason"]) for r in rows}
    assert act["S1"][0] == "imported"
    assert act["S2"][0] == "refuse" and "rotation" in act["S2"][1]
    assert act["S1_C9"][0] == "refuse" and "not found" in act["S1_C9"][1]
    assert act["S3"][0] == "skip" and "excluded" in act["S3"][1]
    out = tmp_path / "exp" / "proj" / "spatial_h5ad"
    a = anndata.read_h5ad(out / "S1_gem.h5ad")
    assert a.uns["species"] == "human" and int(a.X.sum()) == 3
    assert dict(zip(a.var.geneName, a.var.geneID)) == {"A": "ENSG0A", "B": ""}
    assert a.uns["gene_key"] == "geneName"
    log = [json.loads(x) for x in (out / "import_log.jsonl").read_text().splitlines()]
    assert log[0]["sample_id"] == "S1" and log[0]["params"]["bin_size"] == 10
    monkeypatch.setenv("SMTOOLS_REFERENCE", str(tmp_path / "empty"))   # table missing: still imports
    (out / "S1_gem.h5ad").rename(out / "S1_old.h5ad")
    assert run(tmp_path / "design.json", machine_path=tmp_path / "machine.json", samples=["S1"])[0]["action"] == "imported"
    assert "geneID" not in anndata.read_h5ad(out / "S1_gem.h5ad").var
    again = run(tmp_path / "design.json", machine_path=tmp_path / "machine.json", samples=["S1"])
    assert again[0]["action"] == "skip"
    assert load_design(tmp_path / "design.json")["project"] == "proj"
