"""gem_to_h5ad against an independent pandas reference, for every supported layout."""
import gzip
import os

import anndata
import numpy as np
import pandas as pd
import pytest

from smtools.io.gem import gem_to_h5ad
from smtools.io.h5ad_format import REQUIRED, check_project_h5ad

BIN = 10


def _raw(n=4000, seed=0, exon=True):
    rng = np.random.default_rng(seed)
    df = pd.DataFrame({
        "gene": rng.choice(["Gfap", "Mbp", "Snap25", "Aqp4", "Rbfox3", "Cx3cr1"], n),
        "x": rng.integers(1000, 1400, n),
        "y": rng.integers(2000, 2300, n),
        "count": rng.integers(1, 4, n).astype(np.int32),
    })
    if exon:
        df["exon"] = rng.integers(0, 2, n).clip(max=df["count"]).astype(np.int32)
    return df


def _reference(df):
    """The (bin, gene) aggregation the converter must reproduce, built with pandas."""
    d = df.copy()
    d["bx"] = d["x"] // BIN
    d["by"] = d["y"] // BIN
    agg = {"count": "sum", "x": "first", "y": "first"}
    if "exon" in d:
        agg["exon"] = "sum"
    g = d.groupby(["bx", "by", "gene"], sort=False).agg(agg).reset_index()
    g["x"] -= d["x"].min()
    g["y"] -= d["y"].min()
    g["bx"] -= d["x"].min() // BIN
    g["by"] -= d["y"].min() // BIN
    return g


def _as_frame(path):
    a = anndata.read_h5ad(path)
    coo = a.X.tocoo()
    out = pd.DataFrame({
        "gene": a.var["geneName"].to_numpy()[coo.col],
        "count": coo.data,
        "x": a.obsm["spatial"][coo.row, 0],
        "y": a.obsm["spatial"][coo.row, 1],
        "bx": a.obs["bin_x"].to_numpy()[coo.row],
        "by": a.obs["bin_y"].to_numpy()[coo.row],
    })
    if "intron" in a.layers:
        out["intron"] = np.asarray(a.layers["intron"][coo.row, coo.col]).ravel()
    return out, a


def _compare(path, df):
    got, a = _as_frame(path)
    ref = _reference(df)
    key = ["bx", "by", "gene"]
    m = ref.merge(got, on=key, suffixes=("_ref", "_got"), how="outer", indicator=True)
    assert (m["_merge"] == "both").all(), "row sets differ"
    np.testing.assert_array_equal(m["count_ref"], m["count_got"])
    np.testing.assert_array_equal(m["x_ref"], m["x_got"])
    np.testing.assert_array_equal(m["y_ref"], m["y_got"])
    if "exon" in df:
        np.testing.assert_array_equal(m["count_ref"] - m["exon"], m["intron"])
    assert int(a.X.sum()) == int(df["count"].sum())
    assert not [p for p in check_project_h5ad(path) if p[0] == REQUIRED]
    return a


LAYOUTS = {
    "5col": (["geneID", "x", "y", "MIDCount", "ExonCount"], {}),
    "6col": (["geneID", "x", "y", "MIDCount", "ExonCount", "ROI"], {"ROI": 1}),
    "7col": (["geneID", "xPos", "yPos", "UMICount", "cellN", "areaID", "region"],
             {"cellN": 0, "areaID": 3, "region": "a"}),
    "9col": (["gene", "x", "y", "umi_count", "cell_label", "gene_area", "rx", "ry", "mask"],
             {"cell_label": 0, "gene_area": 1, "rx": 0, "ry": 0, "mask": 1}),
    "10col": (["chip", "gene", "x", "y", "umi_count", "cell_id", "gene_area", "rx", "ry", "mask"],
              {"chip": "A1", "cell_id": 0, "gene_area": 1, "rx": 0, "ry": 0, "mask": 1}),
}


def _write_gem(df, cols, extra, path, comment=True):
    has_exon = "ExonCount" in cols
    gene_c, x_c, y_c, cnt_c = [c for c in cols if c in
                               ("geneID", "gene", "x", "xPos", "y", "yPos",
                                "MIDCount", "UMICount", "umi_count")]
    out = pd.DataFrame({gene_c: df["gene"], x_c: df["x"], y_c: df["y"], cnt_c: df["count"]})
    if has_exon:
        out["ExonCount"] = df["exon"]
    for k, v in extra.items():
        out[k] = v
    out = out[cols]
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt") as f:
        if comment:
            f.write("#FileFormat=GEMv0.1\n#OffsetX=0\n")
        out.to_csv(f, sep="\t", index=False)


@pytest.mark.parametrize("layout", list(LAYOUTS))
def test_layouts(tmp_path, layout):
    cols, extra = LAYOUTS[layout]
    df = _raw(exon="ExonCount" in cols)
    src = tmp_path / f"s_{layout}.gem.gz"
    _write_gem(df, cols, extra, src, comment=layout == "5col")
    summary = gem_to_h5ad(str(src), str(tmp_path), "s", "mouse", chunk=700)  # several chunks
    a = _compare(summary["path"], df)
    assert a.uns["species"] == "mouse" and a.uns["bin_size"] == BIN
    if layout == "5col":
        assert a.uns["gem_FileFormat"] == "GEMv0.1"


def test_parquet_with_trailing_junk(tmp_path):
    pa = pytest.importorskip("pyarrow")
    import pyarrow.parquet as pq

    df = _raw(exon=False)
    t = pa.table({"gene": df["gene"], "x": df["x"], "y": df["y"],
                  "umi_count": df["count"], "cell_label": np.zeros(len(df), np.int32)})
    src = tmp_path / "total_gene_T1.parquet"
    pq.write_table(t, src, row_group_size=500)
    with open(src, "ab") as f:  # what the BGI exports do
        f.write(os.urandom(8192))
    with pytest.raises(Exception):
        pq.ParquetFile(src).metadata
    summary = gem_to_h5ad(str(src), str(tmp_path), "pq", "macaque", chunk=1200)
    a = _compare(summary["path"], df)
    assert a.uns["gem_parquet_junk_bytes"] == "8192"


def _two_label_gem(path, rows):
    with open(path, "w") as f:
        f.write("#FileFormat=GEMv0.2\ngeneID\tgeneName\tx\ty\tMIDCount\tExonCount\n")
        for r in rows:
            f.write("\t".join(map(str, r)) + "\n")


TABLE = pd.DataFrame({"geneID": ["ENSG01", "ENSG99", "ENSG99"], "geneName": ["OR2T7", "C1orf112", "FIRRM"],
                      "primary": ["True", "True", "False"]})


def test_ensembl_id_key_trusts_the_id(tmp_path):
    # SAW gives "OR2T7" to the real gene (ENSG01) and to an unrelated locus (ENSG50)
    src = tmp_path / "s.gem"
    _two_label_gem(src, [("ENSG01", "OR2T7", 10, 10, 1, 1), ("ENSG50", "OR2T7", 10, 10, 7, 7),
                         ("ENSG50", "OR2T7", 30, 30, 5, 4), ("ENSG99", "C1orf112", 30, 30, 2, 2)])
    s = gem_to_h5ad(str(src), str(tmp_path), "s", "human", tmp_dir=str(tmp_path / "t"), gene_table=TABLE)
    a = anndata.read_h5ad(s["path"])
    v = a.var
    assert list(v.index) == ["ENSG01", "ENSG50", "ENSG99"]               # loci stay separate
    assert list(v.geneName) == ["OR2T7", "ENSG50", "C1orf112"]           # valid SAW name kept
    assert list(v.geneName_original) == ["OR2T7", "OR2T7", "C1orf112"]
    assert dict(zip(v.index, np.asarray(a.X.sum(0)).ravel())) == {"ENSG01": 1, "ENSG50": 12, "ENSG99": 2}
    assert a.uns["gene_key"] == "geneID" and a.uns["gene_name_source"] == "gene_table"
    assert s["gene_key"] == "geneID"


def test_ensembl_id_key_without_table_keeps_saw_names_flagged(tmp_path):
    src = tmp_path / "s.gem"
    _two_label_gem(src, [("ENSG01", "OR2T7", 10, 10, 1, 1), ("ENSG50", "OR2T7", 10, 10, 7, 7)])
    a = anndata.read_h5ad(gem_to_h5ad(str(src), str(tmp_path), "s", "human",
                                      tmp_dir=str(tmp_path / "t"))["path"])
    assert list(a.var.geneName) == ["OR2T7", "OR2T7"] and a.uns["gene_name_source"] == "saw"


def test_symbol_key_trusts_the_symbol(tmp_path):
    src = tmp_path / "s.gem"
    with open(src, "w") as f:
        f.write("geneID\tx\ty\tMIDCount\tExonCount\n"
                "OR2T7\t10\t10\t3\t3\nFIRRM\t10\t10\t1\t0\nNOVEL1\t20\t20\t2\t2\n")
    a = anndata.read_h5ad(gem_to_h5ad(str(src), str(tmp_path), "s", "human",
                                      tmp_dir=str(tmp_path / "t"), gene_table=TABLE)["path"])
    v = a.var
    assert list(v.index) == list(v.geneName)
    assert dict(zip(v.geneName, v.geneID)) == {"OR2T7": "ENSG01", "FIRRM": "", "NOVEL1": ""}  # primary rows only
    assert a.uns["gene_key"] == "geneName" and "geneName_original" not in v
