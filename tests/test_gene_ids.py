import anndata
import numpy as np
import pandas as pd
import scipy.sparse as sp

from smtools.reference.genes import build, id_to_symbol, remap_h5ad, symbol_to_id


def test_hpa_priority(tmp_path):
    (tmp_path / "hpa.csv").write_text("﻿geneID,geneName\nENSG01,PCP4\nENSG05,GFAP\n")
    (tmp_path / "ens.csv").write_text(
        "geneID,geneName\nENSG99,PCP4\nENSG01,PCP4\nENSG05,GFAP\nENSG07.3,MALAT1\n"
        "ENSG20,XLOC\nENSG21,XLOC\nENSG30,YLOC\nENSG31,YLOC\n")
    (tmp_path / "old.csv").write_text("geneID,geneName\nENSG21.4,XLOC\n")
    t = build(tmp_path / "hpa.csv", tmp_path / "ens.csv", tmp_path / "old.csv")
    s2i, i2s = symbol_to_id(t), id_to_symbol(t)
    assert s2i["PCP4"] == "ENSG01" and i2s["ENSG99"] == "PCP4"     # HPA wins; alt id still maps
    assert s2i["MALAT1"] == "ENSG07"                                # non-coding, version stripped
    assert s2i["XLOC"] == "ENSG21"                                  # the id shared with the older table
    rules = t[t.primary].set_index("geneName")["rule"]
    assert rules["PCP4"] == "hpa" and rules["XLOC"] == "older_id" and rules["YLOC"] == "first"
    assert t.groupby("geneName")["primary"].sum().eq(1).all()        # one primary id per symbol


def test_remap_never_creates_duplicates(tmp_path):
    t = pd.DataFrame({"geneID": ["ENSG01", "ENSG99"], "geneName": ["MATR3", "MATR3"],
                      "primary": [True, False], "rule": "hpa", "in_hpa": [True, False]})
    a = anndata.AnnData(X=sp.csr_matrix(np.ones((2, 2))),
                        var=pd.DataFrame({"geneName": ["MATR3", "MATR3-1"]}, index=["ENSG99", "ENSG01"]))
    p = tmp_path / "s.h5ad"
    a.write_h5ad(p)
    r = remap_h5ad(p, t, dry_run=False)
    assert r["kept_to_avoid_duplicate"] == 1 and r["duplicate_ids_after"] == 0
    assert list(anndata.read_h5ad(p).var_names) == ["ENSG99", "ENSG01"]


def test_remap_h5ad(tmp_path):
    t = pd.DataFrame({"geneID": ["ENSG01", "ENSG99"], "geneName": ["PCP4", "PCP4"],
                      "primary": [True, False], "rule": "hpa", "in_hpa": [True, False]})
    a = anndata.AnnData(X=sp.csr_matrix(np.ones((2, 2))),
                        var=pd.DataFrame({"geneName": ["PCP4", "NEW1"]}, index=["ENSG99", "ENSGX"]))
    p = tmp_path / "s.h5ad"
    a.write_h5ad(p)
    assert remap_h5ad(p, t)["ids_changed"] == 1               # dry run reports, writes nothing
    assert list(anndata.read_h5ad(p).var_names) == ["ENSG99", "ENSGX"]
    r = remap_h5ad(p, t, dry_run=False)
    b = anndata.read_h5ad(p)
    assert list(b.var_names) == ["ENSG01", "ENSGX"] and list(b.var["geneID_original"]) == ["ENSG99", "ENSGX"]
    assert r["duplicate_ids_after"] == 0


def test_remap_hexbin_csv(tmp_path):
    from smtools.reference.genes import remap_hexbin_csv

    t = pd.DataFrame({"geneID": ["ENSG01", "ENSG99", "ENSG05"], "geneName": ["PCP4", "PCP4", "GFAP"],
                      "primary": [True, False, True], "rule": "hpa", "in_hpa": [True, False, True]})
    rows = ("geneID,geneName,hexbin_id,hexbin_i,hexbin_j,L1_region_cluster,MIDCount,median_normalized\n"
            "ENSG99,PCP4,1_2,1,2,3,7,0.1234567890123\n"
            "ENSG05,GFAP,1_2,1,2,3,2,2.5\n"
            "ENSG99,PCP4,4_4,4,4,,1,NA\n")
    p = tmp_path / "s_hexbin_50.csv.gz"
    import gzip
    with gzip.open(p, "wt") as f:
        f.write(rows)
    assert remap_hexbin_csv(p, t)["ids_changed"] == 1        # dry run
    r = remap_hexbin_csv(p, t, dry_run=False, chunksize=2)   # several chunks
    out = pd.read_csv(p, dtype=str, keep_default_na=False)
    assert list(out.geneID) == ["ENSG01", "ENSG05", "ENSG01"]
    assert list(out.geneID_original) == ["ENSG99", "ENSG05", "ENSG99"]
    # every other value is unchanged, as text
    orig = pd.read_csv(pd.io.common.StringIO(rows), dtype=str, keep_default_na=False)
    for c in orig.columns.drop("geneID"):
        assert list(out[c]) == list(orig[c]), c
    assert r["rows"] == 3 and r["duplicate_ids_after"] == 0


def test_symbol_index_layout_and_h5ad_map(tmp_path):
    from smtools.reference.genes import h5ad_id_map

    t = pd.DataFrame({"geneID": ["ENSG01", "ENSG99"], "geneName": ["PCP4", "PCP4"],
                      "primary": [True, False], "rule": "hpa", "in_hpa": [True, False]})
    a = anndata.AnnData(X=sp.csr_matrix(np.ones((2, 2))),
                        var=pd.DataFrame({"geneID": ["ENSG99", "ENSGX"]}, index=["PCP4", "NEW1"]))
    p = tmp_path / "old_layout.h5ad"
    a.write_h5ad(p)
    r = remap_h5ad(p, t, dry_run=False)
    b = anndata.read_h5ad(p)
    assert r["layout"] == "ensembl_in_var/geneID" and list(b.var["geneID"]) == ["ENSG01", "ENSGX"]
    assert list(b.var_names) == ["PCP4", "NEW1"] and h5ad_id_map(p) == {"ENSG99": "ENSG01"}


# --- add_ids_h5ad: files remap_h5ad cannot treat ---------------------------------------

def _table():
    return pd.DataFrame({"geneID": ["ENSG01", "ENSG99", "ENSG05", "ENSG07"],
                         "geneName": ["PCP4", "PCP4", "GFAP", "MALAT1"],
                         "primary": [True, False, True, True], "rule": "hpa",
                         "in_hpa": [True, False, True, False]})


def _write(p, var, n_obs=3):
    X = sp.csr_matrix(np.arange(n_obs * len(var), dtype=np.float32).reshape(n_obs, len(var)))
    anndata.AnnData(X=X, var=var).write_h5ad(p)
    return X


def test_add_ids_fills_categorical_gaps(tmp_path):
    """Remaps existing ids, fills gaps by symbol, never gives an id twice, keeps it categorical."""
    from smtools.reference.genes import add_ids_h5ad

    var = pd.DataFrame({"geneID": pd.Categorical(["ENSG99", None, "ENSG05", None, None])},
                       index=["PCP4", "GFAP", "GFAP_alt", "MALAT1", "NOVEL"])
    p = tmp_path / "cat.h5ad"
    X = _write(p, var)
    r = add_ids_h5ad(p, _table())                                     # dry run
    assert (r["ids_changed"], r["filled"], r["fill_blocked"], r["still_missing"]) == (1, 1, 1, 2)
    assert anndata.read_h5ad(p).var["geneID"].isna().sum() == 3       # nothing written
    add_ids_h5ad(p, _table(), dry_run=False)
    b = anndata.read_h5ad(p)
    assert isinstance(b.var["geneID"].dtype, pd.CategoricalDtype)
    assert b.var["geneID"].astype(object).where(b.var["geneID"].notna(), None).tolist() == \
        ["ENSG01", None, "ENSG05", "ENSG07", None]
    assert list(b.var["geneID_original"]) == ["ENSG99", "", "ENSG05", "", ""]
    assert list(b.var_names) == ["PCP4", "GFAP", "GFAP_alt", "MALAT1", "NOVEL"]
    assert (b.X != X).nnz == 0


def test_add_ids_symbol_only_adds_column(tmp_path):
    from smtools.reference.genes import add_ids_h5ad

    p = tmp_path / "sym.h5ad"
    _write(p, pd.DataFrame({"geneName": ["GFAP", "PCP4", "NOVEL"]}, index=["GFAP", "PCP4", "NOVEL"]))
    r = add_ids_h5ad(p, _table(), dry_run=False)
    b = anndata.read_h5ad(p)
    assert r["target"] == "geneID (new)" and r["filled"] == 2
    assert b.var["geneID"].tolist()[:2] == ["ENSG05", "ENSG01"] and pd.isna(b.var["geneID"].iloc[2])
    assert "geneID_original" not in b.var.columns                     # nothing to keep


def test_add_ids_from_sibling_ids(tmp_path):
    """`ids` aligned with var (same genes, same order in a sibling file) beat the symbol lookup."""
    from smtools.reference.genes import add_ids_h5ad

    p = tmp_path / "cite.h5ad"
    _write(p, pd.DataFrame({"geneName": ["PCP4", "PCP4", "AQP4"], "modality": ["RNA", "RNA", "protein"]},
                           index=["PCP4", "PCP4-1", "AQP4"]))
    add_ids_h5ad(p, _table(), dry_run=False, ids=["ENSG01", "ENSG99", None])
    g = anndata.read_h5ad(p).var["geneID"]
    assert g.tolist()[:2] == ["ENSG01", "ENSG99"] and pd.isna(g.iloc[2])   # alt locus kept apart


def test_add_ids_mixed_id_index(tmp_path):
    """An index named as an id but holding symbols where no id was found: those get the id."""
    from smtools.reference.genes import add_ids_h5ad

    var = pd.DataFrame({"gene_name": ["PCP4", "GFAP", "NOVEL"]},
                       index=pd.Index(["ENSG99", "GFAP", "NOVEL"], name="ensembl_gene_id"))
    p = tmp_path / "mixed.h5ad"
    _write(p, var)
    r = add_ids_h5ad(p, _table(), dry_run=False)
    b = anndata.read_h5ad(p)
    assert r["target"] == "index" and list(b.var_names) == ["ENSG01", "ENSG05", "NOVEL"]
    assert list(b.var["geneID_original"]) == ["ENSG99", "GFAP", "NOVEL"]


def _merge_table():
    # PCP4: primary ENSG01, alternate ENSG99. GFAP: only ENSG05. LONE: alternate ENSG77 whose
    # primary ENSG70 is not in the file (nothing to merge into).
    return pd.DataFrame({"geneID": ["ENSG01", "ENSG99", "ENSG05", "ENSG70", "ENSG77"],
                         "geneName": ["PCP4", "PCP4", "GFAP", "LONE", "LONE"],
                         "primary": [True, False, True, True, False], "rule": "hpa",
                         "in_hpa": [True, False, True, False, False]})


def _merge_file(p):
    # columns: ENSG01 PCP4 | ENSG05 GFAP | ENSG99 (PCP4 alt, mislabelled "CLVS2") | ENSG77 | ENSGNOT
    X = sp.csr_matrix(np.array([[1, 0, 2, 0, 0],      # row with target + alt -> 3 in one entry
                                [0, 3, 0, 0, 0],
                                [0, 0, 4, 0, 0],      # alt alone -> moves to target column
                                [0, 0, 0, 5, 6]], dtype=np.int64))
    I = sp.csr_matrix(np.array([[1, 0, 1, 0, 0], [0, 1, 0, 0, 0], [0, 0, 2, 0, 0],
                                [0, 0, 0, 1, 0]], dtype=np.int64))
    var = pd.DataFrame({"geneName": pd.Categorical(["PCP4", "GFAP", "CLVS2", "LONE", "XYZ"]),
                        "geneID_original": ["ENSG01", "ENSG05", "ENSG99", "ENSG77", "ENSGNOT"]},
                       index=["ENSG01", "ENSG05", "ENSG99", "ENSG77", "ENSGNOT"])
    obs = pd.DataFrame({"bin_x": [1, 2, 3, 4], "bin_y": [1, 1, 1, 1]}, index=list("abcd"))
    a = anndata.AnnData(X=X, obs=obs, var=var, layers={"intron": I})
    a.obsm["spatial"] = np.arange(8).reshape(4, 2)
    a.uns["bin_size"] = 10
    a.write_h5ad(p)
    return a


def test_merge_alternates_dry_run_writes_nothing(tmp_path):
    from smtools.reference.genes import merge_alternates_h5ad

    p = tmp_path / "s.h5ad"
    _merge_file(p)
    before = p.read_bytes()
    r = merge_alternates_h5ad(p, _merge_table())
    assert r["merged_ids"] == 1 and r["merge_map"] == {"ENSG99": "ENSG01"}
    assert r["counts_moved"] == 6 and r["within_row_collisions"] == 1
    assert p.read_bytes() == before


def test_merge_alternates_h5ad(tmp_path):
    from smtools.reference.genes import merge_alternates_h5ad

    p = tmp_path / "s.h5ad"
    a = _merge_file(p)
    r = merge_alternates_h5ad(p, _merge_table(), dry_run=False)
    b = anndata.read_h5ad(p)
    assert list(b.var_names) == ["ENSG01", "ENSG05", "ENSG77", "ENSGNOT"]   # alt column gone
    assert list(b.var["geneName"]) == ["PCP4", "GFAP", "LONE", "XYZ"]
    assert list(b.var["merged_from"]) == ["ENSG99", "", "", ""]
    assert b.X.toarray().tolist() == [[3, 0, 0, 0], [0, 3, 0, 0], [4, 0, 0, 0], [0, 0, 5, 6]]
    assert b.layers["intron"].toarray().tolist() == [[2, 0, 0, 0], [0, 1, 0, 0], [2, 0, 0, 0],
                                                    [0, 0, 1, 0]]
    assert b.X.sum() == a.X.sum() and b.layers["intron"].sum() == a.layers["intron"].sum()
    assert b.obs.equals(a.obs) and (b.obsm["spatial"] == a.obsm["spatial"]).all()
    assert b.uns["bin_size"] == 10
    assert r["counts_moved"] == 6 and b.X.nnz == a.X.nnz - 1
    assert merge_alternates_h5ad(p, _merge_table())["merged_ids"] == 0     # idempotent


def test_merge_alternates_only(tmp_path):
    from smtools.reference.genes import merge_alternates_h5ad

    p = tmp_path / "s.h5ad"
    _merge_file(p)
    assert merge_alternates_h5ad(p, _merge_table(), only=[])["merged_ids"] == 0
    assert merge_alternates_h5ad(p, _merge_table(), only=["ENSG99"])["merged_ids"] == 1


def test_merge_alternates_hexbin_csv(tmp_path):
    from smtools.reference.genes import merge_alternates_hexbin_csv

    rows = ("geneID,geneID_original,geneName,hexbin_id,hexbin_i,hexbin_j,L1_region_cluster,MIDCount,median_normalized\n"
            "ENSG01,ENSG01,PCP4,1_2,1,2,3,1,0.5\n"
            "ENSG01,ENSG01,PCP4,4_4,4,4,3,2,1.25\n"
            "ENSG05,ENSG05,GFAP,1_2,1,2,3,2,2.5\n"
            "ENSG99,ENSG99,CLVS2,1_2,1,2,3,7,0.1234567890123\n"
            "ENSG99,ENSG99,CLVS2,9_9,9,9,1,1,0.75\n")
    p = tmp_path / "h.csv.gz"
    pd.read_csv(__import__("io").StringIO(rows), dtype=str).to_csv(p, index=False)
    r = merge_alternates_hexbin_csv(p, {"ENSG99": "ENSG01"}, dry_run=False, chunksize=2)
    h = pd.read_csv(p, dtype=str, keep_default_na=False)
    assert list(h.columns) == rows.splitlines()[0].split(",")
    assert list(h.geneID) == ["ENSG01", "ENSG01", "ENSG01", "ENSG05"]       # order kept, alt gone
    assert set(h.geneName[h.geneID == "ENSG01"]) == {"PCP4"}
    m = h[h.geneID == "ENSG01"].set_index("hexbin_id")
    assert m.loc["1_2", "MIDCount"] == "8" and abs(float(m.loc["1_2", "median_normalized"]) - 0.6234567890123) < 1e-12
    assert m.loc["9_9", "MIDCount"] == "1" and m.loc["4_4", "median_normalized"] == "1.25"
    assert h.loc[h.geneID == "ENSG05", "median_normalized"].item() == "2.5"   # untouched text
    assert r["rows_before"] == 5 and r["rows_after"] == 4


def test_gene_name_map():
    from smtools.reference.genes import gene_name_map

    t = pd.DataFrame({"geneID": ["ENSG01", "ENSG99"], "geneName": ["OR2T7", "PCP4"],
                      "primary": [True, True], "rule": "hpa", "in_hpa": [True, True]})
    m = gene_name_map(["ENSG01", "ENSG50", "ENSG60"], t, {"ENSG50": "SEPTIN14P"})
    assert m == {"ENSG01": "OR2T7", "ENSG50": "SEPTIN14P", "ENSG60": "ENSG60"}
    t2 = pd.concat([t, pd.DataFrame({"geneID": ["ENSG99"], "geneName": ["PCP4B"], "primary": [True],
                                     "rule": "ensembl", "in_hpa": [True]})])
    m = gene_name_map(["ENSG99", "ENSG01"], t2, current={"ENSG99": "PCP4B", "ENSG01": "PCP4B"})
    assert m == {"ENSG99": "PCP4B", "ENSG01": "OR2T7"}       # a valid current name stays


def test_rename_genes_h5ad(tmp_path):
    from smtools.reference.genes import rename_genes_h5ad

    a = anndata.AnnData(X=sp.csr_matrix(np.arange(6.0).reshape(2, 3)),
                        var=pd.DataFrame({"geneName": ["OR2T7", "OR2T7", "PCP4"]},
                                         index=["ENSG01", "ENSG50", "ENSG99"]))
    p = tmp_path / "s.h5ad"
    a.write_h5ad(p)
    m = {"ENSG01": "OR2T7", "ENSG50": "ENSG50", "ENSG99": "PCP4"}
    r = rename_genes_h5ad(p, m)
    assert r["renamed"] == 1 and r["duplicate_names_before"] == 1 and r["duplicate_names_after"] == 0
    assert list(anndata.read_h5ad(p).var["geneName"]) == ["OR2T7", "OR2T7", "PCP4"]   # dry run
    rename_genes_h5ad(p, m, dry_run=False)
    b = anndata.read_h5ad(p)
    assert list(b.var["geneName"]) == ["OR2T7", "ENSG50", "PCP4"]
    assert list(b.var["geneName_original"]) == ["OR2T7", "OR2T7", "PCP4"]
    assert (b.X.toarray() == a.X.toarray()).all() and list(b.var_names) == list(a.var_names)
    rename_genes_h5ad(p, {"ENSG50": "X1"}, dry_run=False)                  # original kept
    assert list(anndata.read_h5ad(p).var["geneName_original"]) == ["OR2T7", "OR2T7", "PCP4"]


def test_rename_genes_hexbin_csv(tmp_path):
    import gzip

    from smtools.reference.genes import rename_genes_hexbin_csv

    rows = ("geneID,geneID_original,geneName,hexbin_id,L1_region_cluster,MIDCount,median_normalized\n"
            "ENSG50,ENSG50,OR2T7,1_2,3,7,0.1234567890123\n"
            "ENSG01,ENSG01,OR2T7,1_2,3,2,2.5\n"
            "ENSG50,ENSG50,OR2T7,4_4,,1,NA\n")
    p = tmp_path / "h.csv.gz"
    with gzip.open(p, "wt") as f:
        f.write(rows)
    m = {"ENSG01": "OR2T7", "ENSG50": "ENSG50"}
    assert rename_genes_hexbin_csv(p, m)["renamed"] == 1
    assert gzip.open(p, "rt").read() == rows                                  # dry run
    rename_genes_hexbin_csv(p, m, dry_run=False, chunksize=2)
    out = gzip.open(p, "rt").read().splitlines()
    assert out[0] == "geneID,geneID_original,geneName,geneName_original,hexbin_id,L1_region_cluster,MIDCount,median_normalized"
    assert out[1] == "ENSG50,ENSG50,ENSG50,OR2T7,1_2,3,7,0.1234567890123"
    assert out[2] == "ENSG01,ENSG01,OR2T7,OR2T7,1_2,3,2,2.5"
    assert out[3] == "ENSG50,ENSG50,ENSG50,OR2T7,4_4,,1,NA"
