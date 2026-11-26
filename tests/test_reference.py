import pandas as pd
import pytest

from smtools.reference import find
from smtools.reference.gene_pool import GenePoolPolicy, self_test
from smtools.reference.hgnc import derive_gene_pool, derive_locus
from smtools.reference.mgi import derive_biotypes
from smtools.reference.orthogroups import coverage_report, read_source, to_gene_level


def test_gene_pool_self_test():
    assert self_test(verbose=False)


def test_shipped_human_table():
    t = pd.read_csv(find("gene_pool_human.csv"))
    assert set(t.category) == {"mito", "ribosomal"} and len(t) > 2000
    pol = GenePoolPolicy(species="human")
    ev = pol.evaluate(["MT-CO1", "RPL13", "RPL13AP5", "GFAP", "RPS6KA1", "Rpl13"])
    assert list(ev.excluded) == [True, True, True, False, False, True]
    assert ev.loc[ev.gene == "MT-CO1", "reason"].item() == "curated_mitochondrial"


def _hgnc():
    rows = [  # symbol, name, locus_type, location, gene_group
        ("MT-CO1", "mitochondrially encoded cytochrome c oxidase I", "gene with protein product", "mitochondria", ""),
        ("RPL13", "ribosomal protein L13", "gene with protein product", "16q24.3", "L ribosomal proteins"),
        ("RPL13P5", "ribosomal protein L13 pseudogene 5", "pseudogene", "6p21", ""),
        ("RACK1", "receptor for activated C kinase 1", "gene with protein product", "5q35.3", "WD repeat domain containing"),
        ("RPS6KA1", "ribosomal protein S6 kinase A1", "gene with protein product", "1p36", "Ribosomal protein S6 kinase family"),
        ("RIMKLBP2", "ribosomal modification protein rimK like family member B pseudogene 2", "pseudogene", "1q", ""),
        ("RRS1", "ribosome biogenesis regulator 1", "gene with protein product", "8q13", "Ribosome biogenesis factors"),
        ("RNA5S1", "RNA, 5S ribosomal 1", "RNA, ribosomal", "1q42", "5S ribosomal RNAs"),
        ("GFAP", "glial fibrillary acidic protein", "gene with protein product", "17q21", "Intermediate filaments"),
    ]
    h = pd.DataFrame(rows, columns=["symbol", "name", "locus_type", "location", "gene_group"])
    h["hgnc_id"], h["locus_group"], h["ensembl_gene_id"] = range(len(h)), "x", ""
    return h


def test_hgnc_derivation():
    d = derive_gene_pool(_hgnc()).set_index("symbol")
    assert set(d.index) == {"MT-CO1", "RPL13", "RPL13P5", "RACK1", "RNA5S1"}
    assert d.loc["MT-CO1", "category"] == "mito" and d.loc["RPL13", "category"] == "ribosomal"
    shipped = pd.read_csv(find("gene_pool_human.csv"), nrows=1)
    assert list(d.reset_index().columns) == list(shipped.columns)
    assert list(derive_locus(_hgnc()).columns) == ["symbol", "locus_group", "locus_type", "gene_group"]


def test_mgi_biotypes(tmp_path):
    def line(sym, mt, ft, syn=""):
        c = [""] * 12
        c[6], c[9], c[10], c[11] = sym, mt, ft, syn
        return "\t".join(c) + "\n"
    rpt = tmp_path / "MRK_List2.rpt"
    rpt.write_text("header\n" + line("Malat1", "Gene", "lncRNA gene", "Neat2")
                   + line("Gfap", "Gene", "protein coding gene") + line("Neat2", "Gene", "lncRNA gene")
                   + line("Tss1", "TSS cluster", "TSS"))
    d = derive_biotypes(rpt).set_index("symbol")
    assert "Tss1" not in d.index
    assert d.loc["Malat1", "feature_type"] == "lncRNA gene"
    assert d.loc["Neat2", "match"] == "symbol"  # a direct symbol beats a synonym


def test_orthogroup_sources(tmp_path):
    tsv = tmp_path / "Orthogroups.tsv"
    tsv.write_text("Orthogroup\thuman\tmouse\nOG1\tENSG1, ENSG2\tENSMUSG1\nOG2\tENSG3\t\n")
    long = read_source(tsv)
    assert len(long) == 4 and set(long.species) == {"human", "mouse"}
    res = to_gene_level(long)
    assert (res.purity == 1.0).all()
    assert "holding every species: 1" in coverage_report(res)
    bad = tmp_path / "bad.csv"
    bad.write_text("orthogroup,species,gene_id\nOG1,human,G1\nOG2,human,G1\n")
    with pytest.raises(ValueError, match="more than one orthogroup"):
        read_source(bad)
