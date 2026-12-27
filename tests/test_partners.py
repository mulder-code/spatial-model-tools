"""The gene partner page on made-up tables."""
import base64
import gzip
import json
import re

import numpy as np
import pandas as pd
import pytest

from smtools.partners import build_page, write_example


def _js(path):
    return json.loads(re.fullmatch(r"\w+\((.*)\)", path.read_text(), re.S).group(1) if path.name == "meta.js"
                      else "[" + re.fullmatch(r"REC\((.*)\)", path.read_text(), re.S).group(1) + "]")


def _planes(text, genes, tables):
    b = np.frombuffer(gzip.decompress(base64.b64decode(text)), np.uint8).reshape(2, -1)
    c = np.ascontiguousarray(b.T).view("<i2").reshape(len(tables), genes).astype(float)
    c[c == 32767] = np.nan
    return dict(zip(tables, c))


@pytest.fixture
def example(tmp_path):
    return write_example(tmp_path / "in", genes=300), tmp_path


def test_values_survive_the_page(example):
    config, tmp = example
    r = build_page(config, tmp / "out")
    meta = _js(tmp / "out/data/meta.js")
    assert r["gene1"] == r["partners"] == len(meta["genes"]) == 300
    for g in ("Gene0000", "Gene0299"):
        i = meta["genes"].index(g)
        idx, rec = _js(tmp / f"out/data/{i // 256}/{i}.js")
        assert idx == i
        for key, s, m in zip("ab", rec, meta["sets"]):
            names = pd.read_csv(tmp / f"in/{key}_genes.csv")["gene"].tolist()
            if g not in names:
                assert s is None
                continue
            p = _planes(s["d"], len(meta["genes"]), m["tables"])
            at = [meta["genes"].index(x) for x in names]
            row = {k: np.load(tmp / f"in/{key}_{k}.npy")[names.index(g)] for k in "OEZ"}
            me = names.index(g)
            assert np.isnan(p["Z"][i]) and np.isnan(p["Z"]).sum() == len(meta["genes"]) - len(names) + 1
            k = np.arange(len(names)) != me
            O = np.where(p["O"] == -32768, 0, 2 ** (p["O"] / 1000))[at]
            np.testing.assert_allclose(O[k], row["O"][k], rtol=1e-3)
            np.testing.assert_allclose((2 ** (p["E"] / 1000))[at][k], row["E"][k], rtol=1e-3)
            z = (np.sign(p["Z"]) * (p["Z"] / 200) ** 2)[at]
            np.testing.assert_allclose(z[k], row["Z"][k], atol=0.03, rtol=0.01)
            # the band is the SD that the z of the tables implies
            b = np.array(s["band"])
            assert (np.diff(b[:, 0]) >= 0).all()
            np.testing.assert_allclose(b[:, 2], np.sqrt(b[:, 1]), rtol=0.05)


def test_one_dataset_with_p_and_a_gene_list(example):
    config, tmp = example
    c = json.loads(open(config).read())
    d = c["datasets"][0]
    np.save(tmp / "in/a_P.npy", np.full(np.load(tmp / "in/a_O.npy").shape, 1e-5, np.float32))
    d["P"] = "a_P.npy"
    (tmp / "in/list.txt").write_text("Gene0001\nGene0000\n")
    one = tmp / "in/one.json"
    one.write_text(json.dumps({"title": "<b>", "gene1": "list.txt", "datasets": [d]}))
    assert build_page(one, tmp / "one")["gene1"] == 2
    meta = _js(tmp / "one/data/meta.js")
    assert meta["start"] == "Gene0001" and meta["sets"][0]["tables"] == ["O", "E", "Z", "P"]
    assert "<title>&lt;b&gt;</title>" in (tmp / "one/index.html").read_text()


@pytest.mark.parametrize("change, message", [
    (lambda c: c.update(colour="red"), "unknown settings"),
    (lambda c: c["datasets"][0].pop("Z"), "missing settings"),
    (lambda c: c["datasets"][0].update(z_avoided_from=-4), "above 0"),
    (lambda c: c.update(gene1=["Nope"]), "none of the datasets"),
    (lambda c: c["datasets"][0].update(genes="b_short.csv"), "lists 5 genes"),
])
def test_wrong_settings_are_refused(example, change, message):
    config, tmp = example
    pd.read_csv(tmp / "in/b_genes.csv").head(5).to_csv(tmp / "in/b_short.csv", index=False)
    c = json.loads(open(config).read())
    change(c)
    bad = tmp / "in/bad.json"
    bad.write_text(json.dumps(c))
    with pytest.raises(ValueError, match=message):
        build_page(bad, tmp / "bad")
