"""Build the gene partner page from finished gene x gene tables.

The tables are input: how they were made is outside this package. In all of them the ROW is the
fixed gene (gene 1) and the COLUMN its partner. The band in the plot is read back from the same
tables: z is a distance from expected in SDs, so SD = (O - E) / Z.
"""
from __future__ import annotations

import base64
import gzip
import html
import json
import os
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

TOP = {"title", "text", "footer", "start_gene", "gene1", "min_expected", "datasets"}
SET = {"name", "text", "count_label", "genes", "gene_column", "count_column", "z_from", "z_avoided_from",
       "O", "E", "Z", "P"}
TABLES = ("O", "E", "Z", "P")
MISSING = 32767          # int16 code of 'not measured or not testable'
CHUNK = 256              # gene files per folder


def load_config(path):
    with open(path) as f:
        c = json.load(f)
    if not isinstance(c, dict) or not isinstance(c.get("datasets"), list) or len(c["datasets"]) not in (1, 2):
        raise ValueError(f"{path}: 'datasets' must be a list of one or two datasets")
    if set(c) - TOP:
        raise ValueError(f"{path}: unknown settings {sorted(set(c) - TOP)}")
    for d in c["datasets"]:
        name = d.get("name", "?")
        if set(d) - SET:
            raise ValueError(f"dataset {name}: unknown settings {sorted(set(d) - SET)}")
        for k in ("z_from", "z_avoided_from"):
            if not d.get(k, 1) > 0:
                raise ValueError(f"dataset {name}: {k} must be above 0 (for avoided partners it is the size of a negative z)")
        need = {"name", "genes", "O", "E", "Z"} - set(d)
        if need:
            raise ValueError(f"dataset {name}: missing settings {sorted(need)}")
    if len({d["name"] for d in c["datasets"]}) != len(c["datasets"]):
        raise ValueError(f"{path}: the datasets need different names")
    return c


class Dataset:
    def __init__(self, d, root):
        at = lambda p: os.path.join(root, os.path.expanduser(p))  # an absolute path stays as it is
        self.d = d
        self.genes, self.n = read_genes(at(d["genes"]), d.get("gene_column", "gene"), d.get("count_column", "count"))
        G = len(self.genes)
        self.M = {k: np.load(at(d[k]), mmap_mode="r") for k in TABLES if k in d}
        for k, m in self.M.items():
            if m.shape != (G, G):
                raise ValueError(f"dataset {d['name']}: {k} is {m.shape}, but {d['genes']} lists {G} genes")
        self.row = {g: i for i, g in enumerate(self.genes)}

    def read(self, i):
        """All partners of gene i, with everything that cannot be tested set to NaN."""
        v = {k: np.array(m[i], float) for k, m in self.M.items()}
        ok = np.isfinite(v["O"]) & np.isfinite(v["E"]) & np.isfinite(v["Z"]) & (v["E"] > 0)
        ok[i] = False
        for k in v:
            v[k][~ok] = np.nan
        return v


def read_genes(path, gene, count):
    """(names, counts) from the csv that goes with the tables."""
    t = pd.read_csv(path, keep_default_na=False)
    names, n = t[gene].astype(str).to_numpy(), t[count].to_numpy(float)
    u, k = np.unique(names, return_counts=True)
    if (k > 1).any():
        raise ValueError(f"{path}: gene names must be unique; repeated: {', '.join(u[k > 1][:5])}")
    return names, n


def band(n, v, bins=40):
    """The line and band of the plot: [partner count, expected, SD], as medians over partners of similar count."""
    with np.errstate(divide="ignore", invalid="ignore"):
        s = (v["O"] - v["E"]) / v["Z"]
    k = np.flatnonzero(np.isfinite(s) & (s > 0) & (n > 0))
    if not len(k):
        return []
    k = k[np.argsort(n[k], kind="stable")]
    parts = np.array_split(k, min(bins, max(1, len(k) // 20)))
    return [[float(f"{np.median(x[q]):.5g}") for x in (n, v["E"], s)] for q in parts]


def encode(v):
    """int16 codes: O and E as 1000 log2, z as 200 sqrt|z| with its sign, p as 100 log10."""
    out = []
    for k in TABLES:
        if k not in v:
            continue
        x = v[k]
        with np.errstate(divide="ignore", invalid="ignore"):
            if k in "OE":
                y = 1000 * np.log2(x)                       # 0 becomes -inf, the lowest code, read back as 0
            elif k == "Z":
                y = 200 * np.sign(x) * np.sqrt(np.abs(x))
            else:
                y = 100 * np.log10(np.maximum(x, 1e-300))
        out.append(np.where(np.isnan(x), MISSING, np.clip(np.round(np.nan_to_num(y, neginf=-32768)), -32768, MISSING - 1)))
    return np.concatenate(out).astype("<i2")


def pack(codes):
    b = codes.view(np.uint8).reshape(-1, 2)                 # low bytes, then high bytes: compresses better
    return base64.b64encode(gzip.compress(b[:, 0].tobytes() + b[:, 1].tobytes(), 6, mtime=0)).decode()


def _chosen(want, genes, root):
    if want in (None, "all"):
        return list(genes)
    if isinstance(want, str):
        with open(os.path.join(root, os.path.expanduser(want))) as f:
            want = f.read().split()
    want = list(dict.fromkeys(want))
    unknown = sorted(set(want) - set(genes))
    if unknown:
        raise ValueError(f"gene1: {len(unknown)} genes are in none of the datasets, such as {', '.join(unknown[:5])}")
    if not want:
        raise ValueError("gene1: the list is empty")
    return want


def build_page(config, out, threads=4):
    """Write <out>/index.html and <out>/data/. Returns the numbers of what was written."""
    c = load_config(config)
    root = os.path.dirname(os.path.abspath(config))
    sets = [Dataset(d, root) for d in c["datasets"]]
    genes = list(dict.fromkeys(g for s in sets for g in s.genes))        # a gene of one dataset only is kept
    index = {g: i for i, g in enumerate(genes)}
    for s in sets:
        s.at = np.array([index[g] for g in s.genes])
    gene1 = _chosen(c.get("gene1"), genes, root)
    start = c.get("start_gene", gene1[0])
    if start not in set(gene1):
        raise ValueError(f"start_gene {start} is not among the genes to choose")
    data = os.path.join(out, "data")
    if os.path.isdir(data) and os.listdir(data) and not os.path.exists(os.path.join(data, "meta.js")):
        raise ValueError(f"{data} holds files that are not of this page: choose another folder")
    for k in {index[g] // CHUNK for g in gene1}:
        os.makedirs(os.path.join(data, str(k)), exist_ok=True)

    def one(g):
        rec = []
        for s in sets:
            i = s.row.get(g)
            if i is None:
                rec.append(None)
                continue
            v = s.read(i)
            full = {}
            for k, x in v.items():
                full[k] = np.full(len(genes), np.nan)
                full[k][s.at] = x
            rec.append({"band": band(s.n, v), "d": pack(encode(full))})
        text = f"REC({index[g]},{json.dumps(rec, separators=(',', ':'))})"
        path = os.path.join(data, str(index[g] // CHUNK), f"{index[g]}.js")
        with open(path + ".tmp", "w") as f:
            f.write(text)
        os.replace(path + ".tmp", path)
        return len(text)

    with ThreadPoolExecutor(threads) as ex:
        size = sum(ex.map(one, gene1))
    meta = {"title": c.get("title", "Gene partner explorer"), "text": c.get("text", ""), "footer": c.get("footer", ""),
            "start": start, "genes": genes, "gene1": [index[g] for g in gene1], "min_expected": c.get("min_expected", 5),
            "chunk": CHUNK, "sets": []}
    for s in sets:
        n = np.zeros(len(genes))
        n[s.at] = s.n
        meta["sets"].append({"name": s.d["name"], "text": s.d.get("text", ""), "count": s.d.get("count_label", "Detections"),
                             "z": s.d.get("z_from", 4), "zn": s.d.get("z_avoided_from", s.d.get("z_from", 4)),
                             "n": [int(x) if x == int(x) else round(float(x), 3) for x in n],
                             "tables": [k for k in TABLES if k in s.M]})
    text = "META(" + json.dumps(meta, separators=(",", ":"), allow_nan=False) + ")"
    with open(os.path.join(data, "meta.js"), "w") as f:
        f.write(text)
    with open(os.path.join(os.path.dirname(__file__), "page.html"), encoding="utf-8") as f:
        page = f.read().replace("<title></title>", f"<title>{html.escape(meta['title'])}</title>")
    index_file = os.path.join(out, "index.html")
    with open(index_file, "w", encoding="utf-8") as f:
        f.write(page)
    return {"index": index_file, "gene1": len(gene1), "partners": len(genes), "bytes": size + len(text) + len(page)}
