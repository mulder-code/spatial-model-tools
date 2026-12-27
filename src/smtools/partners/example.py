"""Made-up tables for the gene partner page. The numbers are drawn at random, not measured,
and only hang together well enough to try the page: this is not a way to make real tables."""
from __future__ import annotations

import json
import os

import numpy as np
import pandas as pd


def write_example(folder, genes=400, seed=0):
    """Two made-up datasets on overlapping gene lists, with three planted groups of 12 genes. Returns page.json."""
    if genes < 60:
        raise ValueError("the example needs at least 60 genes")
    rng = np.random.default_rng(seed)
    os.makedirs(folder, exist_ok=True)
    names = np.array([f"Gene{i:04d}" for i in range(genes)])
    group = np.full(genes, -1)
    group[:36] = np.repeat([0, 1, 2], 12)
    sets = []
    for key, name, unit, depth in (("a", "Dataset A", "Detections", 4000), ("b", "Dataset B", "Counts", 1500)):
        keep = np.sort(rng.choice(genes, genes - 10, replace=False))      # each dataset misses 10 genes
        keep = np.union1d(keep, np.arange(36))
        n = np.round(depth * rng.lognormal(0, 1.1, len(keep))) + 50
        g = group[keep]
        E = np.outer(n, n) / n.sum() * 3
        same = (g[:, None] == g[None]) & (g[:, None] >= 0)
        apart = (g[:, None] == 0) & (g[None] == 1) | (g[:, None] == 1) & (g[None] == 0)
        noise = np.triu(rng.normal(size=E.shape), 1)
        O = np.maximum(np.round(E * np.where(same, 2.5, np.where(apart, 0.4, 1.0)) + (noise + noise.T) * np.sqrt(E)), 0)
        Z = (O - E) / np.sqrt(E)
        for M in (E, Z):
            np.fill_diagonal(M, np.nan)
        for what, M in (("O", O), ("E", E), ("Z", Z)):
            np.save(os.path.join(folder, f"{key}_{what}.npy"), M.astype(np.float32))
        pd.DataFrame({"gene": names[keep], "count": n.astype(int)}).to_csv(os.path.join(folder, f"{key}_genes.csv"), index=False)
        sets.append({"name": name, "text": "Made-up numbers, with three planted groups of twelve genes.", "count_label": unit,
                     "genes": f"{key}_genes.csv",
                     **{w: f"{key}_{w}.npy" for w in ("O", "E", "Z")}})
    path = os.path.join(folder, "page.json")
    with open(path, "w") as f:
        json.dump({"title": "Gene partner explorer, example", "text": "Made-up data, to show how the page works.",
                   "start_gene": "Gene0000", "datasets": sets}, f, indent=2)
    return path
