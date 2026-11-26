"""Check that an h5ad file follows the project spatial h5ad layout.

Required:
    X              CSR counts, one row per (bin, gene) or per spot
    var/geneName   gene symbols (var/_index is accepted as a fallback)
    obsm/spatial   (n_obs, 2) raw coordinates, 1 unit = 0.5 um
                   (obs/x + obs/y accepted as a fallback for older files)
Recommended:
    obs/bin_x, obs/bin_y, uns/species, uns/condition, uns/bin_size
Optional:
    layers/intron
"""
from __future__ import annotations

import h5py

REQUIRED = "required"
RECOMMENDED = "recommended"


def check_project_h5ad(path) -> list:
    """Return a list of (level, message) problems. An empty list means the file conforms."""
    problems = []
    with h5py.File(path, "r") as f:
        if "X" not in f:
            return [(REQUIRED, "no X")]
        x = f["X"]
        if not isinstance(x, h5py.Group) or x.attrs.get("encoding-type") != "csr_matrix":
            problems.append((REQUIRED, "X is not a CSR matrix"))
            return problems
        n_obs, n_var = (int(v) for v in x.attrs["shape"])
        if "var/geneName" in f:
            if len(f["var/geneName"]) != n_var:
                problems.append((REQUIRED, "var/geneName length != number of genes"))
        elif "var/_index" not in f:
            problems.append((REQUIRED, "no var/geneName and no var/_index"))
        else:
            problems.append((RECOMMENDED, "no var/geneName; var/_index used as gene names"))
        if "obsm/spatial" in f:
            shp = f["obsm/spatial"].shape
            if shp != (n_obs, 2):
                problems.append((REQUIRED, f"obsm/spatial has shape {shp}, expected ({n_obs}, 2)"))
        elif "obs/x" in f and "obs/y" in f:
            problems.append((RECOMMENDED, "coordinates in obs/x, obs/y instead of obsm/spatial"))
        else:
            problems.append((REQUIRED, "no obsm/spatial and no obs/x, obs/y"))
        for k in ("obs/bin_x", "obs/bin_y", "uns/species", "uns/condition", "uns/bin_size"):
            if k not in f:
                problems.append((RECOMMENDED, f"no {k}"))
        if "layers/intron" in f:
            if tuple(int(v) for v in f["layers/intron"].attrs["shape"]) != (n_obs, n_var):
                problems.append((REQUIRED, "layers/intron shape differs from X"))
    return problems
