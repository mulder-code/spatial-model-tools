"""Reference tables: gene pool (mitochondrial/ribosomal), gene loci, biotypes, orthogroups.

Tables are looked up by file name, in order:
  1. shipped with smtools (smtools/reference/data): gene_pool_human.csv
  2. machine.json roots.reference, or $SMTOOLS_REFERENCE
  3. ~/.cache/smtools/reference
Builders (smtools.reference.hgnc, .mgi, .orthogroups) write to the first writable of 2-3.
"""
from __future__ import annotations

import os
from pathlib import Path

DATA = Path(__file__).parent / "data"
CACHE = Path("~/.cache/smtools/reference").expanduser()


def search_path() -> list:
    dirs = [DATA]
    env = os.environ.get("SMTOOLS_REFERENCE")
    if env:
        dirs.append(Path(env).expanduser())
    else:
        try:
            from ..config import load_machine
            r = load_machine().get("roots", {}).get("reference")
            if r:
                dirs.append(Path(r).expanduser())
        except Exception:
            pass
    dirs.append(CACHE)
    return dirs


def find(name: str) -> str | None:
    """Full path of a reference table, or None."""
    for d in search_path():
        p = d / name
        if p.exists():
            return str(p)
    return None


def writable_dir() -> Path:
    d = search_path()[1]
    d.mkdir(parents=True, exist_ok=True)
    return d


def marker_panel(name_or_path: str = "brain", species: str = "human") -> list:
    """Genes to label in figures: a file path (one gene per line, # comments) or a shipped
    panel name (markers_<name>_<species>.txt). Labels only; never used for analysis."""
    p = name_or_path if os.path.exists(str(name_or_path)) else find(f"markers_{name_or_path}_{species}.txt")
    if not p:
        return []
    with open(p) as f:
        return [ln.strip() for ln in f if ln.strip() and not ln.startswith("#")]
