"""Experiment configuration as three JSON files, split by what each one is about.

design.json   what the experiment IS: samples, files, metadata. Travels with the data.
params.json   how the analysis is DONE. Changing a value changes results.
machine.json  where it RUNS: input roots, scratch, envs. Per computer, never shared.

    from smtools.config import load_design, load_params, load_machine
    design = load_design(path)          # validated against design.schema.json
    machine = load_machine()            # ~/.config/smtools/machine.json or $SMTOOLS_MACHINE

JSON has no comments: every object accepts a "note" field instead, and an excluded
sample must carry an "exclude_reason".
"""
from __future__ import annotations

import json
import os
from pathlib import Path

SCHEMA_DIR = Path(__file__).parent / "schemas"
DEFAULT_MACHINE = Path("~/.config/smtools/machine.json").expanduser()
PARAM_DEFAULTS = {"import": {"bin_size": 10, "chunk": 20_000_000, "tissue_mask": False},
                  "l1_niches": {}}  # niche defaults live in smtools.niches.segment.DEFAULTS


class ConfigError(ValueError):
    pass


def schema(kind: str) -> dict:
    return json.loads((SCHEMA_DIR / f"{kind}.schema.json").read_text())


def validate(obj: dict, kind: str, where: str = "") -> dict:
    """Validate `obj` against the named schema; raise ConfigError listing every problem."""
    import jsonschema

    v = jsonschema.Draft202012Validator(schema(kind))
    errs = sorted(v.iter_errors(obj), key=lambda e: list(e.absolute_path))
    if errs:
        lines = [f"  {'/'.join(map(str, e.absolute_path)) or '(top)'}: {e.message}" for e in errs[:25]]
        more = f"\n  ... and {len(errs) - 25} more" if len(errs) > 25 else ""
        raise ConfigError(f"{where or kind} is not a valid {kind} file:\n" + "\n".join(lines) + more)
    if kind == "design":
        _check_design(obj, where)
    return obj


def _check_design(d: dict, where: str):
    for key in ("spatial_samples", "cell_samples"):
        ids = [s["sample_id"] for s in d.get(key, [])]
        dup = sorted({i for i in ids if ids.count(i) > 1})
        if dup:
            raise ConfigError(f"{where}: duplicate sample_id in {key}: {dup}")


def _load(path, kind):
    path = Path(path).expanduser()
    try:
        obj = json.loads(path.read_text())
    except json.JSONDecodeError as e:
        raise ConfigError(f"{path}: not valid JSON ({e})") from e
    return validate(obj, kind, str(path))


def load_design(path) -> dict:
    return _load(path, "design")


def load_params(path=None) -> dict:
    """Parameters with defaults filled in. With no path, the defaults alone."""
    p = _load(path, "params") if path else {"schema": "smtools.params/1"}
    out = json.loads(json.dumps(p))
    for section, defaults in PARAM_DEFAULTS.items():
        out.setdefault(section, {})
        for k, v in defaults.items():
            out[section].setdefault(k, v)
    return out


def load_machine(path=None) -> dict:
    path = path or os.environ.get("SMTOOLS_MACHINE") or DEFAULT_MACHINE
    if not Path(path).expanduser().exists():
        raise ConfigError(f"no machine file at {path}. Create one with "
                          f"`python -m smtools.config.convert machine --out {DEFAULT_MACHINE}`")
    return _load(path, "machine")


def write_json(obj: dict, path, kind: str | None = None):
    """Validate (if kind is given) and write with stable formatting."""
    if kind:
        validate(obj, kind, str(path))
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False) + "\n")


def sample_species(design: dict, sample: dict) -> str:
    return sample.get("species") or design["species"]


def resolve(root: str, file: str) -> str:
    """A design 'file' is relative to a machine root unless it is absolute."""
    return file if os.path.isabs(file) else os.path.join(root, file)
