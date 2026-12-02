"""Import a design.json's included samples into project h5ad files.

    python -m smtools.io.run_import --design design.json [--params params.json]
           [--machine machine.json] [--samples A,B] [--overwrite] [--dry-run]
           [--cells]      single-nucleus samples instead of spatial ones

Cell samples resolve against machine roots.cell_input and go to
<roots.experiments>/<project>/cell_h5ad/<sample_id>.h5ad; symbols are mapped to Ensembl ids
with the table named in design references.gene_ids (looked up by smtools.reference.find).

Sources resolve against machine roots.spatial_input; outputs go to
<roots.experiments>/<project>/spatial_h5ad/<sample_id>_gem.h5ad. Existing outputs are
skipped unless --overwrite. Every run appends one line per sample to import_log.jsonl
in that folder, with the params used, so each h5ad records how it was made.

Not handled yet, and refused with a reason rather than imported wrongly:
  - rotation_degrees != 0 (the legacy S1_import rotated at import)
  - comma-separated .csv sources and non-Stereo platforms
"""
from __future__ import annotations

import argparse
import datetime
import json
import logging
import os

from ..config import load_design, load_machine, load_params, resolve, sample_species

log = logging.getLogger(__name__)

GEM_SUFFIXES = (".gem", ".gem.gz", ".txt", ".txt.gz", ".tsv", ".tsv.gz", ".parquet")


def _sniff_tab(path) -> bool:
    import gzip

    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        for ln in f:
            if not ln.startswith("#"):
                return "\t" in ln
    return False


def plan(design: dict, machine: dict, samples=None, overwrite=False) -> list:
    """One entry per spatial sample: what would happen to it, and why."""
    out_dir = os.path.join(machine["roots"]["experiments"], design["project"], "spatial_h5ad")
    wanted = set(samples) if samples else None
    rows = []
    for s in design["spatial_samples"]:
        sid = s["sample_id"]
        if wanted is not None and sid not in wanted:
            continue
        src = resolve(machine["roots"]["spatial_input"], s["file"]) if s["file"] else ""
        out = os.path.join(out_dir, f"{sid}_gem.h5ad")
        row = {"sample_id": sid, "src": src, "out": out, "action": "import", "reason": ""}
        if s["status"] != "include":
            row.update(action="skip", reason=f"excluded: {s.get('exclude_reason', '')}")
        elif os.path.exists(out) and not overwrite:
            row.update(action="skip", reason="output exists (use --overwrite)")
        elif s.get("platform", "Stereo") != "Stereo":
            row.update(action="refuse", reason=f"platform {s['platform']} has no smtools reader yet")
        elif s.get("rotation_degrees", 0) != 0:
            row.update(action="refuse", reason=f"rotation {s['rotation_degrees']} deg is not "
                                               f"supported by smtools import yet")
        elif not src or not os.path.exists(src):
            row.update(action="refuse", reason=f"source not found: {src or '(no file)'}")
        elif not src.endswith(GEM_SUFFIXES) and not _sniff_tab(src):
            row.update(action="refuse", reason="not a tab-separated GEM or a parquet file")
        rows.append(row)
    if wanted:
        missing = wanted - {r["sample_id"] for r in rows}
        for sid in sorted(missing):
            rows.append({"sample_id": sid, "action": "refuse", "reason": "not in design.json"})
    return rows


def plan_cells(design: dict, machine: dict, samples=None, overwrite=False) -> list:
    from .cells import PROTOCOLS

    out_dir = os.path.join(machine["roots"]["experiments"], design["project"], "cell_h5ad")
    root = machine["roots"].get("cell_input", "")
    wanted = set(samples) if samples else None
    rows = []
    for s in design.get("cell_samples", []):
        sid = s["sample_id"]
        if wanted is not None and sid not in wanted:
            continue
        src = resolve(root, s["file"]) if s["file"] else ""
        out = os.path.join(out_dir, f"{sid}.h5ad")
        row = {"sample_id": sid, "src": src, "out": out, "action": "import", "reason": ""}
        if s["status"] != "include":
            row.update(action="skip", reason=f"excluded: {s.get('exclude_reason', '')}")
        elif os.path.exists(out) and not overwrite:
            row.update(action="skip", reason="output exists (use --overwrite)")
        elif s.get("file_type", "h5ad") != "h5ad" or s.get("load_protocol", "default") not in PROTOCOLS:
            row.update(action="refuse", reason=f"{s.get('file_type')}/{s.get('load_protocol')} "
                                               f"has no smtools reader yet")
        elif not src or not os.path.exists(src):
            row.update(action="refuse", reason=f"source not found: {src or '(no file)'}")
        rows.append(row)
    return rows


def _gene_table(design):
    from ..reference import find, search_path
    from .cells import load_gene_table

    name = design.get("references", {}).get("gene_ids")
    if not name:
        return None
    path = find(name)
    if path is None:
        raise FileNotFoundError(
            f"gene table {name!r} (design references.gene_ids) not found in "
            f"{[str(d) for d in search_path()]}. Name one of the files there explicitly.")
    return load_gene_table(path)


def _gene_table_rows(design):
    """Every row of the design's gene table (geneID, geneName[, primary]), or None.

    Spatial import needs both directions (id -> symbol and symbol -> primary id), so it
    gets the whole table rather than load_gene_table's one-id-per-symbol view. A table that
    cannot be found gives None with a warning (uns/gene_name_source then says "saw").
    """
    import pandas as pd

    from ..reference import find

    name = design.get("references", {}).get("gene_ids")
    if not name:
        return None
    path = find(name)
    if path is None:   # spatial import worked without a table before; keep it working
        log.warning("gene table %r (design references.gene_ids) not found: importing without "
                    "it, so id-keyed GEMs keep SAW's names and symbol-keyed ones get no ids", name)
        return None
    t = pd.read_csv(path, dtype=str)
    if not {"geneID", "geneName"} <= set(t.columns):
        raise ValueError(f"{path}: gene table needs columns geneID, geneName")
    t["geneID"] = t["geneID"].str.split(".").str[0]
    return t


def run_cells(design_path, machine_path=None, samples=None, overwrite=False, dry_run=False):
    from .cells import import_cell_sample

    design = load_design(design_path)
    machine = load_machine(machine_path)
    rows = plan_cells(design, machine, samples, overwrite)
    for r in rows:
        log.info("%-28s %-7s %s", r["sample_id"], r["action"], r["reason"])
    if dry_run or not any(r["action"] == "import" for r in rows):
        return rows
    gt = _gene_table(design)
    by_id = {s["sample_id"]: s for s in design["cell_samples"]}
    for r in rows:
        if r["action"] != "import":
            continue
        summary = import_cell_sample(r["src"], r["out"], by_id[r["sample_id"]], gt)
        r.update(action="imported", summary=summary)
        entry = {"when": datetime.datetime.now().isoformat(timespec="seconds"),
                 "sample_id": r["sample_id"], "source": r["src"],
                 "design": os.path.abspath(design_path),
                 "gene_table": design.get("references", {}).get("gene_ids"), "summary": summary}
        with open(os.path.join(os.path.dirname(r["out"]), "import_log.jsonl"), "a") as f:
            f.write(json.dumps(entry) + "\n")
    return rows


def run(design_path, params_path=None, machine_path=None, samples=None,
        overwrite=False, dry_run=False) -> list:
    from .gem import gem_to_h5ad
    from .stereo_parquet import true_length  # noqa: F401  (fail early if pyarrow is missing)

    design = load_design(design_path)
    params = load_params(params_path)
    machine = load_machine(machine_path)
    rows = plan(design, machine, samples, overwrite)
    for r in rows:
        log.info("%-28s %-7s %s", r["sample_id"], r["action"], r["reason"])
    if dry_run:
        return rows
    p = params["import"]
    gt = _gene_table_rows(design)
    by_id = {s["sample_id"]: s for s in design["spatial_samples"]}
    for r in rows:
        if r["action"] != "import":
            continue
        s = by_id[r["sample_id"]]
        out_dir = os.path.dirname(r["out"])
        tmp = os.path.join(machine.get("scratch") or out_dir, f".tmp_{r['sample_id']}")
        summary = gem_to_h5ad(r["src"], out_dir, r["sample_id"], sample_species(design, s),
                              s.get("condition", "control"), p["bin_size"], p["chunk"], tmp,
                              gene_table=gt)
        if p.get("tissue_mask") and r["src"].endswith(".parquet"):
            from .tissue_mask import cell_mask_from_parquet, write_in_tissue

            summary["in_tissue_fraction"] = write_in_tissue(
                summary["path"], cell_mask_from_parquet(r["src"], bin_size=p["bin_size"]))
        r.update(action="imported", summary=summary)
        entry = {"when": datetime.datetime.now().isoformat(timespec="seconds"),
                 "sample_id": r["sample_id"], "source": r["src"],
                 "design": os.path.abspath(design_path), "params": params["import"],
                 "gene_table": design.get("references", {}).get("gene_ids") if gt is not None else None,
                 "summary": summary}
        with open(os.path.join(out_dir, "import_log.jsonl"), "a") as f:
            f.write(json.dumps(entry) + "\n")
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--design", required=True)
    ap.add_argument("--params")
    ap.add_argument("--machine")
    ap.add_argument("--samples", help="comma-separated sample ids (default: all included)")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--cells", action="store_true", help="import cell_samples instead")
    a = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    smp = a.samples.split(",") if a.samples else None
    if a.cells:
        rows = run_cells(a.design, a.machine, smp, a.overwrite, a.dry_run)
    else:
        rows = run(a.design, a.params, a.machine, smp, a.overwrite, a.dry_run)
    counts = {}
    for r in rows:
        counts[r["action"]] = counts.get(r["action"], 0) + 1
    print(json.dumps(counts))


if __name__ == "__main__":
    main()
