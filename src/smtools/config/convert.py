"""Convert a legacy experiment yaml into design.json + params.json, and write a machine.json.

Only the IMPORT part of the yaml is converted: project, species, references and the
spatial / single-nucleus sample lists. M1/M2/M3 settings stay in the yaml until those
stages read JSON. Nothing is dropped silently: every top-level yaml key that is not
converted is listed in the report, and every unknown per-sample field goes into that
sample's `metadata`.

    python -m smtools.config.convert yaml FILE.yaml --out-dir DIR
    python -m smtools.config.convert machine --out ~/.config/smtools/machine.json \
        --experiments ... --spatial-input ... [--cell-input ...]
"""
from __future__ import annotations

import argparse
import datetime
import json
import os

from . import DEFAULT_MACHINE, validate, write_json

# yaml keys this converter handles; everything else stays in the yaml
TOP_LEVEL = {"project", "experiment_id", "species", "tissue", "taxon",
             "ensembl_data_file", "server_dataset", "orthogroup_reference",
             "orthogroup_key", "reference_template",
             "spatial_data_files", "exclude", "done", "spatial_data_files_done",
             "spatial_not_include", "cell_data_files", "ignore_cell_data_files"}

SPATIAL_FIELDS = {"sample_id": "sample_id", "file_path": "file", "url": "url",
                  "file_type": "file_type", "datatype": "platform", "chip_id": "chip_id",
                  "species": "species", "sex": "sex", "condition": "condition",
                  "sample_origin": "sample_origin", "rotation": "rotation_degrees",
                  "free_text": "note", "rows_to_skip": "rows_to_skip"}
IMPORT_RECORD = {"bin_size", "n_rows", "n_genes", "total_counts", "raw_lines",
                 "bin_extent", "coord_shift"}
CELL_FIELDS = {"sample_id": "sample_id", "file_path": "file", "file_type": "file_type",
               "load_protocol": "load_protocol", "barcode_index": "barcode_index",
               "species": "species", "sex": "sex", "condition": "condition",
               "sample_origin": "sample_origin", "split": "split", "bias": "bias",
               "free_text": "note"}
EMPTY = {None, "", "_", "-"}

# side lists of samples moved out of the main list, with the reason they record
SIDE_LISTS = {"exclude": "listed under 'exclude' in the yaml",
              "spatial_not_include": "listed under 'spatial_not_include' in the yaml",
              "done": "listed under 'done' in the yaml (moved out of spatial_data_files)",
              "spatial_data_files_done": "listed under 'spatial_data_files_done' in the yaml "
                                         "(moved out of spatial_data_files)"}


def _sample(raw: dict, fields: dict, kind: str, status="include", reason=None, warn=None):
    s, meta, rec = {}, {}, {}
    for k, v in raw.items():
        if k in fields:
            if v in EMPTY:
                continue
            name = fields[k]
            if name == "rotation_degrees":
                v = float(v)
            elif name == "rows_to_skip":
                v = int(v)
            else:
                v = str(v)
            s[name] = v
        elif kind == "spatial" and k in IMPORT_RECORD:
            rec[k] = v
        elif v not in EMPTY:
            meta[k] = v
    s.setdefault("file", "")
    if "sample_id" not in s:
        raise ValueError(f"sample without sample_id: {raw}")
    if s.get("rotation_degrees") == 0.0:
        del s["rotation_degrees"]
    s["status"] = status
    if reason:
        s["exclude_reason"] = reason
    if meta:
        s["metadata"] = json.loads(json.dumps(meta, default=str))
    if rec:
        s["import_record"] = json.loads(json.dumps(rec, default=str))
    return s


def yaml_to_json(yaml_path: str):
    """Return (design, params, report) for one legacy yaml."""
    import yaml

    with open(yaml_path) as f:
        y = yaml.safe_load(f)
    report = {"source": os.path.abspath(yaml_path), "not_converted": [], "warnings": []}
    design = {"schema": "smtools.design/1",
              "project": str(y["project"]),
              "species": str(y.get("species", ""))}
    for k in ("experiment_id", "tissue", "taxon"):
        if y.get(k) not in EMPTY:
            design[k] = str(y[k])
    refs = {"gene_ids": y.get("ensembl_data_file"), "ensembl_dataset": y.get("server_dataset"),
            "orthogroups": y.get("orthogroup_reference"), "orthogroup_key": y.get("orthogroup_key"),
            "niche_template": y.get("reference_template")}
    refs = {k: str(v) for k, v in refs.items() if v not in EMPTY}
    if refs:
        design["references"] = refs

    seen = {}

    def add(lst, raw, fields, kind, src, status="include", reason=None):
        if not isinstance(raw, dict):
            if raw not in EMPTY:
                report["warnings"].append(f"{src} entry is not a mapping: {raw!r}")
            return
        if all(v in EMPTY for v in raw.values()) or raw.get("sample_id") in EMPTY:
            report["warnings"].append(f"skipped an empty placeholder entry under '{src}'")
            return
        s = _sample(raw, fields, kind, status, reason)
        sid = s["sample_id"]
        if sid in seen:
            first_src, first = seen[sid]
            if s["file"] == first["file"]:  # the same section listed twice
                report["warnings"].append(f"{sid}: listed under '{first_src}' and '{src}'; "
                                          f"kept the '{first_src}' entry ({first['status']})")
                return
            # a different section under the same id: keep it under a unique id
            base = f"{sid}_{s['chip_id']}" if s.get("chip_id") else f"{sid}_2"
            new, n = base, 2
            while new in seen:
                n += 1
                new = f"{base}_{n}"
            s.setdefault("metadata", {})["original_sample_id"] = sid
            s["sample_id"] = new
            report["warnings"].append(f"{sid}: a second section ({s['file']}) shares this id; "
                                      f"renamed to {new}")
            sid = new
        seen[sid] = (src, s)
        lst.append(s)

    spatial = []
    for raw in y.get("spatial_data_files") or []:
        add(spatial, raw, SPATIAL_FIELDS, "spatial", "spatial_data_files")
    for key, reason in SIDE_LISTS.items():
        for raw in y.get(key) or []:
            add(spatial, raw, SPATIAL_FIELDS, "spatial", key, "exclude", reason)
    design["spatial_samples"] = spatial

    seen.clear()
    cells = []
    for raw in y.get("cell_data_files") or []:
        add(cells, raw, CELL_FIELDS, "cell", "cell_data_files")
    for raw in y.get("ignore_cell_data_files") or []:
        add(cells, raw, CELL_FIELDS, "cell", "ignore_cell_data_files", "exclude",
            "listed under 'ignore_cell_data_files' in the yaml")
    if cells:
        design["cell_samples"] = cells

    design["provenance"] = {"converted_from": os.path.basename(yaml_path),
                            "converted_on": datetime.date.today().isoformat(),
                            "converter": "smtools.config.convert",
                            "scope": "import fields only; M1/M2/M3 settings remain in the yaml"}
    report["not_converted"] = sorted(k for k in y if k not in TOP_LEVEL)
    params = {"schema": "smtools.params/1", "import": {"bin_size": 10}}
    validate(design, "design", yaml_path)
    validate(params, "params", yaml_path)
    return design, params, report


def machine_template(experiments, spatial_input, cell_input=None, scratch=None, name=None):
    m = {"schema": "smtools.machine/1",
         "name": name or os.uname().nodename,
         "roots": {"experiments": experiments, "spatial_input": spatial_input}}
    if cell_input:
        m["roots"]["cell_input"] = cell_input
    if scratch:
        m["scratch"] = scratch
    return validate(m, "machine")


def main(argv=None):
    p = argparse.ArgumentParser(description="Convert legacy yaml to smtools JSON config")
    sub = p.add_subparsers(dest="cmd", required=True)
    py = sub.add_parser("yaml")
    py.add_argument("yaml", nargs="+")
    py.add_argument("--out-dir", required=True,
                    help="writes <out-dir>/<yaml stem>/design.json and params.json")
    py.add_argument("--force", action="store_true", help="overwrite existing JSON")
    pm = sub.add_parser("machine")
    pm.add_argument("--out", default=str(DEFAULT_MACHINE))
    pm.add_argument("--experiments", required=True)
    pm.add_argument("--spatial-input", required=True)
    pm.add_argument("--cell-input")
    pm.add_argument("--scratch")
    a = p.parse_args(argv)
    if a.cmd == "machine":
        write_json(machine_template(a.experiments, a.spatial_input, a.cell_input, a.scratch),
                   a.out, "machine")
        print(f"wrote {a.out}")
        return
    failed = []
    for yp in a.yaml:
        stem = os.path.splitext(os.path.basename(yp))[0]
        out = os.path.join(a.out_dir, stem)
        if os.path.exists(os.path.join(out, "design.json")) and not a.force:
            print(f"SKIP {stem}: {out}/design.json exists (use --force)")
            continue
        try:
            design, params, rep = yaml_to_json(yp)
        except Exception as e:  # report and carry on with the other files
            print(f"FAIL {stem}: {e}")
            failed.append(stem)
            continue
        write_json(design, os.path.join(out, "design.json"), "design")
        if not os.path.exists(os.path.join(out, "params.json")) or a.force:
            write_json(params, os.path.join(out, "params.json"), "params")
        n_s = len(design["spatial_samples"])
        n_c = len(design.get("cell_samples", []))
        print(f"{stem}: {n_s} spatial, {n_c} cell samples -> {out}")
        for w in rep["warnings"]:
            print(f"   warning: {w}")
        if rep["not_converted"]:
            print(f"   stays in yaml: {', '.join(rep['not_converted'])}")
    if failed:
        raise SystemExit(f"{len(failed)} file(s) failed: {', '.join(failed)}")


if __name__ == "__main__":
    main()
