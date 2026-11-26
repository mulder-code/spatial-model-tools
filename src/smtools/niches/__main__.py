"""Command line for L1 niches, driven by design.json / params.json / machine.json.

  python -m smtools.niches segment --design D [--params P] [--machine M]
         [--run NAME] [--samples A,B] [--no-write]
      cluster the design's included sections; writes L1_region_cluster into their h5ads
      and <experiments>/<project>/niches/<NAME>/ (template.npz, labels, figures, qc).

  python -m smtools.niches project --template T --design D [--machine M] --samples A,B
         [--out NAME] [--holdout S] [--write] [--k 25] [--vote prior|majority]
         [--orthogroups CSV --species S --og-key gene_id] [--gene-key var_index|geneName]
      place sections into an existing template (label transfer, no re-clustering).

Run before any of this: the sections must be imported (python -m smtools.io.run_import).
"""
from __future__ import annotations

import argparse
import datetime
import json
import logging
import os
import sys

# Both libomp copies in the conda env (numba's, and torch's pulled in by scanpy) going live
# kills worker threads without a traceback. Must be set before numba/scanpy load.
os.environ.setdefault("NUMBA_THREADING_LAYER", "workqueue")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")

from ..config import load_design, load_machine, load_params  # noqa: E402

log = logging.getLogger("smtools.niches")


def _sections(design, machine, samples=None):
    h5 = os.path.join(machine["roots"]["experiments"], design["project"], "spatial_h5ad")
    out, cond, missing = {}, {}, []
    wanted = set(samples) if samples else None
    for s in design["spatial_samples"]:
        sid = s["sample_id"]
        if wanted is not None and sid not in wanted:
            continue
        if wanted is None and s["status"] != "include":
            continue
        p = os.path.join(h5, f"{sid}_gem.h5ad")
        if os.path.exists(p):
            out[sid], cond[sid] = p, s.get("condition", "")
        else:
            missing.append(sid)
    if wanted:
        missing += sorted(wanted - set(out) - set(missing))
    return out, cond, missing


def _check_bin_size(sections, expected):
    import h5py

    sizes = {}
    for s, p in sections.items():
        with h5py.File(p, "r") as f:
            sizes[s] = int(f["uns/bin_size"][()]) if "uns/bin_size" in f else None
    bad = {s: v for s, v in sizes.items() if v is not None and v != expected}
    if bad:
        raise SystemExit(f"sections were imported at a different bin_size than params "
                         f"import.bin_size={expected}: {bad}")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m smtools.niches", description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    a1 = sub.add_parser("segment")
    a2 = sub.add_parser("project")
    for a in (a1, a2):
        a.add_argument("--design", required=True)
        a.add_argument("--params")
        a.add_argument("--machine")
        a.add_argument("--samples")
    a1.add_argument("--run", help="run name (default l1_<mode>_<date>)")
    a1.add_argument("--no-write", action="store_true", help="leave the h5ad files untouched")
    a2.add_argument("--template", required=True)
    a2.add_argument("--out", help="output name under <project>/niches/ (default projected_<date>)")
    a2.add_argument("--holdout")
    a2.add_argument("--write", action="store_true")
    a2.add_argument("--k", type=int, default=25)
    a2.add_argument("--vote", default="prior", choices=["prior", "majority"])
    a2.add_argument("--min-coverage", type=float, default=0.5)
    a2.add_argument("--ref-subsample", type=int, default=0)
    a2.add_argument("--gene-key", default="var_index", choices=["var_index", "geneName"])
    a2.add_argument("--ortholog-map")
    a2.add_argument("--orthogroups")
    a2.add_argument("--species")
    a2.add_argument("--og-key", default="gene_id")
    a = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")

    design = load_design(a.design)
    params = load_params(a.params)
    machine = load_machine(a.machine)
    secs, cond, missing = _sections(design, machine, a.samples.split(",") if a.samples else None)
    if missing:
        log.warning("not imported (no h5ad), skipped: %s", ", ".join(missing))
    if not secs:
        raise SystemExit("no imported sections to work on")
    _check_bin_size(secs, params["import"]["bin_size"])
    root = os.path.join(machine["roots"]["experiments"], design["project"], "niches")
    today = datetime.date.today().strftime("%Y%m%d")

    if a.cmd == "segment":
        from .segment import resolve_params, segment_l1

        p = resolve_params(params.get("l1_niches"))
        out = os.path.join(root, a.run or f"l1_{p['mode']}_{today}")
        if os.path.exists(os.path.join(out, "template.npz")):
            raise SystemExit(f"{out} already holds a run; choose another --run name")
        qc = segment_l1(secs, out, p, cond, write=not a.no_write)
        print(json.dumps({"run": out, "niches": qc["niches"], "minutes": qc["minutes"]}))
    else:
        from .project import project_sections

        p = params.get("l1_niches", {})
        out = os.path.join(root, a.out or f"projected_{today}")
        mk = {"gene_key": a.gene_key}
        if a.ortholog_map:
            mk["ortholog_map"] = a.ortholog_map
        if a.orthogroups:
            mk.update(orthogroups=a.orthogroups, species=a.species, og_key=a.og_key)
        qc = project_sections(a.template, secs, os.path.join(out, "projected"), k=a.k,
                              vote=a.vote, min_coverage=a.min_coverage,
                              ref_subsample=a.ref_subsample, holdout=a.holdout,
                              obs_filter=p.get("obs_filter"), write=a.write,
                              column=p.get("column", "L1_region_cluster"), matcher_kwargs=mk)
        print(json.dumps({"out": out, "fidelity": qc["fidelity"]["agreement"],
                          "holdout": qc.get("holdout_score", {}).get("accuracy")}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
