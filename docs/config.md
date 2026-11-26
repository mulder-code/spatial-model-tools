# Configuration: design, params, machine

Three JSON files, split by what each one describes. Each has a JSON Schema in
`src/smtools/config/schemas/`, and every loader validates against it.

| File | Describes | Where it lives | Shared? |
|---|---|---|---|
| `design.json` | what the experiment **is**: samples, files, metadata, exclusions | with the data: `<experiments>/config/<experiment>/` | travels with the data |
| `params.json` | **how** the analysis is done; changing a value changes results | beside `design.json` | travels with the data; a copy is stamped beside every output |
| `machine.json` | **where** it runs: input roots, scratch, interpreters | `~/.config/smtools/machine.json` (or `$SMTOOLS_MACHINE`) | never: one per computer |

## Rules

- JSON has no comments. Every object takes a `note` field instead.
- `status` is `include` or `exclude`. An excluded sample **must** carry an `exclude_reason`.
- A sample `file` is relative to the machine root for its modality (`spatial_input` or
  `cell_input`), unless it is absolute.
- `sample_id` must be unique within a modality. Two sections from one donor need two
  IDs; the donor goes in `metadata`.
- Unknown per-sample fields go in `metadata`. Unknown top-level fields are rejected,
  which catches typos.

## Minimal example

```json
{
  "schema": "smtools.design/1",
  "project": "my_project",
  "species": "mouse",
  "spatial_samples": [
    {"sample_id": "S1", "file": "my_project/S1.gem.gz", "status": "include",
     "condition": "control", "metadata": {"donor": "M12", "age_weeks": 10}},
    {"sample_id": "S2", "file": "my_project/S2.gem.gz", "status": "exclude",
     "exclude_reason": "tissue folded over half the section"}
  ]
}
```

## Commands

```bash
# one-off: this computer's machine.json
python -m smtools.config.convert machine --experiments ~/data/experiments --spatial-input ~/data/raw

# import every included spatial sample (existing outputs are skipped)
python -m smtools.io.run_import --design config/my_project/design.json --dry-run
python -m smtools.io.run_import --design config/my_project/design.json

# convert a legacy yaml (import fields only)
python -m smtools.config.convert yaml old.yaml --out-dir config/
```

## Current scope

Only the import uses these files so far. `params.json` holds `import` settings only.
The single-nucleus samples are recorded in `design.json`, but their import isn't in
smtools yet.
