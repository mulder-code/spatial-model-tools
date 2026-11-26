# Model format

Status: **draft, nothing released yet.** The first release fixes this as format v1.

This file is the contract between the model-building pipeline and these tools.
It should list every file in a released model: its name, shape, dtype, units and
meaning. Coordinates are in micrometres (1 Stereo-seq pixel = 0.5 um).
Each release also carries `format_version` and its own DOI.

To be filled in as each pipeline stage is ported.
