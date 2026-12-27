# Changelog

## 0.0.1 (unreleased)
- Repository skeleton.
- `smtools.io.gem`: Stereo-seq GEM (5 header layouts, plain or .gz) and BGI parquet
  exports -> project h5ad. Ported from claude_spatial `S1_import_gem.py`, same output.
  Changes: the intron layer's indptr is int64 above 2^31 rows, like X; obs/var columns
  carry anndata encoding attributes.
- `smtools.io.stereo_parquet`: reads BGI parquet exports that have junk after the trailer.
- `smtools.io.tissue_mask`: tissue mask from the shipped cell segmentation, `obs/in_tissue`,
  and `drop_outside`, which now carries CSR layers and categorical obs columns.
- `smtools.io.protein`: Stereo-CITE protein GEM -> `<sample>_protein.h5ad` in the mRNA frame;
  the shift is read from the mRNA h5ad instead of being hard-coded.
- `smtools.io.h5ad_format.check_project_h5ad` and `docs/h5ad_format.md`.
- `smtools.config`: design / params / machine JSON with JSON Schemas, validating loaders,
  and a converter from the legacy yaml (import fields only). `docs/config.md`.
- `smtools.io.run_import`: imports every included spatial sample of a design.json; skips
  existing outputs, refuses what it can't import yet (rotation, comma csv, non-Stereo)
  with a reason, and appends provenance to `import_log.jsonl`.
- `smtools.niches`: L1 niche segmentation (basic and large modes), ported from claude_spatial
  `S2_adaptive.py`; label transfer into existing niches (`S2_project.py`); templates from
  labelled sections, on a gene or orthogroup axis (`S2_template_counts.py`) or from an old
  clustered matrix (`S2_template.py`). `python -m smtools.niches segment|project`,
  `params.json` section `l1_niches`, `docs/niches.md`.
  Lane layouts and lane counts are identical to production (human_cortex_cite_seq, 5M bins).
  Changes from the original: explicit normalisation target (= target_counts), every step
  seeded, labels written as one h5ad column with the previous labels kept as `_prev`, every
  run writes its own template, and large mode uses the same transform as basic (the original
  re-normalised already-scaled sub-batch data, which no template can reproduce).
- `smtools.reference`: gene-pool policy (mito/ribosomal), ported from claude_spatial
  `gene_pool.py` with identical decisions and reasons on 5 real panels; the HGNC-derived
  human table ships with the package; builders for HGNC (gene pool + gene loci), MGI
  biotypes and orthogroups; reference-folder lookup via `machine.json` `roots.reference`.
  `docs/reference.md`.
- `smtools.io.cells`: single-nucleus import (protocols default, default_scanpy, Linnarsson,
  BGI_ICH_C4), ported from claude_spatial `C1_import.py`; fully sparse; reproduces production
  cell_h5ad exactly on 4 samples (3 protocols, 2 projects) given the gene table that project
  used. `run_import --cells`.
- params.json may carry sections owned by other packages (validated by them).
- Default figure-label marker panels `markers_brain_human/mouse.txt` and
  `smtools.reference.marker_panel()`; derived from the markers used across Jan's projects.
  Labels only; projects (repo 3) pass their own.
- `smtools.reference.genes`: one human gene-id table, HPA-priority (protein-coding ids as the
  Human Protein Atlas uses them), then Ensembl incl. non-coding; every id maps to its symbol,
  exactly one primary id per symbol, with the rule recorded. `remap_h5ad` gives existing
  files those ids (old ids kept in var/geneID_original). Fixes 1,363 protein-coding genes
  (PCP4, ACTG1, ACTN4, ...) that failed to match HPA on Ensembl id.
- `smtools.partners`: interactive gene partner page (one gene fixed, all partners) from finished
  observed / expected / z tables of one or two datasets, with a plot of one dataset against
  the other and the partners in groups. `python -m smtools.partners
  build|example`, `docs/gene_partner_page.md`.
