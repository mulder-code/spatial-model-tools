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
