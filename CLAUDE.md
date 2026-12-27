# smtools (PUBLIC repository)

Public tools for working with released spatial gene-association models. This
repository will be published on GitHub, so everything in it is public.

## Rules

- **Never add model-building methods here.** How the models are built (M1/M2
  gene modules, niche segmentation, the M3 association/clique pipeline) lives in a
  separate private repository. This repo only reads released models and prepares
  input data. Don't copy code, comments, notes or parameter reasoning from the
  private pipeline into this repo.
- **Dependency direction:** the private pipeline may import `smtools`; `smtools`
  must never import from it, and must install and run on its own.
- **Released data is never rewritten.** `smtools.formats` keeps a reader for every
  released format version. Add new versions beside the old ones.
- Python >= 3.9 (it must import in both the `spatial` (3.10) and `metal` (3.9) envs).
  Use `from __future__ import annotations` for modern type hints.
- **Physical scale:** 1 Stereo-seq pixel = 0.5 um. Store and report lengths in
  micrometres, and say whether a number is a radius or a diameter.
- No data files in git. Models and example data go to Zenodo / SciLifeLab Data
  Repository and are fetched by DOI.

## Layout

- `src/smtools/io`: raw data (Stereo-seq GEM/parquet, CITE protein, snRNA) -> project h5ad
- `src/smtools/reference`: gene pool (mito/ribosomal), gene loci, MGI biotypes, orthogroups (`docs/reference.md`)
- `src/smtools/niches`: L1 niche segmentation, niche templates, label transfer (`docs/niches.md`)
- `src/smtools/config`: design / params / machine JSON, schemas, legacy yaml converter
- `src/smtools/partners`: gene partner page from finished tables; reads them, never makes them (`docs/gene_partner_page.md`)
- `src/smtools/formats`: versioned readers for released model files
- `docs/model_format.md`: the model format spec
