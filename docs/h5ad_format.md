# Project spatial h5ad

The input format that every downstream tool reads, written by `smtools.io.gem`.
It's a standard AnnData file. `smtools.io.h5ad_format.check_project_h5ad(path)` checks it.

## Rows are detections, not spots

There's one row per unique **(bin, gene)**, so a bin holding three genes takes three
rows, each with a single nonzero in `X`. Raw lines of the same gene in the same bin are
summed. The row keeps the coordinate of the first raw line of its group.

| Field | Type | Required | Meaning |
|---|---|---|---|
| `X` | CSR int32 | yes | counts (MIDCount / UMI) |
| `var/geneName` | str | yes | gene symbol; also the var index in files from `smtools.io.gem` |
| `obsm/spatial` | float32 (n, 2) | yes | raw DNB coordinates, shifted so the section's minimum is 0 |
| `obs/bin_x`, `obs/bin_y` | int32 | recommended | raster bin: `x // bin_size`, origin at the section's own minimum |
| `layers/intron` | CSR int32 | optional | MIDCount − ExonCount, when the source has ExonCount |
| `obs/in_tissue` | int8 | optional | 1 inside the cell-segmentation tissue mask (`smtools.io.tissue_mask`) |
| `uns/species`, `uns/condition` | str | recommended | |
| `uns/bin_size` | int | recommended | raster bin size in raw units (default 10 = 5 µm) |
| `uns/coord_shift_x`, `_y` | float | recommended | the shift applied, so other modalities can join the same frame |
| `uns/source_gem`, `uns/raw_gem_lines`, `uns/gem_*` | | | provenance and source-file header metadata |

## Units

**1 coordinate unit = 0.5 µm** (the unbinned Stereo-seq DNB grid). `bin_size` is a raster
cell size used for maps and masks, **not** the coordinate unit.

Mind the factor of two: a radius of *r* units is *r*/2 µm, and the neighbourhood it
spans is *r* µm across. Always say whether a number is a radius or a diameter.

## Older files

Files converted before smtools may differ:
- the var index can be an Ensembl ID, with symbols in `var/geneName`;
- coordinates can sit in `obs/x`, `obs/y` instead of `obsm/spatial`;
- sections imported with a rotation carry `uns/angle_degrees` ≠ 0 and `obs/x_original`, `obs/y_original`.

Readers should use `var/geneName` and `obsm/spatial` when they're present.

# Project cell h5ad (single-nucleus)

Written by `smtools.io.cells` (`python -m smtools.io.run_import --cells`) to
`<experiments>/<project>/cell_h5ad/<sample_id>.h5ad`.

| Field | |
|---|---|
| `X` | **raw counts**, cells × genes, CSR, never normalised |
| `var` | index = Ensembl id (`geneID`), column `geneName` |
| `obs` | index = cell id; `dataset`, `condition`, `sample_origin` |
| `uns` | `sample_id`, `condition`, `sex`, `sample_origin`, `bias`, `free_text` |

Symbols are mapped to Ensembl ids with the table named in design `references.gene_ids`.
**Different tables give different gene sets**, so record which one each project used.
Genes without an Ensembl id, and symbols starting with `mt-` (any case), are dropped.
