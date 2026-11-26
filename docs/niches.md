# L1 tissue niches

`smtools.niches` divides every section into tissue niches (`obs/L1_region_cluster`), and
places new sections into existing niches without re-clustering (label transfer).

## How a section is divided

1. **Adaptive lane bins.** Raster bins (`obs/bin_x`, `obs/bin_y`, `import.bin_size` raw
   units = 5 µm by default) are grouped into lanes `lane_width` bins wide, in four
   orientations (h1, h2, v1, v2). Along each lane, a new lane bin starts every
   `target_counts` transcripts. Lane bins hold about the same number of counts wherever
   they are, and every raster bin lies in four overlapping lane bins.
2. **Embedding.** Genes measured in every section → `normalize_total(target_counts)` →
   `log1p` → highly variable genes → `scale(max 10, no centring)` → PCA → harmony
   (batch = section).
3. **Clustering.** Leiden on the lane bins (`mode: basic`). With many sections
   (`mode: large`), HVGs are chosen per sub-batch (sections split round-robin by
   condition, × orientation) and intersected, and Leiden runs on a 1/`downsample`
   subsample, transferred to every lane bin by distance-weighted kNN.
4. **Consensus.** A raster bin takes the label at least `min_votes` of its four lane bins
   share. Otherwise it takes the most common label among its `fill_k` nearest labelled
   bins.

Both modes use the same embedding, so every run can be frozen into a **template**.

## Commands

```bash
python -m smtools.niches segment --design config/proj/design.json --params config/proj/params.json
python -m smtools.niches project --design ... --template proj/niches/<run>/template.npz --samples NEW1,NEW2
```

A segment run writes `<experiments>/<project>/niches/<run>/`:

| File | |
|---|---|
| `template.npz` | frozen transform + reference embedding + labels, for label transfer |
| `labels/<sample>_L1.csv` | bin_x, bin_y, L1_region_cluster |
| `lanes/<sample>_bins.csv` | the lane layout |
| `umap.png`, `L1_<sample>.png` | figures |
| `qc.json`, `run.json` | numbers, and the parameters used |

`L1_region_cluster` is written into each section's h5ad as one column. A previous
labelling is kept as `L1_region_cluster_prev`, and `uns/L1_run` records the run folder.
Use `--no-write` to leave the h5ads untouched.

## Label transfer (projection)

A new section is binned like the reference, pushed through the template's frozen
transform, harmonised together with the reference (harmony has no reusable model, so it
is refitted and the reference drift is reported), and labelled by kNN.

- The kNN vote is divided by each niche's frequency in the reference (`--vote prior`),
  so large niches don't absorb small ones.
- `qc.json` reports **fidelity**: reference lane bins relabelled by their own neighbours,
  leave-self-out. `--holdout S` projects a template section back and scores it against
  its recorded labels.
- Genes the section lacks contribute nothing. The covered loading mass per PC is
  reported, and the run stops below `--min-coverage`.
- **Other species:** `--gene-key geneName` (uppercase symbols), `--ortholog-map`
  (1:1 pairs), or `--orthogroups` for a template built on an orthogroup axis
  (`template_from_sections(..., orthogroups=...)`).

Sections labelled before smtools: build a template with `template_from_sections`
(from the labelled sections and their `_bins.csv`) or `template_from_reference` (from an
old clustered lane-bin matrix).

## Parameters (`params.json`, section `l1_niches`)

| Key | Default | |
|---|---|---|
| `mode` | basic | `large` for many sections |
| `lane_width` | 10 | lane width in raster bins |
| `target_counts` | 5000 | counts per lane bin; also the normalisation target |
| `resolution` | 0.8 | Leiden |
| `n_comps`, `n_neighbors` | 50, 15 | |
| `harmony_max_iter` | 50 | |
| `seed` | 0 | seeds PCA, harmony, UMAP, Leiden and the subsample |
| `min_votes`, `fill_k` | 3, 10 | consensus |
| `stability_seeds` | 5 | extra Leiden seeds on the same graph; `qc.json` → `stability` reports ARI between seeds and per-niche Jaccard (labels unchanged) |
| `obs_filter` | null | e.g. `in_tissue` |
| `large.n_batches`, `large.downsample`, `large.knn_k`, `large.harmony_max_iter` | 2, 10, 15, 20 | |
