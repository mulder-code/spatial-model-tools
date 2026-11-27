# Reference tables

`smtools.reference` holds the gene annotation the pipeline and the tools depend on.

| Table | What | Built by | Where |
|---|---|---|---|
| `gene_pool_human.csv` | mitochondrially encoded + ribosomal gene products, with category and reason | `python -m smtools.reference.hgnc` (HGNC, CC0) | **shipped** with smtools |
| `gene_locus_human.csv` | symbol → locus group / type / HGNC gene group | `python -m smtools.reference.hgnc` | reference folder |
| `gene_biotype_mouse.csv` | symbol → MGI feature type (protein coding, lncRNA, pseudogene, ...) | `python -m smtools.reference.mgi` | reference folder |
| `orthogroups_<name>.csv` | gene → orthogroup per species, with purity | `python -m smtools.reference.orthogroups` | reference folder |

Lookup order: the tables shipped with smtools, then `machine.json` `roots.reference` (or
`$SMTOOLS_REFERENCE`), then `~/.cache/smtools/reference`.

## Gene pool

```python
from smtools.reference.gene_pool import GenePoolPolicy
pol = GenePoolPolicy(species="human", mito=True, ribosomal=True)
table = pol.evaluate(adata.var["geneName"])     # gene, excluded, reason, source
adata = adata[:, ~pol.mask(adata.var["geneName"])]
```

The curated table is the authority where it has an entry. A cross-species symbol pattern
covers what it doesn't name (pseudogenes, symbols HGNC lacks, mouse/zebrafish/fly/worm
nomenclature). A keep-list is applied last, so neither source can reintroduce known false
positives (S6 kinases RPS6KA*/RPS6KB*, MTTP, MTOR, RPTOR, CHCHD10, RPS19BP1, and the
metallothioneins MT1A/MT2A). Mitochondrial and ribosomal switch independently. Write the
decision table beside your results, so each run records what it dropped and why.

## Human gene ids (HPA-compatible)

`human_gene_ids.csv` (`python -m smtools.reference.genes`) maps Ensembl id ↔ symbol, with
one **primary** id per symbol: the Human Protein Atlas id where HPA lists the symbol, else
Ensembl's id, else the id shared with the older table, else the first listed (flagged).
Data joined to HPA on `geneID` then finds every protein-coding gene. Before this table,
for example, PCP4 carried ENSG00000291560 while HPA uses ENSG00000183036, so an inner
merge dropped it.

Updating existing files keeps the old ids, so the change can be reversed, and never
creates a duplicate id:

| function | for |
|---|---|
| `remap_h5ad(path, table, dry_run)` | Ensembl ids in the var index or a plain `geneID` column |
| `add_ids_h5ad(path, table, dry_run, ids=None)` | a categorical `geneID` with gaps; a symbol-only var (adds `geneID`); an id index holding symbols where no id was found. Gaps are filled by symbol, or from `ids` aligned with var (e.g. a sibling file with the same genes) |
| `remap_hexbin_csv(path, table, dry_run, id_map)` | hexbin csv files, using the exact map of their source h5ad (`h5ad_id_map`) |

Previous ids go to `geneID_original`. An id is not changed into one the file already
holds; those genes are reported as `kept_to_avoid_duplicate` / `fill_blocked`.

Where a file holds both a gene's primary id and an alternate id of it, the counts can be
summed into the primary id:

| function | for |
|---|---|
| `merge_alternates_h5ad(path, table, dry_run, only=None)` | sums each alternate column into its primary id in X and every CSR layer, drops the alternate column, records it in `var/merged_from`; obs, obsm, uns and rows are unchanged; swapped in only after the totals match |
| `merge_alternates_hexbin_csv(path, merge_map, dry_run)` | the same merge in a hexbin csv, using the map the h5ad got: rows sharing (geneID, hexbin, L1 region) are summed, both `MIDCount` and `median_normalized` being additive over genes within a hexbin |

**A shared symbol does not make two ids one gene.** Ensembl gives hundreds of separate
loci the same family label (Y_RNA, Metazoa_SRP, U6, SNORA70), and the table maps them all
to one symbol. In the ~50k-gene human sections only 168 of 1,197 such ids overlap their
primary id's locus. Pass the confirmed ids as `only` (same name AND overlapping coordinates
per Ensembl); never merge by `var/geneName`, which in those sections names ~8k genes after
another gene.

## Not yet covered

- `orthogroups_odb_euarchontoglires.csv` (OrthoDB, with `odb` and `ncbi_id` columns) was
  built outside this module. The OrthoFinder path above doesn't reproduce it.
- No curated mito/ribosomal table for mouse yet; mouse runs use the pattern, plus
  `gene_biotype_mouse.csv` where biotypes matter.
