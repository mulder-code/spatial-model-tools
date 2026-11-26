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

## Not yet covered

- `orthogroups_odb_euarchontoglires.csv` (OrthoDB, with `odb` and `ncbi_id` columns) was
  built outside this module. The OrthoFinder path above doesn't reproduce it.
- No curated mito/ribosomal table for mouse yet; mouse runs use the pattern, plus
  `gene_biotype_mouse.csv` where biotypes matter.
