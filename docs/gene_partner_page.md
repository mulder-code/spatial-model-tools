# Gene partner page

`smtools.partners` turns finished gene × gene tables into an interactive HTML page: one gene
fixed, every partner a dot, against the random band of that gene. The page shows one dataset,
or two side by side with the same partner marked in both.

It only reads tables. Making them is not part of this package.

## Try it

```bash
python -m smtools.partners example --out try
python -m smtools.partners build --config try/page.json --out try/page
```

The example numbers are made up. Open `try/page/index.html` by double-clicking; no server or
Python is needed. To share the page, share the whole folder.

## Input, per dataset

| File | |
|---|---|
| `O.npy` | observed association |
| `E.npy` | expected association |
| `Z.npy` | distance of O from E, in SDs |
| `P.npy` | p-value (optional; adds a column) |
| `genes.csv` | one line per gene, in the order of the tables: gene name and total count |

- All tables are genes × genes, with the same gene order. **The row is the fixed gene (gene 1),
  the column its partner.**
- A pair with NaN in O, E or Z, or with E = 0, is shown as not testable. The diagonal is ignored.
- Gene names must be unique. Two datasets are matched by gene name, and a gene found in only one
  of them stays available.

## Settings (`page.json`)

```json
{
  "title": "Gene partner explorer",
  "text": "One line under the title.",
  "start_gene": "GeneA",
  "gene1": "all",
  "datasets": [
    {"name": "Dataset A", "genes": "a/genes.csv", "O": "a/O.npy", "E": "a/E.npy", "Z": "a/Z.npy", "P": "a/P.npy"},
    {"name": "Dataset B", "genes": "b/genes.csv", "O": "b/O.npy", "E": "b/E.npy", "Z": "b/Z.npy"}
  ]
}
```

Paths are relative to the settings file. Unknown settings are refused.

| Key | Default | |
|---|---|---|
| `title`, `text`, `footer` | | texts on the page |
| `start_gene` | first of `gene1` | the gene shown on opening |
| `gene1` | `"all"` | genes that can be chosen as gene 1: `"all"`, a list, or a text file of names. Every gene stays a partner |
| `min_expected` | 5 | starting value of "Minimum expected"; the reader can change it |
| `datasets[].name` | required | |
| `datasets[].text` | | a line under the name |
| `datasets[].genes`, `O`, `E`, `Z` | required | files |
| `datasets[].P` | | file |
| `datasets[].gene_column`, `count_column` | `gene`, `count` | columns of the gene csv |
| `datasets[].count_label` | Detections | what the counts are called on the page |
| `datasets[].z_from` | 4 | starting value of the z from which dots are coloured; the reader can change it |

`min_expected` and `z_from` only decide what is drawn and coloured. The files hold every partner.

## On the page

- **Enrichment over random** plots O / E against the partner's count; **Association vs partner
  count** plots O itself.
- The line and band are read back from the tables: SD = (O − E) / Z, as the median over partners
  of similar count. They are a guide for the eye. Colours and the table use each pair's own z.
- The histogram shows z of all partners drawn, with a standard normal curve.
- Click a dot or type a partner to mark it in every dataset; "Make partner gene 1" swaps the two.
- The table lists up to 100 enriched or avoided partners, sortable by any column.

## Size

Every gene that can be gene 1 gets its own file, loaded when it is chosen. Expect roughly
130 kB per gene and dataset at 16,000 partners, so about 2 GB per dataset for all genes;
use `gene1` for a smaller page. Values are rounded for storage: O and E to 0.04%, z to about 1% or 0.03.

The page asks Google Fonts for its typeface and falls back to Georgia without a connection.
