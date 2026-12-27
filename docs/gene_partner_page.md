# Gene partner page

`smtools.partners` turns finished gene × gene tables into an interactive HTML page: one gene
fixed, every partner a dot, against the random band of that gene. The page shows one dataset,
or two, with the same partner marked in both and a plot with one dataset on each axis.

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
| `datasets[].z_from` | 4 | starting value of the z from which a partner counts as enriched; the reader can change it |
| `datasets[].z_avoided_from` | `z_from` | the same for avoided partners, as a positive number: 4 means z at most −4 |

`min_expected` and the z cutoffs only decide what is drawn and coloured. The files hold every partner.

## On the page

- **Enrichment over random** plots O / E against the partner's count; **Association vs partner
  count** plots O itself.
- The line and band are read back from the tables: SD = (O − E) / Z, as the median over partners
  of similar count. They are a guide for the eye. Colours and the table use each pair's own z.
- The histogram shows z of all partners drawn, with a standard normal curve.
- Click a dot or type a partner to mark it in every dataset; "Make partner gene 1" swaps the two.
- With two datasets, a further plot has the first dataset on the horizontal axis and the second on
  the vertical axis, as z or as O / E. Dashed lines are the cutoffs. Partners that reach the
  minimum expected in both fall into groups: enriched in both or in only one, avoided in both or in
  only one, opposite, and no signal. Clicking a group lists only its partners in the table.
- The table lists up to 100 enriched or avoided partners, sortable by any column.

## Updating a page made earlier

The data files have not changed since the first version, so a page can be updated without
building it again. After getting the new version of this repository, copy the page over the old
one and reload it in the browser:

```bash
cp src/smtools/partners/page.html PAGE_FOLDER/index.html
```

**Do not do this with a page whose `index.html` was changed by hand**, because the copy replaces
those changes. Add the new parts to that page instead: `git log -p src/smtools/partners/page.html`
shows them. The plot of one dataset against the other is the block `id="both"`, the functions
`cut`, `cls`, `groups`, `joint` and `both`, and the lines that call them in `table`, `draw`, `show`,
`section` and the start of the page.

Running `build` with the same settings gives the same result, and is needed when the tables or
the settings changed.

## Size

Every gene that can be gene 1 gets its own file, loaded when it is chosen. Expect roughly
130 kB per gene and dataset at 16,000 partners, so about 2 GB per dataset for all genes;
use `gene1` for a smaller page. Values are rounded for storage: O and E to 0.04%, z to about 1% or 0.03.

The page asks Google Fonts for its typeface and falls back to Georgia without a connection.
