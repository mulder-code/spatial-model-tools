# smtools (working name)

Tools for working with released spatial transcriptomics gene-association models:
import raw data into the project h5ad format, read released models, and place new
sections into released niche templates.

Status: skeleton, under construction. Nothing is released yet.

```bash
pip install -e ".[dev]"
pytest
```

To look at gene associations in an interactive page made from your own tables, see
[docs/gene_partner_page.md](docs/gene_partner_page.md).

The released model format is described in [docs/model_format.md](docs/model_format.md).
Please cite the software and models as described in [CITATION.cff](CITATION.cff).
