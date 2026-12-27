"""Gene partner page: one gene fixed, all its partners, against that gene's random band.

Turns finished gene x gene tables (observed, expected, z) into a folder with an interactive
HTML page that opens by double-clicking. See docs/gene_partner_page.md.
"""
from .build import build_page
from .example import write_example

__all__ = ["build_page", "write_example"]
