"""Command line of the gene partner page.

  python -m smtools.partners build --config page.json --out FOLDER [--threads 4]
      write FOLDER/index.html and FOLDER/data/ from the tables named in page.json.

  python -m smtools.partners example --out FOLDER [--genes 400]
      write made-up tables and a page.json for them, to try the page or copy the settings.
"""
from __future__ import annotations

import argparse

from .build import build_page
from .example import write_example


def main(argv=None):
    p = argparse.ArgumentParser(prog="python -m smtools.partners", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build", help="make the page")
    b.add_argument("--config", required=True)
    b.add_argument("--out", required=True)
    b.add_argument("--threads", type=int, default=4)
    e = sub.add_parser("example", help="write made-up tables and settings")
    e.add_argument("--out", required=True)
    e.add_argument("--genes", type=int, default=400)
    a = p.parse_args(argv)
    if a.cmd == "build":
        r = build_page(a.config, a.out, threads=a.threads)
        print(f"{r['index']}: {r['gene1']} genes to choose, {r['partners']} partners, {r['bytes'] / 1e6:.1f} MB")
    else:
        c = write_example(a.out, genes=a.genes)
        print(f"{c}\nnow: python -m smtools.partners build --config {c} --out {a.out}/page")


if __name__ == "__main__":
    main()
