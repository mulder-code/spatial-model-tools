"""Read BGI "total_gene 2D" Stereo-seq parquet exports, which standard readers refuse.

Some BGI exports carry a few KB of junk AFTER the real parquet trailer, so the last
8 bytes of the file are not the footer length + magic that every reader expects.
pyarrow then reports "Couldn't deserialize thrift", and fastparquet parses an empty
FileMetaData. Both look like corruption, but the files are intact: PAR1 at the head,
a real PAR1 trailer a few KB before the end, and data throughout.

`true_length` finds the real end by walking the PAR1 occurrences near the end of the
file, largest first, and returning the first one that parses. Nothing is copied or
rewritten: a view that stops at the true length is handed to pyarrow.

Columns of these exports:
    gene        gene symbol (NCBI/RefSeq symbols and LOC ids, not Ensembl)
    x, y        chip coordinates (DNB grid, 0.5 um per unit)
    rx, ry      the same points rotated/translated by the producer, no scaling
    umi_count   counts for that (gene, position)
    gene_area   region id
    cell_label  cell segmentation id, 0 where a point is in no cell
"""
from __future__ import annotations

import io
import os


class _Window(io.RawIOBase):
    """A read-only view of the first `n` bytes of a file."""

    def __init__(self, path, n):
        self._f = open(path, "rb")
        self._n = int(n)
        self._p = 0

    def readable(self):
        return True

    def seekable(self):
        return True

    def seek(self, off, whence=0):
        if whence == 2:
            off = self._n + off
        elif whence == 1:
            off = self._p + off
        self._p = max(0, min(int(off), self._n))
        self._f.seek(self._p)
        return self._p

    def tell(self):
        return self._p

    def read(self, size=-1):
        if size is None or size < 0:
            size = self._n - self._p
        b = self._f.read(min(size, self._n - self._p))
        self._p += len(b)
        return b

    def readinto(self, b):
        d = self.read(len(b))
        b[: len(d)] = d
        return len(d)

    def close(self):
        try:
            self._f.close()
        finally:
            super().close()


def true_length(path, tail: int = 4 << 20) -> int:
    """Byte length at which `path` is a valid parquet file. Raises OSError if none is."""
    import pyarrow.parquet as pq

    size = os.path.getsize(path)
    base = max(0, size - tail)
    with open(path, "rb") as f:
        f.seek(base)
        buf = f.read()
    ends, i = [], buf.rfind(b"PAR1")
    while i != -1:
        ends.append(base + i + 4)
        i = buf.rfind(b"PAR1", 0, i)
    for n in ends:  # largest first: prefer the real trailer
        if n < 12:
            continue
        try:
            pq.ParquetFile(_Window(path, n)).metadata.num_rows
            return n
        except Exception:
            continue
    raise OSError(f"{path}: no valid parquet trailer in the last {tail} bytes")


def open_parquet(path, length: int | None = None):
    """A pyarrow ParquetFile over the valid part of `path`."""
    import pyarrow.parquet as pq

    return pq.ParquetFile(_Window(path, length or true_length(path)))


def scan_parquet(path, columns=None, batch_size: int = 4_000_000, length: int | None = None):
    """Stream record batches. These files are 100M+ rows; never read them whole."""
    yield from open_parquet(path, length).iter_batches(batch_size=batch_size, columns=columns)
