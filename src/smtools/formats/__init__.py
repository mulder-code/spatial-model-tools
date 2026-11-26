"""Readers for released model files.

Rule: released model files are never rewritten. Every format version that has
been released keeps a reader here, and new versions are added beside the old
ones, so data from every earlier publication stays readable.
"""
SUPPORTED_FORMAT_VERSIONS: tuple = ()
