"""Minimal xopen test double for scripts/extract_map_reads.py."""
import gzip


def xopen(filename, mode="rb", threads=0, **kwargs):
    if "b" in mode and filename.endswith(".gz"):
        return gzip.open(filename, mode)
    norm = mode.replace("b", "") if filename.endswith(".gz") else mode
    if filename.endswith(".gz"):
        return gzip.open(filename, mode)
    return open(filename, norm)
