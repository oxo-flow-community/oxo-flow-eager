"""Minimal deterministic pysam test double for scripts/extract_map_reads.py.

The workflow test harness puts this directory first on PYTHONPATH so the real
upstream helper executes without a compiled pysam install. Mapped alignments
are driven by the EAGER_FAKE_MAPPED_READS environment variable: a comma
separated list of query names, each optionally suffixed with ``=FLAG``
(default flag 0 = mapped). FASTQ input is parsed for real from the fixture.
"""
import gzip
import json
import os
from pathlib import Path


def _fake_env(key):
    val = os.environ.get(key)
    if val is not None:
        return val
    here = Path.cwd()
    candidates = [here] + list(here.parents) + [Path(__file__).resolve().parent,
                                                Path(__file__).resolve().parent.parent]
    for p in candidates:
        marker = p / ".eager_stub_env.json"
        try:
            if marker.exists():
                data = json.loads(marker.read_text(encoding="utf-8"))
                if key in data:
                    return data[key]
        except (OSError, ValueError):
            pass
    return None


class _Read(object):
    def __init__(self, query_name, flag=0, query_length=100):
        self.query_name = query_name
        self.flag = flag
        self.query_length = query_length

    @property
    def is_unmapped(self):
        return bool(self.flag & 4)


def _parse_read_spec(spec):
    reads = []
    for item in (spec or "").split(","):
        item = item.strip()
        if not item:
            continue
        length = 100
        if "=" in item:
            name, rest = item.rsplit("=", 1)
            if ":" in rest:
                flag_s, length_s = rest.split(":", 1)
                try:
                    flag = int(flag_s)
                except ValueError:
                    flag = 0
                try:
                    length = int(length_s)
                except ValueError:
                    length = 100
            else:
                name = name
                try:
                    flag = int(rest)
                except ValueError:
                    flag = 0
        else:
            name, flag = item, 0
        reads.append(_Read(name, flag, length))
    return reads


class AlignmentFile(object):
    def __init__(self, filename, mode="r", *args, **kwargs):
        if _fake_env("EAGER_FAKE_PYSAM_FAIL") == "1":
            raise RuntimeError("injected fake pysam failure")
        self.filename = filename
        self.mode = mode
        self._reads = []
        self._fh = None
        if mode.startswith("w"):
            # Minimal deterministic writer double for filter_bam_fragment_length.py.
            self._fh = open(filename, "wb")
            self._fh.write(b"BAMWRITE\n")
            self._fh.flush()
            return
        if not os.path.exists(filename):
            raise FileNotFoundError(filename)
        spec = _fake_env("EAGER_FAKE_PYSAM_READS")
        if spec is None:
            spec = _fake_env("EAGER_FAKE_MAPPED_READS") or ""
        self._reads = _parse_read_spec(spec)

    def fetch(self, *args, **kwargs):
        # Region queries are not needed by the bundled helpers; until_eof is
        # accepted by filter_bam_fragment_length.py.
        if args or any(k not in ("until_eof",) for k in kwargs):
            raise NotImplementedError(
                "fake pysam fetch supports only fetch() / fetch(until_eof=True)")
        return iter(self._reads)

    def write(self, read):
        if self._fh is None:
            raise ValueError("AlignmentFile not open for writing")
        self._fh.write(("%s\t%d\t%d\n" % (
            read.query_name, read.flag, read.query_length)).encode("utf-8"))
        self._fh.flush()

    def close(self):
        if self._fh is not None:
            try:
                self._fh.close()
            except OSError:
                pass
            self._fh = None

    def __del__(self):
        self.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


class _FastxEntry(object):
    def __init__(self, header, sequence, quality):
        self._header = header
        self.name = header.split()[0] if header else ""
        self.sequence = sequence
        self.quality = quality

    def __str__(self):
        return "@%s\n%s\n+\n%s" % (self._header, self.sequence, self.quality)


class FastxFile(object):
    _instances = 0

    def __init__(self, filename):
        FastxFile._instances += 1
        if (_fake_env("EAGER_FAKE_FASTX_FAIL_SECOND") == "1"
                and FastxFile._instances >= 2):
            raise RuntimeError("injected fake FastxFile failure on reverse input")
        if filename.endswith(".gz"):
            self._fh = gzip.open(filename, "rt")
        else:
            self._fh = open(filename, "r")
        self._iter = self._records()

    def _records(self):
        while True:
            header = self._fh.readline()
            if not header:
                break
            if not header.strip():
                continue
            seq = self._fh.readline().rstrip("\r\n")
            plus = self._fh.readline()
            qual = self._fh.readline().rstrip("\r\n")
            if not header.startswith("@") or not plus.startswith("+"):
                raise ValueError("malformed FASTQ record in FastxFile: %r" % header)
            yield _FastxEntry(header[1:].rstrip("\r\n"), seq, qual)

    def __iter__(self):
        return self._iter

    def __next__(self):
        return next(self._iter)

    def close(self):
        self._fh.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
        return False
