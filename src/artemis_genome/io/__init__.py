"""Reading and writing sequence/feature files with format auto-detection."""

from __future__ import annotations

import gzip
import io
import os
from pathlib import Path
from typing import IO, Iterable

from ..entry import Entry, EntryGroup
from . import embl, fasta, genbank, gff3
from ._insdc import ParseError

FORMATS = ("embl", "genbank", "gff3", "fasta", "raw")
_EXT = {
    ".embl": "embl", ".emb": "embl", ".tab": "embl", ".art": "embl", ".dat": "embl",
    ".gb": "genbank", ".gbk": "genbank", ".genbank": "genbank", ".gbff": "genbank",
    ".gff": "gff3", ".gff3": "gff3",
    ".fa": "fasta", ".fasta": "fasta", ".fna": "fasta", ".fas": "fasta", ".ffn": "fasta", ".seq": "fasta",
}

__all__ = ["read", "load", "load_group", "write", "detect_format", "format_from_path", "ParseError", "FORMATS"]


def _open_text(path: str | os.PathLike) -> IO[str]:
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def detect_format(text: str) -> str:
    """Guess the format from the first meaningful line of a file."""
    for line in text.splitlines():
        if not line.strip():
            continue
        if line.startswith("ID   ") or line.startswith("FT   ") or line.startswith("ID "):
            return "embl"
        if line.startswith("LOCUS"):
            return "genbank"
        if line.startswith("##gff-version") or line.count("\t") == 8:
            return "gff3"
        if line.startswith(">"):
            return "fasta"
        if line.startswith("#"):
            continue
        return "raw"
    return "raw"


def format_from_path(path: str | os.PathLike) -> str | None:
    p = Path(path)
    suffixes = [s.lower() for s in p.suffixes]
    if suffixes and suffixes[-1] == ".gz":
        suffixes = suffixes[:-1]
    return _EXT.get(suffixes[-1]) if suffixes else None


def read(path: str | os.PathLike, format: str | None = None) -> list[Entry]:
    """Read every entry in a file (gzip is handled transparently)."""
    with _open_text(path) as fh:
        text = fh.read()
    fmt = format or detect_format(text[:5000])
    handle = io.StringIO(text)
    if fmt == "embl":
        entries = list(embl.parse(handle))
    elif fmt == "genbank":
        entries = list(genbank.parse(handle))
    elif fmt == "gff3":
        entries = list(gff3.parse(handle))
    elif fmt == "fasta":
        entries = list(fasta.parse(handle))
    elif fmt == "raw":
        entries = list(fasta.parse_raw(handle, Path(path).name.split(".")[0]))
    else:
        raise ValueError(f"unknown format {fmt!r}; choose from {FORMATS}")
    for e in entries:
        e.path = str(path)
        if not e.name:
            e.name = Path(path).name.split(".")[0]
    return entries


def load(path: str | os.PathLike, format: str | None = None) -> Entry:
    """Read the first entry of a file."""
    entries = read(path, format)
    if not entries:
        raise ParseError(f"no entries found in {path}")
    return entries[0]


def load_group(sequence_path: str | os.PathLike, *feature_paths: str | os.PathLike) -> EntryGroup:
    """Open a sequence file plus extra feature files, like ``art seq.embl extra.gff``."""
    group = EntryGroup([load(sequence_path)])
    for p in feature_paths:
        for e in read(p):
            if e.sequence is not None and group.sequence is not None and len(e.sequence) != len(group.sequence):
                e.sequence = None  # keep only features, like Artemis does for extra entries
            group.add(e)
    return group


def write(entries: Entry | Iterable[Entry], path: str | os.PathLike | IO[str], format: str | None = None) -> None:
    """Write one or more entries. ``format`` defaults to the file extension."""
    if isinstance(entries, Entry):
        entries = [entries]
    entries = list(entries)
    fmt = format or (format_from_path(path) if not hasattr(path, "write") else None)
    if fmt is None:
        raise ValueError("cannot infer output format; pass format=")
    if hasattr(path, "write"):
        _write(entries, path, fmt)  # type: ignore[arg-type]
        return
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt", encoding="utf-8") as fh:  # type: ignore[operator]
        _write(entries, fh, fmt)


def _write(entries: list[Entry], fh: IO[str], fmt: str) -> None:
    if fmt == "embl":
        for e in entries:
            embl.write(e, fh)
    elif fmt == "genbank":
        for e in entries:
            genbank.write(e, fh)
    elif fmt == "gff3":
        fh.write("##gff-version 3\n")
        for e in entries:
            if e.length:
                fh.write(f"##sequence-region {e.name} 1 {e.length}\n")
        for e in entries:
            gff3.write(e, fh, include_sequence=False, header=False)
        if any(e.sequence is not None for e in entries):
            fh.write("##FASTA\n")
            fasta.write(entries, fh)
    elif fmt == "fasta":
        fasta.write(entries, fh)
    else:
        raise ValueError(f"cannot write format {fmt!r}")
