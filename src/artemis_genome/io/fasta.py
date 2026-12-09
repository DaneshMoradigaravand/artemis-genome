"""FASTA and raw sequence files."""

from __future__ import annotations

from typing import IO, Iterable, Iterator

from ..entry import Entry
from ..sequence import Sequence


def parse_lines(lines: Iterable[str]) -> Iterator[Entry]:
    name, desc, chunks = None, "", []
    for raw in lines:
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                yield _entry(name, desc, chunks)
            head = line[1:].split(None, 1)
            name = head[0] if head else ""
            desc = head[1] if len(head) > 1 else ""
            chunks = []
        elif not line.startswith(";"):
            chunks.append(line)
    if name is not None:
        yield _entry(name, desc, chunks)


def parse(handle: IO[str]) -> Iterator[Entry]:
    return parse_lines(handle)


def parse_raw(handle: IO[str], name: str = "sequence") -> Iterator[Entry]:
    """A file of bare bases, Artemis's "raw" format."""
    yield _entry(name, "", [line for line in handle])


def _entry(name: str, desc: str, chunks: list[str]) -> Entry:
    seq = "".join("".join(chunks).split())
    e = Entry(name, [], Sequence(seq, name), header={"description": desc} if desc else {}, format="fasta")
    return e


def write(entries: Iterable[Entry], handle: IO[str], width: int = 60) -> None:
    for e in entries:
        if e.sequence is None:
            continue
        desc = e.header.get("description")
        handle.write(f">{e.name}{' ' + desc if desc else ''}\n")
        s = str(e.sequence)
        for i in range(0, len(s), width):
            handle.write(s[i : i + width] + "\n")
