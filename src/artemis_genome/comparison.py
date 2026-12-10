"""Comparison files for ACT (the Artemis Comparison Tool).

ACT reads pairwise matches between two sequences from MSPcrunch "crunch"
files (``score %id start1 end1 name1 start2 end2 name2 [description]``) or
BLAST tabular output (``-outfmt 6`` / ``-m 8``). Each match links bases on
the first (top, "subject" in ACT's code) sequence with bases on the second;
a match whose ranges run in opposite directions is a reverse (inverted)
match.
"""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path


class ComparisonError(ValueError):
    pass


@dataclass(slots=True)
class Match:
    start1: int
    end1: int
    start2: int
    end2: int
    score: int
    pid: float  # percent identity, -1 if unknown
    name1: str = ""
    name2: str = ""

    @property
    def is_reverse(self) -> bool:
        return (self.end1 >= self.start1) != (self.end2 >= self.start2)

    @property
    def lo1(self) -> int:
        return min(self.start1, self.end1)

    @property
    def hi1(self) -> int:
        return max(self.start1, self.end1)

    @property
    def lo2(self) -> int:
        return min(self.start2, self.end2)

    @property
    def hi2(self) -> int:
        return max(self.start2, self.end2)

    @property
    def length(self) -> int:
        return max(self.hi1 - self.lo1, self.hi2 - self.lo2) + 1

    def swapped(self) -> "Match":
        return Match(self.start2, self.end2, self.start1, self.end1, self.score, self.pid, self.name2, self.name1)

    def to_crunch(self) -> str:
        pid = f"{self.pid:.2f}" if self.pid >= 0 else "0.00"
        return f"{self.score} {pid} {self.start1} {self.end1} {self.name1 or 'seq1'} {self.start2} {self.end2} {self.name2 or 'seq2'}"


def parse(text_or_path: str | os.PathLike) -> list[Match]:
    """Read a crunch or BLAST tabular comparison (format detected per line)."""
    text = str(text_or_path)
    if isinstance(text_or_path, os.PathLike) or ("\n" not in text and os.path.exists(text)):
        p = Path(text_or_path)
        if p.suffix == ".gz":
            import gzip

            text = gzip.open(p, "rt").read()
        else:
            text = p.read_text()
    out = []
    for n, line in enumerate(text.splitlines(), 1):
        if not line.strip() or line.startswith("#"):
            continue
        tab = line.split("\t")
        try:
            if len(tab) >= 12:  # BLAST -outfmt 6: query is the first sequence
                out.append(Match(int(tab[6]), int(tab[7]), int(tab[8]), int(tab[9]), int(float(tab[11])),
                                 float(tab[2]), tab[0], tab[1]))
                continue
            c = line.split()
            if len(c) < 8:
                raise ComparisonError(f"line {n}: expected a crunch or BLAST tabular line, got {line[:80]!r}")
            out.append(Match(int(c[2]), int(c[3]), int(c[5]), int(c[6]), int(float(c[0])), float(c[1]), c[4], c[7]))
        except ValueError as e:
            if isinstance(e, ComparisonError):
                raise
            raise ComparisonError(f"line {n}: could not read numbers in {line[:80]!r}") from e
    return out


def orient(matches: list[Match], len1: int, len2: int, name1: str = "", name2: str = "") -> tuple[list[Match], bool]:
    """Return the matches oriented so the first coordinates fit sequence 1
    (as ACT does when a comparison file was made the other way round), and
    whether they were swapped. Sequence names decide when both are named
    the other way round; otherwise the coordinates do."""
    if not matches:
        return matches, False
    n1, n2 = name1.lower(), name2.lower()
    if n1 and n2 and n1 != n2:
        a, b = matches[0].name1.lower(), matches[0].name2.lower()
        if a == n2 and b == n1:
            return [m.swapped() for m in matches], True
        if a == n1 and b == n2:
            return matches, False
    fits = sum(1 for m in matches if m.hi1 <= len1 and m.hi2 <= len2)
    fits_swapped = sum(1 for m in matches if m.hi2 <= len1 and m.hi1 <= len2)
    if fits_swapped > fits:
        return [m.swapped() for m in matches], True
    return matches, False


def write(matches: list[Match], path: str | os.PathLike) -> None:
    with open(path, "w") as fh:
        for m in matches:
            fh.write(m.to_crunch() + "\n")


def from_blast_hits(hits) -> list[Match]:
    """Matches from :class:`artemis_genome.blast.BlastHit` objects (query = sequence 1)."""
    return [Match(h.qstart, h.qend, h.sstart, h.send, int(h.bitscore), h.pident, h.query, h.subject)
            for h in hits]
