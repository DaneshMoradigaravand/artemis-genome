"""EMBL/GenBank/INSDC feature locations.

A :class:`Location` is a list of :class:`Segment` objects in *biological*
(transcription) order. Each segment carries its own strand, so trans-spliced
locations such as ``join(complement(1..10),20..30)`` survive a round trip.

Supported syntax::

    467            340..565        <345..500       <1..>888
    102.110        123^124         complement(34..126)
    join(12..78,134..202)          order(1..5,8..10)
    complement(join(2691..4571,4918..5163))
    join(complement(4918..5163),complement(2691..4571))
    J00194.1:100..202              (remote entry references)
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field, replace


class LocationError(ValueError):
    pass


@dataclass(frozen=True)
class Segment:
    """A contiguous stretch of bases, 1-based inclusive ``start <= end``."""

    start: int
    end: int
    strand: int = 1
    partial_start: bool = False  # '<' on the low coordinate
    partial_end: bool = False  # '>' on the high coordinate
    kind: str = ".."  # '..' range, '^' between bases, '.' one-of-range, '' single base
    remote: str | None = None  # accession for remote references

    def __post_init__(self):
        if self.start > self.end:
            raise LocationError(f"segment start {self.start} > end {self.end}")

    @property
    def length(self) -> int:
        return 0 if self.kind == "^" else self.end - self.start + 1

    def shifted(self, delta: int) -> "Segment":
        return replace(self, start=self.start + delta, end=self.end + delta)

    def flipped(self) -> "Segment":
        return replace(self, strand=-self.strand)

    def to_string(self) -> str:
        lo = ("<" if self.partial_start else "") + str(self.start)
        hi = (">" if self.partial_end else "") + str(self.end)
        if self.kind == "" or (self.kind == ".." and self.start == self.end and not self.partial_end and not self.partial_start):
            s = lo
        else:
            s = f"{lo}{self.kind or '..'}{hi}"
        return f"{self.remote}:{s}" if self.remote else s


@dataclass
class Location:
    segments: list[Segment] = field(default_factory=list)
    operator: str = "join"  # 'join' or 'order'

    # ---- construction ------------------------------------------------------
    @classmethod
    def parse(cls, text: str) -> "Location":
        return _Parser(text).parse()

    @classmethod
    def simple(cls, start: int, end: int, strand: int = 1) -> "Location":
        return cls([Segment(start, end, strand)])

    @classmethod
    def from_ranges(cls, ranges: list[tuple[int, int]], strand: int = 1) -> "Location":
        """Build from genomic-order ranges, all on one strand."""
        segs = [Segment(a, b, strand) for a, b in sorted(ranges)]
        if strand < 0:
            segs.reverse()
        return cls(segs)

    # ---- properties --------------------------------------------------------
    @property
    def start(self) -> int:
        return min(s.start for s in self.segments)

    @property
    def end(self) -> int:
        return max(s.end for s in self.segments)

    @property
    def strand(self) -> int:
        """+1, -1, or 0 when segments are on mixed strands."""
        strands = {s.strand for s in self.segments}
        return strands.pop() if len(strands) == 1 else 0

    @property
    def is_complement(self) -> bool:
        return self.strand == -1

    @property
    def length(self) -> int:
        return sum(s.length for s in self.segments)

    @property
    def partial_5prime(self) -> bool:
        first = self.segments[0]
        return first.partial_start if first.strand > 0 else first.partial_end

    @property
    def partial_3prime(self) -> bool:
        last = self.segments[-1]
        return last.partial_end if last.strand > 0 else last.partial_start

    def genomic_segments(self) -> list[Segment]:
        return sorted(self.segments, key=lambda s: (s.start, s.end))

    def overlaps(self, start: int, end: int) -> bool:
        return self.start <= end and self.end >= start

    # ---- edits -------------------------------------------------------------
    def shifted(self, delta: int) -> "Location":
        return Location([s.shifted(delta) for s in self.segments], self.operator)

    def complemented(self) -> "Location":
        """Same bases on the opposite strand (Artemis "reverse and complement feature")."""
        return Location([s.flipped() for s in reversed(self.segments)], self.operator)

    # ---- output ------------------------------------------------------------
    def to_string(self) -> str:
        if not self.segments:
            raise LocationError("empty location")
        if self.strand == -1:
            inner = [s.flipped() for s in reversed(self.segments)]
            return f"complement({_wrap(inner, self.operator)})"
        parts = [f"complement({s.flipped().to_string()})" if s.strand < 0 else s.to_string() for s in self.segments]
        return parts[0] if len(parts) == 1 else f"{self.operator}({','.join(parts)})"

    def __str__(self) -> str:
        return self.to_string()


def _wrap(segs: list[Segment], op: str) -> str:
    parts = [s.to_string() for s in segs]
    return parts[0] if len(parts) == 1 else f"{op}({','.join(parts)})"


_TOKEN = re.compile(r"\s*(complement|join|order|\(|\)|,|[^\s(),]+)")
_RANGE = re.compile(
    r"^(?:(?P<remote>[A-Za-z][\w.]*):)?(?P<lo_p><)?(?P<lo>\d+)(?:(?P<sep>\.\.|\^|\.)(?P<hi_p>[<>])?(?P<hi>\d+)(?P<hi_p2>>)?)?(?P<lo_p2>>)?$"
)


class _Parser:
    def __init__(self, text: str):
        self.text = "".join(text.split())
        self.tokens = _TOKEN.findall(self.text)
        self.i = 0

    def parse(self) -> Location:
        if not self.tokens:
            raise LocationError("empty location")
        segs, op = self._expr()
        if self.i != len(self.tokens):
            raise LocationError(f"trailing text in location {self.text!r}")
        return Location(segs, op or "join")

    def _peek(self) -> str | None:
        return self.tokens[self.i] if self.i < len(self.tokens) else None

    def _take(self, expected: str | None = None) -> str:
        tok = self._peek()
        if tok is None or (expected is not None and tok != expected):
            raise LocationError(f"expected {expected or 'token'} in location {self.text!r}")
        self.i += 1
        return tok

    def _expr(self) -> tuple[list[Segment], str | None]:
        tok = self._peek()
        if tok == "complement":
            self._take()
            self._take("(")
            segs, op = self._expr()
            self._take(")")
            return [s.flipped() for s in reversed(segs)], op
        if tok in ("join", "order"):
            self._take()
            self._take("(")
            segs: list[Segment] = []
            inner_op = None
            while True:
                part, op = self._expr()
                inner_op = inner_op or op
                segs.extend(part)
                if self._peek() == ",":
                    self._take()
                    continue
                break
            self._take(")")
            return segs, tok
        return [self._range(self._take())], None

    def _range(self, tok: str) -> Segment:
        m = _RANGE.match(tok)
        if not m:
            raise LocationError(f"cannot parse location element {tok!r} in {self.text!r}")
        lo = int(m["lo"])
        hi = int(m["hi"]) if m["hi"] else lo
        sep = m["sep"] or ""
        partial_end = bool(m["hi_p"] == ">" or m["hi_p2"] or m["lo_p2"])
        if sep == "^" and hi == lo + 1:
            pass
        if lo > hi:  # e.g. circular wrap '^' between last and first base; keep as given order-safe
            lo, hi = hi, lo
        return Segment(lo, hi, 1, bool(m["lo_p"]), partial_end, sep, m["remote"])
