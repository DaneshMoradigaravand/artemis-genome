"""Nucleotide sequence operations: complements, translation, six-frame views,
stop codon positions, ORFs and sliding-window base composition plots.

All public coordinates are 1-based and inclusive, like EMBL/GenBank and Artemis.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterator

from .codon import GeneticCode, get_code

_COMP = str.maketrans(
    "acgtumrwsykvhdbnACGTUMRWSYKVHDBN",
    "tgcaakywsrmbdhvnTGCAAKYWSRMBDHVN",
)


def complement(seq: str) -> str:
    return seq.translate(_COMP)


def reverse_complement(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def translate(seq: str, code: GeneticCode | int = 11, *, cds: bool = False) -> str:
    """Translate a nucleotide string.

    With ``cds=True`` the first codon is rendered as ``M`` when it is a valid
    start codon for ``code`` (as Artemis does for CDS features) and a single
    trailing stop is removed.
    """
    if isinstance(code, int):
        code = get_code(code)
    s = seq.lower()
    protein = [code.translate_codon(s[i : i + 3]) for i in range(0, len(s) - len(s) % 3, 3)]
    if cds and protein:
        if code.is_start(s[:3]):
            protein[0] = "M"
        if protein[-1] == "*":
            protein.pop()
    return "".join(protein)


@dataclass(frozen=True)
class Frame:
    """One of the six reading frames.

    ``strand`` is +1 or -1; ``offset`` is 0, 1 or 2. For the forward strand
    frame ``offset`` starts translating at base ``offset + 1``. For the reverse
    strand the offset is counted from the end of the sequence, so frame -1/0
    starts at the last base, matching Artemis's display.
    """

    strand: int
    offset: int

    @property
    def label(self) -> str:
        return f"{'+' if self.strand > 0 else '-'}{self.offset + 1}"


FRAMES: tuple[Frame, ...] = tuple(Frame(s, o) for s in (1, -1) for o in (0, 1, 2))


class Sequence:
    """A nucleotide sequence with genome-browser helpers.

    Stored lowercase, like Artemis. Indexing helpers take 1-based inclusive
    coordinates.
    """

    __slots__ = ("_seq", "name")

    def __init__(self, seq: str = "", name: str | None = None):
        self._seq = "".join(seq.split()).lower()
        self.name = name

    def __len__(self) -> int:
        return len(self._seq)

    def __str__(self) -> str:
        return self._seq

    def __repr__(self) -> str:
        preview = self._seq[:20] + ("..." if len(self._seq) > 20 else "")
        return f"Sequence({preview!r}, length={len(self)})"

    def __eq__(self, other: object) -> bool:
        if isinstance(other, Sequence):
            return self._seq == other._seq
        if isinstance(other, str):
            return self._seq == other.lower()
        return NotImplemented

    def __hash__(self) -> int:
        return hash(self._seq)

    # ---- access -----------------------------------------------------------
    def sub(self, start: int, end: int, strand: int = 1) -> str:
        """Bases ``start..end`` (1-based inclusive); reverse-complemented if strand < 0."""
        if start < 1 or end > len(self._seq) or start > end + 1:
            raise IndexError(f"range {start}..{end} outside sequence of length {len(self)}")
        s = self._seq[start - 1 : end]
        return reverse_complement(s) if strand < 0 else s

    def reverse_complement(self) -> "Sequence":
        return Sequence(reverse_complement(self._seq), self.name)

    # ---- editing (mirrors Artemis base editing) ----------------------------
    def insert(self, position: int, bases: str) -> None:
        """Insert ``bases`` before 1-based ``position`` (``len+1`` appends)."""
        if not 1 <= position <= len(self._seq) + 1:
            raise IndexError(position)
        self._seq = self._seq[: position - 1] + "".join(bases.split()).lower() + self._seq[position - 1 :]

    def delete(self, start: int, end: int) -> str:
        removed = self.sub(start, end)
        self._seq = self._seq[: start - 1] + self._seq[end:]
        return removed

    # ---- composition ------------------------------------------------------
    def gc_content(self, start: int = 1, end: int | None = None) -> float:
        end = len(self._seq) if end is None else end
        s = self._seq[start - 1 : end]
        acgt = sum(s.count(b) for b in "acgt")
        return (s.count("g") + s.count("c")) / acgt if acgt else 0.0

    def window_plot(self, kind: str = "gc", window: int = 120, step: int | None = None) -> list[tuple[int, float]]:
        """Sliding-window plot values as ``(window_centre, value)`` pairs.

        ``kind`` is one of ``gc`` (GC fraction), ``gc_skew`` ((G-C)/(G+C)),
        ``at_skew`` ((A-T)/(A+T)) or ``gc3`` (GC at codon position 3, frame +1).
        Artemis's default GC window is 120 bases.
        """
        step = step or max(1, window // 10)
        s = self._seq
        out: list[tuple[int, float]] = []
        if len(s) < window:
            window = len(s)
        for start in range(0, max(1, len(s) - window + 1), step):
            w = s[start : start + window]
            if kind == "gc3":
                first = (3 - start % 3) % 3  # align to frame +1
                w = w[first + 2 :: 3]
            g, c, a, t = w.count("g"), w.count("c"), w.count("a"), w.count("t")
            if kind in ("gc", "gc3"):
                v = (g + c) / (g + c + a + t) if (g + c + a + t) else 0.0
            elif kind == "gc_skew":
                v = (g - c) / (g + c) if (g + c) else 0.0
            elif kind == "at_skew":
                v = (a - t) / (a + t) if (a + t) else 0.0
            else:
                raise ValueError(f"unknown plot kind {kind!r}")
            out.append((start + window // 2 + 1, v))
        return out

    # ---- frames -----------------------------------------------------------
    def frame_translation(self, frame: Frame, code: GeneticCode | int = 11) -> str:
        """Translate a whole reading frame (forward-oriented for strand +1)."""
        if frame.strand > 0:
            return translate(self._seq[frame.offset :], code)
        return translate(reverse_complement(self._seq)[frame.offset :], code)

    def codon_positions(self, frame: Frame, codons: frozenset[str] | set[str]) -> list[int]:
        """1-based positions of the *first base* (in reading direction) of
        matching codons in ``frame``, sorted ascending. For reverse frames the
        first base is the highest coordinate of the codon."""
        n = len(self._seq)
        out = []
        if frame.strand > 0:
            s = self._seq
            for i in range(frame.offset, n - 2, 3):
                if s[i : i + 3] in codons:
                    out.append(i + 1)
        else:
            rc = reverse_complement(self._seq)
            for i in range(frame.offset, n - 2, 3):
                if rc[i : i + 3] in codons:
                    out.append(n - i)
            out.reverse()
        return out

    def stop_codons(self, code: GeneticCode | int = 11) -> dict[str, list[int]]:
        """Stop codon positions for each of the six frames, keyed by frame label."""
        if isinstance(code, int):
            code = get_code(code)
        return {f.label: self.codon_positions(f, code.stop_codons) for f in FRAMES}

    def start_codons(self, code: GeneticCode | int = 11) -> dict[str, list[int]]:
        if isinstance(code, int):
            code = get_code(code)
        return {f.label: self.codon_positions(f, code.start_codons) for f in FRAMES}

    def orfs(self, min_length: int = 300, code: GeneticCode | int = 11, *, require_start: bool = True) -> Iterator["ORF"]:
        """Find open reading frames of at least ``min_length`` bases (incl. stop).

        Like Artemis's "Mark open reading frames", an ORF runs from the first
        start codon after a stop (or after the frame begins) to the next stop.
        """
        if isinstance(code, int):
            code = get_code(code)
        n = len(self._seq)
        for frame in FRAMES:
            s = self._seq if frame.strand > 0 else reverse_complement(self._seq)
            begin: int | None = None if require_start else frame.offset
            for i in range(frame.offset, n - 2, 3):
                codon = s[i : i + 3]
                if begin is None and code.is_start(codon):
                    begin = i
                if code.is_stop(codon):
                    if begin is not None and i + 3 - begin >= min_length:
                        yield _make_orf(begin, i + 3, frame, n)
                    begin = None if require_start else i + 3


@dataclass(frozen=True)
class ORF:
    start: int  # 1-based, low coordinate
    end: int  # 1-based inclusive, high coordinate
    strand: int
    frame: str

    @property
    def length(self) -> int:
        return self.end - self.start + 1


def _make_orf(b: int, e: int, frame: Frame, n: int) -> ORF:
    if frame.strand > 0:
        return ORF(b + 1, e, 1, frame.label)
    return ORF(n - e + 1, n - b, -1, frame.label)
