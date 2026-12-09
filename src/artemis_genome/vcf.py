"""A light VCF reader (plain text or bgzip/gzip compressed). BCF is not supported."""

from __future__ import annotations

import bisect
import gzip
import os
from dataclasses import dataclass, field
from typing import Iterator


@dataclass(slots=True)
class Variant:
    chrom: str
    pos: int  # 1-based
    id: str
    ref: str
    alts: tuple[str, ...]
    qual: float | None
    filter: str
    info_text: str
    format: str = ""
    sample_fields: list[str] = field(default_factory=list)

    @property
    def end(self) -> int:
        return self.pos + len(self.ref) - 1

    @property
    def is_pass(self) -> bool:
        return self.filter in ("PASS", ".")

    @property
    def kind(self) -> str:
        """snp, mnp, insertion, deletion, complex or other (symbolic/ref-only)."""
        kinds = set()
        for alt in self.alts:
            if alt in (".", "*") or alt.startswith("<") or "[" in alt or "]" in alt:
                kinds.add("other")
            elif len(alt) == len(self.ref) == 1:
                kinds.add("snp")
            elif len(alt) == len(self.ref):
                kinds.add("mnp")
            elif len(alt) > len(self.ref) and alt.startswith(self.ref[0]):
                kinds.add("insertion")
            elif len(alt) < len(self.ref) and self.ref.startswith(alt[0]):
                kinds.add("deletion")
            else:
                kinds.add("complex")
        if not kinds:
            return "other"
        return kinds.pop() if len(kinds) == 1 else "complex"

    @property
    def info(self) -> dict[str, str | bool]:
        out: dict[str, str | bool] = {}
        if self.info_text in ("", "."):
            return out
        for item in self.info_text.split(";"):
            k, sep, v = item.partition("=")
            out[k] = v if sep else True
        return out

    def sample(self, index: int) -> dict[str, str]:
        if index >= len(self.sample_fields):
            return {}
        return dict(zip(self.format.split(":"), self.sample_fields[index].split(":")))

    def genotype(self, index: int) -> str | None:
        return self.sample(index).get("GT")

    def genotype_class(self, index: int) -> str:
        """hom_ref, het, hom_alt or missing."""
        gt = self.genotype(index)
        if not gt:
            return "missing"
        alleles = gt.replace("|", "/").split("/")
        if any(a == "." for a in alleles):
            return "missing"
        if all(a == "0" for a in alleles):
            return "hom_ref"
        return "hom_alt" if len(set(alleles)) == 1 else "het"


class VcfFile:
    """All records of a VCF, grouped per chromosome and sorted by position."""

    def __init__(self, path: str | os.PathLike):
        self.path = str(path)
        self.meta: list[str] = []
        self.samples: list[str] = []
        self._by_chrom: dict[str, list[Variant]] = {}
        with open(path, "rb") as fh:
            gz = fh.read(2) == b"\x1f\x8b"
        opener = gzip.open if gz else open
        with opener(path, "rt", encoding="utf-8", errors="replace") as fh:  # type: ignore[operator]
            for line in fh:
                if line.startswith("##"):
                    self.meta.append(line.rstrip("\n"))
                    continue
                if line.startswith("#CHROM"):
                    cols = line.rstrip("\n").split("\t")
                    self.samples = [s.strip() or f"sample{i + 1}" for i, s in enumerate(cols[9:])]
                    continue
                if not line.strip():
                    continue
                c = line.rstrip("\n").split("\t")
                if len(c) < 8:
                    raise ValueError(f"{path}: malformed VCF line: {line[:80]!r}")
                qual = None if c[5] == "." else float(c[5])
                v = Variant(c[0], int(c[1]), c[2], c[3], tuple(c[4].split(",")), qual, c[6], c[7], c[8] if len(c) > 8 else "", c[9:])
                self._by_chrom.setdefault(c[0], []).append(v)
        for vs in self._by_chrom.values():
            vs.sort(key=lambda v: v.pos)
        self._starts = {k: [v.pos for v in vs] for k, vs in self._by_chrom.items()}

    @property
    def chromosomes(self) -> list[str]:
        return list(self._by_chrom)

    def __len__(self) -> int:
        return sum(len(v) for v in self._by_chrom.values())

    def __iter__(self) -> Iterator[Variant]:
        for vs in self._by_chrom.values():
            yield from vs

    def fetch(self, chrom: str, start: int = 1, end: int | None = None) -> list[Variant]:
        vs = self._by_chrom.get(chrom, [])
        starts = self._starts.get(chrom, [])
        lo = bisect.bisect_left(starts, start - 1000)  # allow long REF alleles starting just before
        hi = bisect.bisect_right(starts, end) if end is not None else len(vs)
        return [v for v in vs[lo:hi] if v.end >= start]
