"""Entries (one sequence + its features) and entry groups.

As in Artemis, an :class:`EntryGroup` holds one sequence and any number of
feature entries layered on top of it (e.g. the EMBL file plus a BLAST hit
table or a GFF of predictions).
"""

from __future__ import annotations

import bisect
from dataclasses import replace
from typing import Callable, Iterable, Iterator

from .feature import Feature
from .sequence import Sequence


class Entry:
    """A named collection of features, optionally with a sequence and header."""

    def __init__(self, name: str = "", features: Iterable[Feature] = (), sequence: Sequence | str | None = None, *, header: dict | None = None, format: str | None = None):
        self.name = name
        self.sequence: Sequence | None = Sequence(sequence, name) if isinstance(sequence, str) else sequence
        self.group: "EntryGroup | None" = None
        # header holds format-specific metadata: e.g. {'embl': raw_lines} or
        # {'genbank': raw_lines}, plus parsed 'description', 'accession',
        # 'topology', 'molecule', 'gff_directives', 'translation_table'.
        self.header: dict = header or {}
        self.format = format
        self.path: str | None = None
        self.features: list[Feature] = []
        for f in features:
            self.add(f)

    def __repr__(self) -> str:
        n = len(self.sequence) if self.sequence is not None else 0
        return f"Entry({self.name!r}, features={len(self.features)}, length={n})"

    def __iter__(self) -> Iterator[Feature]:
        return iter(self.features)

    def __len__(self) -> int:
        return len(self.features)

    @property
    def length(self) -> int:
        return len(self.sequence) if self.sequence is not None else 0

    @property
    def translation_table(self) -> int:
        return int(self.header.get("translation_table", 11))

    @translation_table.setter
    def translation_table(self, value: int) -> None:
        self.header["translation_table"] = int(value)

    # ---- feature management ----------------------------------------------
    def add(self, feature: Feature) -> Feature:
        """Add a feature, keeping features sorted by start (as Artemis does)."""
        feature.entry = self
        keys = [f.start for f in self.features]
        self.features.insert(bisect.bisect_right(keys, feature.start), feature)
        return feature

    def remove(self, feature: Feature) -> None:
        self.features.remove(feature)
        feature.entry = None

    def resort(self) -> None:
        """Re-sort after features were moved or resized in place."""
        self.features.sort(key=lambda f: (f.start, f.end))

    def keys(self) -> list[str]:
        return sorted({f.key for f in self.features})

    def find(self, predicate: Callable[[Feature], bool] | None = None, *, key: str | None = None, qualifier: str | None = None, value: str | None = None, start: int | None = None, end: int | None = None) -> list[Feature]:
        """Filter features by key, qualifier (and value substring) and/or range overlap."""
        out = []
        for f in self.features:
            if key is not None and f.key != key:
                continue
            if qualifier is not None:
                vals = f.qualifiers.get_all(qualifier)
                if not vals:
                    continue
                if value is not None and not any(v is not None and value.lower() in v.lower() for v in vals):
                    continue
            elif value is not None and not any(v is not None and value.lower() in v.lower() for _, v in f.qualifiers):
                continue
            if start is not None or end is not None:
                if not f.location.overlaps(start or 1, end if end is not None else 10**12):
                    continue
            if predicate is not None and not predicate(f):
                continue
            out.append(f)
        return out

    def get(self, identifier: str) -> Feature | None:
        """First feature whose ID/locus_tag/systematic_id/gene/label equals ``identifier``."""
        for f in self.features:
            if identifier in (f.id, f.label):
                return f
        return None

    # ---- sequence edits that keep features in step -------------------------
    def insert_bases(self, position: int, bases: str) -> None:
        """Insert bases and shift downstream features, like Artemis's base editor."""
        if self.sequence is None:
            raise ValueError("entry has no sequence")
        self.sequence.insert(position, bases)
        self.shift_for_insert(position, len("".join(bases.split())))

    def shift_for_insert(self, position: int, n: int) -> None:
        """Move features after ``n`` bases were inserted before ``position``
        (for feature-only entries that share another entry's sequence)."""
        for f in self.features:
            segs = []
            for s in f.location.segments:
                if s.start >= position:
                    s = s.shifted(n)
                elif s.end >= position:
                    s = replace(s, end=s.end + n)
                segs.append(s)
            f.location.segments = segs
        self.resort()

    def delete_bases(self, start: int, end: int) -> str:
        """Delete bases ``start..end``; refuses if a feature boundary falls inside."""
        if self.sequence is None:
            raise ValueError("entry has no sequence")
        for f in self.features:
            for s in f.location.segments:
                if start <= s.start <= end or start <= s.end <= end:
                    if not (s.start < start and s.end > end):
                        raise ValueError(f"deletion {start}..{end} would cut the boundary of {f!r}")
        removed = self.sequence.delete(start, end)
        n = end - start + 1
        for f in self.features:
            segs = []
            for s in f.location.segments:
                if s.start > end:
                    s = s.shifted(-n)
                elif s.end > end:
                    s = replace(s, end=s.end - n)
                segs.append(s)
            f.location.segments = segs
        self.resort()
        return removed


class EntryGroup:
    """One sequence shared by several feature entries (Artemis's EntryGroup)."""

    def __init__(self, entries: Iterable[Entry] = ()):
        self.entries: list[Entry] = []
        self._default: Entry | None = None
        for e in entries:
            self.add(e)

    def add(self, entry: Entry) -> None:
        if self.sequence is not None and entry.sequence is not None and len(entry.sequence) != len(self.sequence):
            raise ValueError(f"entry {entry.name!r} sequence length {len(entry.sequence)} differs from the group's {len(self.sequence)}")
        self.entries.append(entry)
        entry.group = self

    @property
    def sequence(self) -> Sequence | None:
        for e in self.entries:
            if e.sequence is not None:
                return e.sequence
        return None

    @property
    def default_entry(self) -> Entry | None:
        """The entry new features go into (the first one unless changed)."""
        if self._default is not None and self._default in self.entries:
            return self._default
        return self.entries[0] if self.entries else None

    @default_entry.setter
    def default_entry(self, entry: Entry) -> None:
        if entry not in self.entries:
            raise ValueError("entry is not in this group")
        self._default = entry

    @property
    def features(self) -> list[Feature]:
        return sorted((f for e in self.entries for f in e.features), key=lambda f: (f.start, f.end))

    def features_in_range(self, start: int, end: int) -> list[Feature]:
        return [f for f in self.features if f.location.overlaps(start, end)]

    @property
    def length(self) -> int:
        return len(self.sequence) if self.sequence is not None else 0
