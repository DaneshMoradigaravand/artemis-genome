"""Shared state for the GUI: the entry group, selection and cached tracks.

Every view listens to the :class:`Document` signals so that the overview,
the base-level view, the plots and the feature list stay in step, the way
Artemis's EntryGroup/Selection/GotoEventSource objects do.
"""

from __future__ import annotations

import bisect
import os

from PySide6.QtCore import QObject, Signal

from ..codon import get_code
from ..entry import Entry, EntryGroup
from ..feature import Feature
from ..io import format_from_path, write as write_entries
from ..location import Location
from ..sequence import FRAMES


class Document(QObject):
    featuresChanged = Signal()  # features added/removed/edited
    sequenceChanged = Signal()
    selectionChanged = Signal()
    gotoRequested = Signal(int, int)  # make start..end visible in the base view
    optionsChanged = Signal()

    def __init__(self, group: EntryGroup, parent=None):
        super().__init__(parent)
        self.group = group
        self.selected: list[Feature] = []
        self.selected_range: tuple[int, int] | None = None
        self.selected_strand = 1  # strand of a base-range selection (-1 when made on the reverse line)
        self.show_stop_codons = True
        self.show_start_codons = False
        self.show_labels = True
        self.translation_table = group.default_entry.translation_table if group.default_entry else 11
        self.modified = False
        self._stops: dict[str, list[int]] | None = None
        self._starts: dict[str, list[int]] | None = None
        self._plots: dict[tuple, list[tuple[int, float]]] = {}

    # ---- basic properties -------------------------------------------------
    @property
    def length(self) -> int:
        return self.group.length

    @property
    def sequence(self):
        return self.group.sequence

    @property
    def title(self) -> str:
        e = self.group.default_entry
        return e.name if e else "Artemis"

    # ---- cached tracks ----------------------------------------------------
    def stop_codons(self) -> dict[str, list[int]]:
        if self._stops is None:
            self._stops = self.sequence.stop_codons(self.translation_table) if self.sequence is not None else {f.label: [] for f in FRAMES}
        return self._stops

    def start_codons(self) -> dict[str, list[int]]:
        if self._starts is None:
            self._starts = self.sequence.start_codons(self.translation_table) if self.sequence is not None else {f.label: [] for f in FRAMES}
        return self._starts

    def plot(self, kind: str, window: int) -> list[tuple[int, float]]:
        key = (kind, window)
        if key not in self._plots:
            self._plots[key] = self.sequence.window_plot(kind, window) if self.sequence is not None else []
        return self._plots[key]

    def set_translation_table(self, table: int) -> None:
        get_code(table)
        self.translation_table = table
        for e in self.group.entries:
            e.translation_table = table
        self._stops = self._starts = None
        self.optionsChanged.emit()

    def _invalidate_sequence(self) -> None:
        self._stops = self._starts = None
        self._plots.clear()

    # ---- selection --------------------------------------------------------
    def select(self, features: list[Feature], *, goto: bool = False) -> None:
        self.selected = list(features)
        self.selected_range = None
        self.selectionChanged.emit()
        if goto and features:
            self.goto(min(f.start for f in features), max(f.end for f in features))

    def toggle(self, feature: Feature) -> None:
        if feature in self.selected:
            self.selected.remove(feature)
        else:
            self.selected.append(feature)
        self.selected_range = None
        self.selectionChanged.emit()

    def select_range(self, start: int, end: int, strand: int = 1) -> None:
        a, b = sorted((max(1, start), min(self.length, end)))
        self.selected = []
        self.selected_range = (a, b)
        self.selected_strand = -1 if strand < 0 else 1
        self.selectionChanged.emit()

    def clear_selection(self) -> None:
        self.selected = []
        self.selected_range = None
        self.selectionChanged.emit()

    def selection_bounds(self) -> tuple[int, int] | None:
        if self.selected_range:
            return self.selected_range
        if self.selected:
            return min(f.start for f in self.selected), max(f.end for f in self.selected)
        return None

    def selection_records(self, kind: str = "bases", strand: int | None = None, flank: tuple[int, int] = (0, 0)) -> list[tuple[str, str]]:
        """``(name, sequence)`` for the current selection, as Artemis's Write menu.

        ``kind`` is ``bases`` or ``aa``. Features give their spliced bases (or
        translation) in reading direction; a base range gives its bases on
        ``strand`` (default: the strand it was selected on), translated from
        its first base for ``aa``. ``flank=(up, down)`` writes that many bases
        upstream/downstream of each selection instead (Artemis's "upstream /
        downstream bases"), in reading direction.
        """
        from ..sequence import translate

        seq = self.sequence
        if seq is None:
            return []
        n = len(seq)
        out: list[tuple[str, str]] = []

        def region(name, a, b, st):
            up, down = flank
            if up or down:
                if up:
                    lo, hi = (a - up, a - 1) if st > 0 else (b + 1, b + up)
                    tag = f"upstream {up}"
                else:
                    lo, hi = (b + 1, b + down) if st > 0 else (a - down, a - 1)
                    tag = f"downstream {down}"
                lo, hi = max(1, lo), min(n, hi)
                return (f"{name} {tag} {lo}..{hi}{' complement' if st < 0 else ''}", seq.sub(lo, hi, st) if lo <= hi else "")
            return None

        if self.selected:
            for f in self.selected:
                r = region(f.label, f.start, f.end, f.strand or 1)
                if r:
                    out.append(r)
                elif kind == "aa":
                    out.append((f"{f.label} {f.key} {f.location}", f.translate()))
                else:
                    out.append((f"{f.label} {f.key} {f.location}", f.bases()))
        elif self.selected_range:
            a, b = self.selected_range
            st = self.selected_strand if strand is None else strand
            r = region(f"{self.title}", a, b, st)
            if r:
                out.append(r)
            else:
                bases = seq.sub(a, b, st)
                label = f"{self.title}:{a}-{b}{' complement' if st < 0 else ''}"
                out.append((label, translate(bases, self.translation_table) if kind == "aa" else bases))
        return out

    @staticmethod
    def to_fasta(records: list[tuple[str, str]], width: int = 60) -> str:
        lines = []
        for name, s in records:
            lines.append(f">{name}")
            lines.extend(s[i : i + width] for i in range(0, len(s), width))
        return "\n".join(lines) + ("\n" if lines else "")

    def goto(self, start: int, end: int | None = None) -> None:
        self.gotoRequested.emit(start, end if end is not None else start)

    # ---- editing ----------------------------------------------------------
    def features_in(self, start: int, end: int) -> list[Feature]:
        return [f for e in self.group.entries for f in e.features if f.start <= end and f.end >= start]

    def add_feature(self, feature: Feature, entry: Entry | None = None) -> Feature:
        (entry or self.group.default_entry).add(feature)
        self._changed()
        return feature

    def delete_features(self, features: list[Feature]) -> None:
        for f in features:
            if f.entry is not None:
                f.entry.remove(f)
        self.selected = [f for f in self.selected if f not in features]
        self._changed()
        self.selectionChanged.emit()

    def feature_edited(self, feature: Feature) -> None:
        if feature.entry is not None:
            feature.entry.resort()
        self._changed()

    def new_feature_from_selection(self, key: str = "misc_feature", strand: int = 1) -> Feature | None:
        b = self.selection_bounds()
        if not b:
            return None
        f = Feature(key, Location.simple(b[0], b[1], strand))
        self.add_feature(f)
        self.select([f])
        return f

    def _changed(self) -> None:
        self.modified = True
        self.featuresChanged.emit()

    # ---- base editing ------------------------------------------------------
    def insert_bases(self, position: int, bases: str) -> None:
        for e in self.group.entries:
            if e.sequence is self.sequence:
                e.insert_bases(position, bases)
        self._invalidate_sequence()
        self.modified = True
        self.sequenceChanged.emit()
        self.featuresChanged.emit()

    # ---- files --------------------------------------------------------
    def save_entry(self, entry: Entry, path: str | None = None, fmt: str | None = None) -> str:
        path = path or entry.path
        if not path:
            raise ValueError("entry has no file name; use Save As")
        fmt = fmt or format_from_path(path) or entry.format or "embl"
        write_entries(entry, path, fmt)
        entry.path = path
        entry.format = fmt
        self.modified = False
        return os.path.abspath(path)

    def search_bases(self, pattern: str, from_pos: int = 0, both_strands: bool = True) -> tuple[int, int, int] | None:
        """Next match of ``pattern`` after ``from_pos``; returns (start, end, strand)."""
        from ..sequence import reverse_complement

        s = str(self.sequence)
        p = "".join(pattern.split()).lower()
        hits = []
        i = s.find(p, from_pos)
        if i >= 0:
            hits.append((i + 1, i + len(p), 1))
        if both_strands:
            rc = reverse_complement(p)
            j = s.find(rc, from_pos)
            if j >= 0:
                hits.append((j + 1, j + len(p), -1))
        if not hits and from_pos > 0:
            return self.search_bases(pattern, 0, both_strands)
        return min(hits) if hits else None

    def find_features(self, text: str) -> list[Feature]:
        t = text.lower()
        out = []
        for f in self.group.features:
            if t in f.label.lower() or any(v is not None and t in v.lower() for _, v in f.qualifiers):
                out.append(f)
        return out


def visible_positions(positions: list[int], start: int, end: int) -> list[int]:
    """Slice of a sorted position list that falls in ``start..end``."""
    return positions[bisect.bisect_left(positions, start) : bisect.bisect_right(positions, end)]
