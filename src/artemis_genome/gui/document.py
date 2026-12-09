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
        # Selected exons: id(feature) -> segment indices (Artemis selects the
        # clicked segment of a multi-segment feature, not the whole feature).
        self.selected_segments: dict[int, set[int]] = {}
        self.show_source_features = False  # Artemis hides 'source' by default
        self.hidden_entries: set[int] = set()  # id(entry) of entries switched off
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
    def select(self, features: list[Feature], *, goto: bool = False, segments: dict[int, set[int]] | None = None) -> None:
        self.selected = list(features)
        self.selected_segments = dict(segments or {})
        self.selected_range = None
        self.selectionChanged.emit()
        if goto and features:
            self.goto(min(f.start for f in features), max(f.end for f in features))

    def toggle(self, feature: Feature, segment: int | None = None) -> None:
        """Shift-click: add or remove a feature (or one of its exons)."""
        if segment is not None and len(feature.location.segments) > 1:
            segs = self.selected_segments.setdefault(id(feature), set())
            if feature in self.selected and (not segs or segment in segs):
                if segs:
                    segs.discard(segment)
                if not segs:
                    self.selected.remove(feature)
                    self.selected_segments.pop(id(feature), None)
            else:
                if feature not in self.selected:
                    self.selected.append(feature)
                segs.add(segment)
        elif feature in self.selected:
            self.selected.remove(feature)
            self.selected_segments.pop(id(feature), None)
        else:
            self.selected.append(feature)
        self.selected_range = None
        self.selectionChanged.emit()

    def select_range(self, start: int, end: int, strand: int = 1) -> None:
        a, b = sorted((max(1, start), min(self.length, end)))
        self.selected = []
        self.selected_segments = {}
        self.selected_range = (a, b)
        self.selected_strand = -1 if strand < 0 else 1
        self.selectionChanged.emit()

    def clear_selection(self) -> None:
        self.selected = []
        self.selected_segments = {}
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

    # ---- the Artemis selection line -----------------------------------------
    def codon_context(self, start: int, end: int, strand: int) -> list[str]:
        """For a base range, which codons of which CDS it covers
        (e.g. ``codon 12 (aa K) in feature thrL``)."""
        out = []
        for f in self.features_in(start, end):
            if f.key not in ("CDS", "cds?") or f.strand != strand:
                continue
            first = end if strand < 0 else start  # first base in reading direction
            last = start if strand < 0 else end
            i0, i1 = feature_position(f, first), feature_position(f, last)
            if i0 is None and i1 is None:
                continue
            cs = f.codon_start - 1
            try:
                prot = f.translate()
            except (IndexError, ValueError):
                prot = ""
            parts = []
            for i, label in ((i0, "from"), (i1, "to")):
                if i is None or i < cs:
                    continue
                k = (i - cs) // 3 + 1
                aa = prot[k - 1] if 0 < k <= len(prot) else "*"
                parts.append((k, aa, (i - cs) % 3 + 1))
            if not parts:
                continue
            if len(parts) == 2 and parts[0][0] == parts[1][0]:
                parts = parts[:1]
            text = " to ".join(f"codon {k} ({aa})" + (f" base {b}" if b != 1 and len(parts) == 1 and end - start + 1 < 3 else "") for k, aa, b in parts)
            out.append(f"{text} of {len(prot)} in {f.key} {f.label}")
        return out

    def selection_text(self) -> str:
        """The line Artemis shows above its displays describing the selection."""
        n = self.length
        if self.selected_range:
            a, b = self.selected_range
            count = b - a + 1
            if self.selected_strand > 0:
                head = f"One selected base on forward strand: {a:,}" if count == 1 else f"{count:,} selected bases on forward strand: {a:,}..{b:,}"
            else:
                ra, rb = n - b + 1, n - a + 1
                head = (f"One selected base on reverse strand: {ra:,} = complement({a:,})" if count == 1
                        else f"{count:,} selected bases on reverse strand: {ra:,}..{rb:,} = complement({a:,}..{b:,})")
            bits = [head]
            if count <= 60 and self.sequence is not None:
                from ..codon import get_code

                bases = self.sequence.sub(a, b, self.selected_strand)
                if count == 3:
                    code = get_code(self.translation_table)
                    aa = code.translate_codon(bases)
                    bits.append(f"codon {bases.upper()} = {aa} ({THREE_LETTER.get(aa, '?')})")
                elif count % 3 == 0:
                    from ..sequence import translate

                    bits.append(f"translation {translate(bases, self.translation_table)}")
            ctx = self.codon_context(a, b, self.selected_strand)
            if ctx:
                bits.append("; ".join(ctx))
            if count >= 10 and self.sequence is not None:
                bits.append(f"GC {self.sequence.gc_content(a, b) * 100:.1f}%")
            return "   ".join(bits)
        if self.selected:
            fs = self.selected
            total = sum(f.length for f in fs)
            all_cds = all(f.key in ("CDS", "cds?") for f in fs)
            aa = 0
            if all_cds and self.sequence is not None:
                try:
                    aa = sum(len(f.translate()) for f in fs)
                except (IndexError, ValueError):
                    aa = 0
            if len(fs) == 1:
                f = fs[0]
                text = f"Selected feature: {f.key} {f.label} {f.location}   bases {total:,}" + (f"  amino acids {aa:,}" if all_cds else "")
                segs = self.selected_segments.get(id(f))
                if segs and len(f.location.segments) > 1:
                    text += "  " + ", ".join(f"exon no. {i + 1}" for i in sorted(segs))
                quals = " ".join(f"/{k}={v}" if v is not None else f"/{k}" for k, v in f.qualifiers if k not in ("translation", "note"))
                text += f"   ({quals[:150]})" if quals else ""
                return text
            return f"{len(fs)} selected features  total bases {total:,}" + (f"  total amino acids {aa:,}" if all_cds else "")
        return "Nothing selected"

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
        """Features drawn in ``start..end``: visible entries only, and no
        'source' features unless switched on (as in Artemis)."""
        return [f for e in self.group.entries if id(e) not in self.hidden_entries for f in e.features
                if f.start <= end and f.end >= start and (self.show_source_features or f.key != "source")]

    def set_entry_visible(self, entry: Entry, visible: bool) -> None:
        if visible:
            self.hidden_entries.discard(id(entry))
        else:
            self.hidden_entries.add(id(entry))
        self.optionsChanged.emit()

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


THREE_LETTER = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His",
    "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
    "Y": "Tyr", "V": "Val", "*": "stop", "X": "unknown",
}


def feature_position(feature: Feature, base: int) -> int | None:
    """0-based offset of genome ``base`` in the feature's spliced sequence
    (reading direction), or None if the base is not in an exon."""
    done = 0
    for s in feature.location.segments:
        if s.start <= base <= s.end:
            return done + (base - s.start if s.strand >= 0 else s.end - base)
        done += s.length
    return None


def visible_positions(positions: list[int], start: int, end: int) -> list[int]:
    """Slice of a sorted position list that falls in ``start..end``."""
    return positions[bisect.bisect_left(positions, start) : bisect.bisect_right(positions, end)]
