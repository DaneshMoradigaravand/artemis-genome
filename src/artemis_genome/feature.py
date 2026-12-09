"""Feature and qualifier model (the equivalent of Artemis's Feature/Qualifier)."""

from __future__ import annotations

from typing import TYPE_CHECKING, Iterable, Iterator

from .codon import get_code
from .location import Location
from .sequence import translate

if TYPE_CHECKING:  # pragma: no cover
    from .entry import Entry

# RGB colours from Artemis's default ``options`` file (colour_0 .. colour_17).
ARTEMIS_COLOURS: dict[int, tuple[int, int, int]] = {
    0: (255, 255, 255), 1: (100, 100, 100), 2: (255, 0, 0), 3: (0, 255, 0),
    4: (0, 0, 255), 5: (0, 255, 255), 6: (255, 0, 255), 7: (245, 245, 0),
    8: (152, 251, 152), 9: (135, 206, 250), 10: (255, 165, 0), 11: (200, 150, 100),
    12: (255, 200, 200), 13: (170, 170, 170), 14: (0, 0, 0), 15: (255, 63, 63),
    16: (255, 127, 127), 17: (255, 191, 191),
}

# Default colour number per feature key (Artemis ``colour_of_<key>``).
KEY_COLOURS: dict[str, int] = {
    "CDS": 5, "cds?": 7, "BLASTCDS": 2, "BLASTN_HIT": 6, "CRUNCH_D": 2, "CRUNCH_X": 15,
    "source": 0, "prim_tran": 0, "stem_loop": 2, "misc_feature": 3, "misc_RNA": 12,
    "delta": 3, "LTR": 4, "repeat_region": 9, "repeat_unit": 9, "terminator": 3,
    "promoter": 3, "intron": 1, "exon": 7, "mRNA": 1, "tRNA": 8, "TATA": 3, "bldA": 2,
    "GFF": 11, "start_codon": 6,
}
DEFAULT_COLOUR = (255, 255, 255)

# Qualifier names Artemis tries, in order, when choosing a feature label.
LABEL_QUALIFIERS = ("label", "gene", "locus_tag", "systematic_id", "primary_name", "Name", "ID", "product", "Parent")


class Qualifiers:
    """Ordered multi-map of qualifier name -> values.

    A value of ``None`` represents a bare qualifier such as ``/pseudo``.
    """

    __slots__ = ("_items",)

    def __init__(self, items: Iterable[tuple[str, str | None]] = ()):
        self._items: list[tuple[str, str | None]] = list(items)

    def __iter__(self) -> Iterator[tuple[str, str | None]]:
        return iter(self._items)

    def __len__(self) -> int:
        return len(self._items)

    def __contains__(self, name: str) -> bool:
        return any(n == name for n, _ in self._items)

    def __repr__(self) -> str:
        return f"Qualifiers({self._items!r})"

    def __eq__(self, other: object) -> bool:
        return isinstance(other, Qualifiers) and self._items == other._items

    def names(self) -> list[str]:
        seen: dict[str, None] = {}
        for n, _ in self._items:
            seen.setdefault(n)
        return list(seen)

    def get(self, name: str, default: str | None = None) -> str | None:
        for n, v in self._items:
            if n == name:
                return v
        return default

    def get_all(self, name: str) -> list[str | None]:
        return [v for n, v in self._items if n == name]

    def add(self, name: str, value: str | None = None) -> None:
        self._items.append((name, value))

    def set(self, name: str, *values: str | None) -> None:
        """Replace all values of ``name`` (keeps the position of the first one)."""
        values = values or (None,)
        idx = next((i for i, (n, _) in enumerate(self._items) if n == name), len(self._items))
        head = self._items[:idx]
        tail = [(n, v) for n, v in self._items[idx:] if n != name]
        self._items = head + [(name, v) for v in values] + tail

    def remove(self, name: str) -> int:
        n0 = len(self._items)
        self._items = [(n, v) for n, v in self._items if n != name]
        return n0 - len(self._items)

    def copy(self) -> "Qualifiers":
        return Qualifiers(self._items)

    def to_dict(self) -> dict[str, list[str | None]]:
        out: dict[str, list[str | None]] = {}
        for n, v in self._items:
            out.setdefault(n, []).append(v)
        return out


class Feature:
    """An annotated feature: key (e.g. ``CDS``), location and qualifiers."""

    def __init__(self, key: str, location: Location | str, qualifiers: Qualifiers | Iterable[tuple[str, str | None]] = (), *, extra: dict | None = None):
        self.key = key
        self.location = Location.parse(location) if isinstance(location, str) else location
        self.qualifiers = qualifiers if isinstance(qualifiers, Qualifiers) else Qualifiers(qualifiers)
        self.entry: "Entry | None" = None
        # Format-specific data that has no INSDC equivalent (e.g. GFF source/score/phase).
        self.extra: dict = extra or {}

    def __repr__(self) -> str:
        return f"Feature({self.key!r}, {self.location.to_string()!r}, label={self.label!r})"

    # ---- convenience -------------------------------------------------------
    @property
    def start(self) -> int:
        return self.location.start

    @property
    def end(self) -> int:
        return self.location.end

    @property
    def strand(self) -> int:
        return self.location.strand

    @property
    def length(self) -> int:
        return self.location.length

    @property
    def label(self) -> str:
        for q in LABEL_QUALIFIERS:
            v = self.qualifiers.get(q)
            if v:
                return v
        return self.key

    @property
    def id(self) -> str | None:
        for q in ("ID", "locus_tag", "systematic_id", "gene"):
            v = self.qualifiers.get(q)
            if v:
                return v
        return None

    @property
    def colour(self) -> tuple[int, int, int]:
        """RGB colour: ``/colour`` qualifier (number or ``r g b``), else the key default."""
        v = self.qualifiers.get("colour") or self.qualifiers.get("color")
        if v:
            parts = v.replace(",", " ").split()
            try:
                if len(parts) == 3:
                    return tuple(max(0, min(255, int(p))) for p in parts)  # type: ignore[return-value]
                if len(parts) == 1:
                    return ARTEMIS_COLOURS.get(int(parts[0]), DEFAULT_COLOUR)
            except ValueError:
                pass
        return ARTEMIS_COLOURS.get(KEY_COLOURS.get(self.key, -1), DEFAULT_COLOUR)

    @property
    def translation_table(self) -> int:
        v = self.qualifiers.get("transl_table")
        if v and v.strip().isdigit():
            return int(v)
        if self.entry is not None:
            return self.entry.translation_table
        return 11

    @property
    def codon_start(self) -> int:
        v = self.qualifiers.get("codon_start")
        return int(v) if v and v.strip() in ("1", "2", "3") else 1

    # ---- sequence ----------------------------------------------------------
    def bases(self, sequence=None) -> str:
        """Spliced nucleotide sequence in the feature's reading direction."""
        seq = sequence
        if seq is None and self.entry is not None:
            seq = self.entry.sequence
            group = getattr(self.entry, "group", None)
            if seq is None and group is not None:
                seq = group.sequence  # a feature-only entry (e.g. a .tab file) read onto a sequence
        if seq is None:
            raise ValueError("feature has no sequence; pass one or add it to an Entry")
        return "".join(seq.sub(s.start, s.end, s.strand) for s in self.location.segments if s.kind != "^" and not s.remote)

    def translate(self, sequence=None, table: int | None = None) -> str:
        """Conceptual translation, honouring ``/codon_start`` and ``/transl_table``."""
        b = self.bases(sequence)[self.codon_start - 1 :]
        code = get_code(table or self.translation_table)
        partial5 = self.location.partial_5prime or self.codon_start != 1
        return translate(b, code, cds=not partial5) if not partial5 else _strip_stop(translate(b, code))

    def copy(self) -> "Feature":
        return Feature(self.key, Location(list(self.location.segments), self.location.operator), self.qualifiers.copy(), extra=dict(self.extra))


def _strip_stop(p: str) -> str:
    return p[:-1] if p.endswith("*") else p
