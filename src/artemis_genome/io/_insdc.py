"""Shared feature-table logic for EMBL and GenBank flat files."""

from __future__ import annotations

import textwrap

from ..feature import Feature, Qualifiers
from ..location import Location, LocationError

# Qualifiers whose values are written without quotes.
UNQUOTED = {
    "anticodon", "citation", "codon", "codon_start", "colour", "color", "compare", "label",
    "direction", "estimated_length", "mod_base", "number", "rpt_type", "rpt_unit_range",
    "tag_peptide", "transl_except", "transl_table",
}
# Qualifiers whose wrapped lines are joined without a space.
NO_SPACE_JOIN = {"translation", "rpt_unit_seq", "PCR_primers"}


# Width of the qualifier column (80 - 21). A continuation line this long was
# broken mid-word by our writer and is rejoined without a space.
FULL_LINE = 59


class ParseError(ValueError):
    pass


def parse_feature_block(key: str, lines: list[str], lineno: int = 0) -> Feature:
    """``lines`` are the column-21+ contents of a feature (location first)."""
    loc_parts: list[str] = []
    i = 0
    while i < len(lines) and (i == 0 or not lines[i].startswith("/")):
        loc_parts.append(lines[i].strip())
        i += 1
    try:
        location = Location.parse("".join(loc_parts))
    except LocationError as e:
        raise ParseError(f"line {lineno}: {e}") from e
    quals = Qualifiers()
    cur: list[str] | None = None

    def flush():
        if cur is None:
            return
        quals.add(*_parse_qualifier(cur))

    for line in lines[i:]:
        if line.startswith("/") and (cur is None or not _in_open_quote(cur)):
            flush()
            cur = [line.rstrip()]
        elif cur is not None:
            cur.append(line.rstrip())
    flush()
    return Feature(key, location, quals)


def _in_open_quote(parts: list[str]) -> bool:
    text = "\n".join(parts)
    eq = text.find("=")
    if eq < 0 or not text[eq + 1 :].startswith('"'):
        return False
    return text[eq + 1 :].count('"') % 2 == 1


def _parse_qualifier(parts: list[str]) -> tuple[str, str | None]:
    first = parts[0][1:]
    if "=" not in first:
        return first.strip(), None
    name, rest = first.split("=", 1)
    name = name.strip()
    joiner = "" if name in NO_SPACE_JOIN else " "
    value = rest.strip()
    prev_len = len(parts[0].strip())
    for p in parts[1:]:
        p = p.strip()
        j = "" if prev_len >= FULL_LINE else joiner
        value = value + (j if value and p else "") + p
        prev_len = len(p)
    if value.startswith('"') and value.endswith('"') and len(value) >= 2:
        value = value[1:-1].replace('""', '"')
    return name, value


def format_feature(feature: Feature, prefix: str, key_width: int = 16) -> list[str]:
    """Format a feature for a flat file. ``prefix`` is ``'FT   '`` or 5 spaces."""
    lead = prefix + (feature.key + " ").ljust(key_width)
    cont = prefix + " " * key_width
    width = 80 - len(cont)
    out = []
    loc_width = width - max(0, len(lead) - len(cont))
    for i, chunk in enumerate(_wrap_location(feature.location.to_string(), loc_width)):
        out.append((lead if i == 0 else cont) + chunk)
    for name, value in feature.qualifiers:
        if value is None:
            text = f"/{name}"
        elif name in UNQUOTED:
            text = f"/{name}={value}"
        else:
            text = f'/{name}="' + value.replace('"', '""') + '"'
        for chunk in _wrap_text(text, width, break_anywhere=name in NO_SPACE_JOIN):
            out.append(cont + chunk)
    return out


def _wrap_location(text: str, width: int) -> list[str]:
    if len(text) <= width:
        return [text]
    lines, cur = [], ""
    for piece in text.split(","):
        piece_c = piece + ","
        if cur and len(cur) + len(piece_c) > width:
            lines.append(cur)
            cur = ""
        cur += piece_c
    lines.append(cur.rstrip(","))
    return lines


def _wrap_text(text: str, width: int, break_anywhere: bool) -> list[str]:
    """Wrap a qualifier. Lines broken at a space are kept shorter than ``width``;
    lines broken inside a word fill ``width`` exactly, so the reader knows to
    rejoin them without a space (see :func:`_parse_qualifier`)."""
    if len(text) <= width:
        return [text]
    if break_anywhere:
        return [text[i : i + width] for i in range(0, len(text), width)]
    lines: list[str] = []
    cur = ""
    for word in text.split(" "):
        candidate = f"{cur} {word}" if cur else word
        if len(candidate) <= width - 1:
            cur = candidate
            continue
        if cur:
            lines.append(cur)
            cur = ""
        while len(word) > width - 1:
            lines.append(word[:width])
            word = word[width:]
        cur = word
    if cur:
        lines.append(cur)
    return lines


def parse_sequence_lines(lines: list[str]) -> str:
    return "".join(ch for line in lines for ch in line if ch.isalpha() or ch in "*-")


def split_key_line(body: str) -> tuple[str, str]:
    """Split the first line of a feature into key and location text, tolerating
    keys longer than the standard 15 characters."""
    parts = body.strip().split(None, 1)
    return parts[0], (parts[1].strip() if len(parts) > 1 else "")
