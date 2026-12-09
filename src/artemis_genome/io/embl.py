"""EMBL flat file reading and writing."""

from __future__ import annotations

import re
from typing import IO, Iterator

from ..entry import Entry
from ..sequence import Sequence
from ._insdc import ParseError, format_feature, split_key_line, parse_feature_block, parse_sequence_lines


def parse(handle: IO[str]) -> Iterator[Entry]:
    """Yield entries from an EMBL file. Also accepts bare ``FT`` feature tables
    (Artemis "tab" files) with no sequence."""
    header: list[str] = []
    feats: list[tuple[str, list[str], int]] = []
    seq_lines: list[str] = []
    in_seq = False
    seen_any = False
    lineno = 0
    for lineno, raw in enumerate(handle, 1):
        line = raw.rstrip("\n\r")
        if not line.strip():
            continue
        seen_any = True
        if line.startswith("//"):
            yield _build(header, feats, seq_lines)
            header, feats, seq_lines, in_seq = [], [], [], False
            seen_any = False
            continue
        if in_seq:
            seq_lines.append(line)
            continue
        tag = line[:2]
        if tag == "FT":
            body = line[5:]
            if body[:1] not in (" ", "") and body.strip():
                key, loc = split_key_line(body)
                feats.append((key, [loc], lineno))
            else:
                if not feats:
                    raise ParseError(f"line {lineno}: feature continuation with no feature")
                feats[-1][1].append(body.strip())
        elif tag == "SQ":
            in_seq = True
        elif tag == "FH":
            continue
        elif line.startswith("     ") and not feats:
            seq_lines.append(line)  # raw sequence without SQ (rare)
        else:
            header.append(line)
    if seen_any:
        yield _build(header, feats, seq_lines)


def _build(header: list[str], feats, seq_lines: list[str]) -> Entry:
    meta: dict = {"embl": header}
    name = ""
    for line in header:
        if line.startswith("ID"):
            m = re.match(r"ID\s+([^;\s]+)", line)
            if m:
                name = m.group(1)
            if "circular" in line:
                meta["topology"] = "circular"
        elif line.startswith("DE"):
            meta["description"] = (meta.get("description", "") + " " + line[5:].strip()).strip()
        elif line.startswith("AC") and "accession" not in meta:
            meta["accession"] = line[5:].split(";")[0].strip()
    features = [parse_feature_block(k, body, ln) for k, body, ln in feats]
    seq = parse_sequence_lines(seq_lines) if seq_lines else None
    e = Entry(name, features, Sequence(seq, name) if seq is not None else None, header=meta, format="embl")
    _set_table(e)
    return e


def _set_table(e: Entry) -> None:
    for f in e.features:
        t = f.qualifiers.get("transl_table")
        if f.key == "CDS" and t and t.strip().isdigit():
            e.translation_table = int(t)
            return


def write(entry: Entry, handle: IO[str]) -> None:
    header = entry.header.get("embl")
    if header:
        for line in header:
            handle.write(line + "\n")
    elif entry.sequence is not None or entry.name:
        topo = entry.header.get("topology", "linear")
        handle.write(f"ID   {entry.name or 'unnamed'}; ; {topo}; genomic DNA; STD; UNC; {entry.length} BP.\nXX\n")
        if entry.header.get("description"):
            handle.write(f"DE   {entry.header['description']}\nXX\n")
    if entry.features:
        handle.write("FH   Key             Location/Qualifiers\nFH\n")
    for f in entry.features:
        for line in format_feature(f, "FT   "):
            handle.write(line + "\n")
    if entry.sequence is not None:
        s = str(entry.sequence)
        counts = {b: s.count(b) for b in "acgt"}
        other = len(s) - sum(counts.values())
        handle.write(f"XX\nSQ   Sequence {len(s)} BP; {counts['a']} A; {counts['c']} C; {counts['g']} G; {counts['t']} T; {other} other;\n")
        for i in range(0, len(s), 60):
            chunk = s[i : i + 60]
            blocks = " ".join(chunk[j : j + 10] for j in range(0, len(chunk), 10))
            handle.write(f"     {blocks:<66}{min(i + 60, len(s)):>9}\n")
    handle.write("//\n")
