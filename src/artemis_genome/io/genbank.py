"""GenBank flat file reading and writing."""

from __future__ import annotations

import datetime
from typing import IO, Iterator

from ..entry import Entry
from ..sequence import Sequence
from ._insdc import ParseError, format_feature, split_key_line, parse_feature_block, parse_sequence_lines


def parse(handle: IO[str]) -> Iterator[Entry]:
    header: list[str] = []
    feats: list[tuple[str, list[str], int]] = []
    seq_lines: list[str] = []
    state = "header"
    seen_any = False
    for lineno, raw in enumerate(handle, 1):
        line = raw.rstrip("\n\r")
        if not line.strip():
            continue
        seen_any = True
        if line.startswith("//"):
            yield _build(header, feats, seq_lines)
            header, feats, seq_lines, state, seen_any = [], [], [], "header", False
            continue
        if state == "header":
            if line.startswith("FEATURES"):
                state = "features"
            elif line.startswith("ORIGIN"):
                state = "sequence"
            else:
                header.append(line)
        elif state == "features":
            if line[:1] not in (" ",):
                if line.startswith("ORIGIN"):
                    state = "sequence"
                elif line.startswith(("BASE COUNT", "CONTIG")):
                    header.append(line)
                else:
                    header.append(line)
                continue
            if len(line) > 5 and line[5] != " ":
                key, loc = split_key_line(line[5:])
                feats.append((key, [loc], lineno))
            else:
                if not feats:
                    raise ParseError(f"line {lineno}: feature continuation with no feature")
                feats[-1][1].append(line[21:].strip())
        else:
            seq_lines.append(line)
    if seen_any:
        yield _build(header, feats, seq_lines)


def _build(header: list[str], feats, seq_lines: list[str]) -> Entry:
    meta: dict = {"genbank": header}
    name = ""
    for i, line in enumerate(header):
        if line.startswith("LOCUS"):
            parts = line.split()
            name = parts[1] if len(parts) > 1 else ""
            if "circular" in parts:
                meta["topology"] = "circular"
        elif line.startswith("DEFINITION"):
            desc = [line[12:].strip()]
            for nxt in header[i + 1 :]:
                if nxt.startswith("            "):
                    desc.append(nxt.strip())
                else:
                    break
            meta["description"] = " ".join(desc)
        elif line.startswith("ACCESSION"):
            meta["accession"] = line[12:].split()[0] if line[12:].split() else ""
    features = [parse_feature_block(k, body, ln) for k, body, ln in feats]
    seq = parse_sequence_lines(seq_lines) if seq_lines else None
    e = Entry(name, features, Sequence(seq, name) if seq is not None else None, header=meta, format="genbank")
    for f in e.features:
        t = f.qualifiers.get("transl_table")
        if f.key == "CDS" and t and t.strip().isdigit():
            e.translation_table = int(t)
            break
    return e


def write(entry: Entry, handle: IO[str]) -> None:
    header = entry.header.get("genbank")
    if header:
        for line in header:
            handle.write(line + "\n")
    else:
        topo = entry.header.get("topology", "linear")
        date = datetime.date.today().strftime("%d-%b-%Y").upper()
        name = (entry.name or "unnamed")[:16]
        handle.write(f"LOCUS       {name:<16} {entry.length:>11} bp    DNA     {topo:<8} UNC {date}\n")
        handle.write(f"DEFINITION  {entry.header.get('description', '.')}\n")
        handle.write(f"ACCESSION   {entry.header.get('accession', name)}\n")
    handle.write("FEATURES             Location/Qualifiers\n")
    for f in entry.features:
        for line in format_feature(f, "     "):
            handle.write(line + "\n")
    if entry.sequence is not None:
        s = str(entry.sequence)
        handle.write("ORIGIN\n")
        for i in range(0, len(s), 60):
            chunk = s[i : i + 60]
            blocks = " ".join(chunk[j : j + 10] for j in range(0, len(chunk), 10))
            handle.write(f"{i + 1:>9} {blocks}\n")
    handle.write("//\n")
