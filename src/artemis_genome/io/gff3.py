"""GFF3 reading and writing.

Lines that share an ``ID`` become one multi-segment feature (GFF3 spec), and
CDS/exon/UTR lines that share a ``Parent`` and type are merged into one
feature with a ``join`` location, as Artemis displays them. Embedded
``##FASTA`` sequences are attached to the matching entries.
"""

from __future__ import annotations

from typing import IO, Iterator
from urllib.parse import quote, unquote

from ..entry import Entry
from ..feature import Feature, Qualifiers
from ..location import Location, Segment
from ..sequence import Sequence
from . import fasta
from ._insdc import ParseError

MERGE_BY_PARENT = {"CDS", "exon", "five_prime_UTR", "three_prime_UTR", "UTR", "pseudogenic_exon", "polypeptide_motif"}
_RESERVED = {"ID", "Name", "Alias", "Parent", "Target", "Gap", "Derives_from", "Note", "Dbxref", "Ontology_term", "Is_circular"}


def parse(handle: IO[str]) -> Iterator[Entry]:
    regions: dict[str, tuple[int, int]] = {}
    order: list[str] = []
    rows: dict[str, list[tuple]] = {}
    directives: list[str] = []
    fasta_lines: list[str] = []
    in_fasta = False
    for lineno, raw in enumerate(handle, 1):
        line = raw.rstrip("\n\r")
        if in_fasta:
            fasta_lines.append(line)
            continue
        if not line.strip():
            continue
        if line.startswith("##FASTA"):
            in_fasta = True
            continue
        if line.startswith(">"):  # FASTA without the directive
            in_fasta = True
            fasta_lines.append(line)
            continue
        if line.startswith("##"):
            directives.append(line)
            if line.startswith("##sequence-region"):
                p = line.split()
                if len(p) >= 4:
                    regions[p[1]] = (int(p[2]), int(p[3]))
                    if p[1] not in rows:
                        rows[p[1]] = []
                        order.append(p[1])
            continue
        if line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) != 9:
            raise ParseError(f"line {lineno}: expected 9 tab-separated columns, got {len(cols)}")
        seqid = unquote(cols[0])
        if seqid not in rows:
            rows[seqid] = []
            order.append(seqid)
        rows[seqid].append((lineno, cols))

    seqs = {e.name: e.sequence for e in fasta.parse_lines(fasta_lines)} if fasta_lines else {}
    for sid in seqs:
        if sid not in rows:
            rows[sid] = []
            order.append(sid)
    for seqid in order:
        entry = Entry(seqid, _build_features(rows[seqid]), seqs.get(seqid), header={"gff_directives": directives}, format="gff3")
        if seqid in regions:
            entry.header["sequence_region"] = regions[seqid]
        yield entry


def _parse_attributes(text: str) -> list[tuple[str, str | None]]:
    out: list[tuple[str, str | None]] = []
    if text.strip() in ("", "."):
        return out
    for part in text.strip().strip(";").split(";"):
        part = part.strip()
        if not part:
            continue
        if "=" not in part:
            out.append((unquote(part), None))
            continue
        k, v = part.split("=", 1)
        k = unquote(k.strip())
        for val in v.split(","):
            out.append((k, unquote(val.replace("+", " ")) if k not in _RESERVED else unquote(val)))
    return out


def _build_features(rows: list[tuple]) -> list[Feature]:
    groups: dict[tuple, dict] = {}
    for lineno, cols in rows:
        _, source, ftype, start, end, score, strand, phase, attrs = cols
        try:
            a, b = int(start), int(end)
        except ValueError as e:
            raise ParseError(f"line {lineno}: bad coordinates {start!r}..{end!r}") from e
        quals = _parse_attributes(attrs)
        qd = {k: v for k, v in quals}
        fid = qd.get("ID")
        parent = qd.get("Parent")
        if ftype in MERGE_BY_PARENT and parent:
            gkey = ("P", ftype, parent)
        elif fid:
            gkey = ("I", fid)
        else:
            gkey = ("L", lineno)
        st = -1 if strand == "-" else 1
        seg = Segment(min(a, b), max(a, b), st)
        g = groups.get(gkey)
        if g is None:
            groups[gkey] = {
                "type": ftype, "segments": [seg], "quals": quals, "ids": [fid],
                "phases": [phase], "source": source, "score": score, "strand": strand,
            }
        else:
            g["segments"].append(seg)
            g["ids"].append(fid)
            g["phases"].append(phase)
            # carry over attributes not yet present (e.g. per-exon notes)
            names = {k for k, _ in g["quals"]}
            g["quals"].extend((k, v) for k, v in quals if k not in names)
    feats = []
    for g in groups.values():
        segs = sorted(g["segments"], key=lambda s: s.start)
        if segs[0].strand < 0:
            segs.reverse()
        quals = g["quals"]
        ids = g["ids"]
        if len(set(ids)) > 1:  # distinct per-segment IDs merged by Parent
            quals = [(k, v) for k, v in quals if k != "ID"]
        order_ids = [i for _, i in sorted(zip([s.start for s in g["segments"]], ids))]
        extra = {"gff_source": g["source"], "gff_score": g["score"], "gff_segment_ids": order_ids,
                 "gff_unstranded": g["strand"] in (".", "?")}
        feats.append(Feature(g["type"], Location(segs), Qualifiers(quals), extra=extra))
    return feats


def _enc(s: str) -> str:
    return quote(s, safe=" :/|^!*'()[]{}@$~`<>?")


def write(entry: Entry, handle: IO[str], *, include_sequence: bool = True, header: bool = True) -> None:
    if header:
        handle.write("##gff-version 3\n")
        if entry.length:
            handle.write(f"##sequence-region {_enc(entry.name)} 1 {entry.length}\n")
    seqid = _enc(entry.name or "unnamed")
    used_ids: set[str] = set()
    for n, f in enumerate(entry.features, 1):
        segs = f.location.genomic_segments()
        quals = f.qualifiers
        ids = f.extra.get("gff_segment_ids") if len(f.extra.get("gff_segment_ids") or []) == len(segs) else None
        fid = quals.get("ID")
        if fid is None and ids is None and len(segs) > 1 and "Parent" not in quals:
            fid = f"{f.label}:{f.key}:{n}" if f.label != f.key else f"{f.key}:{n}"
        if fid:
            used_ids.add(fid)
        phases = _phases(f) if f.key == "CDS" else {}
        attrs = _format_attributes(quals, exclude={"ID"})
        strand = "." if f.extra.get("gff_unstranded") else ("-" if f.location.strand < 0 else "+")
        for i, s in enumerate(segs):
            sid = ids[i] if ids and ids[i] else fid
            a = (f"ID={_enc(sid)};" if sid else "") + attrs
            seg_strand = strand if f.location.strand != 0 else ("-" if s.strand < 0 else "+")
            handle.write("\t".join([
                seqid, f.extra.get("gff_source") or "artemis", f.key, str(s.start), str(s.end),
                f.extra.get("gff_score") or ".", seg_strand, phases.get(i, "."), a.rstrip(";") or ".",
            ]) + "\n")
    if include_sequence and entry.sequence is not None:
        handle.write("##FASTA\n")
        fasta.write([entry], handle)


def _format_attributes(quals: Qualifiers, exclude: set[str]) -> str:
    parts = []
    for name, values in quals.to_dict().items():
        if name in exclude:
            continue
        vals = ["true" if v is None else v for v in values]
        parts.append(f"{_enc(name)}={','.join(_enc(v).replace(',', '%2C') for v in vals)};")
    return "".join(parts)


def _phases(f: Feature) -> dict[int, str]:
    """GFF phase per genomic-order segment index."""
    segs = f.location.genomic_segments()
    bio = list(f.location.segments)
    offset = f.codon_start - 1
    done = 0
    out = {}
    for s in bio:
        phase = offset if done == 0 else (3 - (done - offset) % 3) % 3
        out[segs.index(s)] = str(phase)
        done += s.length
    return out
