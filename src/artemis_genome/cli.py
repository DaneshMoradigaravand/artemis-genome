"""Command line interface: ``artemis [files]`` opens the desktop app; sub-commands
give scriptable access to the core library."""

from __future__ import annotations

import argparse
import sys

from . import __version__
from .io import FORMATS, read, write

COMMANDS = {"view", "info", "convert", "translate", "orfs", "stops", "gc"}


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    # `artemis genome.embl extra.gff` behaves like the original `art` launcher.
    if not argv or (argv[0] not in COMMANDS and not argv[0].startswith("-")):
        argv = ["view", *argv]
    p = argparse.ArgumentParser(prog="artemis", description="Artemis genome browser and annotation tool (Python edition).")
    p.add_argument("--version", action="version", version=f"artemis-genome {__version__}")
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("view", help="open the desktop browser (default)")
    s.add_argument("files", nargs="*", help="sequence file, then optional extra feature files")

    s = sub.add_parser("info", help="summarise entries and feature keys")
    s.add_argument("file")

    s = sub.add_parser("convert", help="convert between EMBL, GenBank, GFF3 and FASTA")
    s.add_argument("input")
    s.add_argument("output")
    s.add_argument("-t", "--to", choices=[f for f in FORMATS if f != "raw"], help="output format (default: from extension)")
    s.add_argument("--features", nargs="*", default=[], help="extra feature files to merge into the output")

    s = sub.add_parser("translate", help="write protein FASTA for CDS features")
    s.add_argument("file")
    s.add_argument("-k", "--key", default="CDS")
    s.add_argument("-g", "--genetic-code", type=int, help="override the translation table")
    s.add_argument("-o", "--output", default="-")

    s = sub.add_parser("orfs", help="find open reading frames and write them as features")
    s.add_argument("file")
    s.add_argument("-m", "--min-length", type=int, default=300)
    s.add_argument("-g", "--genetic-code", type=int)
    s.add_argument("-o", "--output", default="-", help="output file (format from extension; default GFF3 to stdout)")

    s = sub.add_parser("gc", help="sliding-window GC content / skew as TSV")
    s.add_argument("file")
    s.add_argument("-w", "--window", type=int, default=120)
    s.add_argument("-s", "--step", type=int)
    s.add_argument("--kind", default="gc", choices=["gc", "gc_skew", "at_skew", "gc3"])

    s = sub.add_parser("stops", help="list stop codon positions in all six frames as TSV")
    s.add_argument("file")
    s.add_argument("-g", "--genetic-code", type=int)

    a = p.parse_args(argv)
    return globals()[f"_cmd_{a.cmd}"](a)


def _out(path: str):
    import contextlib

    return contextlib.nullcontext(sys.stdout) if path == "-" else open(path, "w")


def _cmd_view(a) -> int:
    from .gui import run

    return run(a.files)


def _cmd_info(a) -> int:
    for e in read(a.file):
        print(f"{e.name}\t{e.format}\t{e.length:,} bp\t{len(e.features):,} features\tgenetic code {e.translation_table}")
        if e.header.get("description"):
            print(f"  {e.header['description']}")
        if e.sequence is not None and e.length:
            print(f"  GC {e.sequence.gc_content() * 100:.2f}%")
        counts: dict[str, int] = {}
        for f in e.features:
            counts[f.key] = counts.get(f.key, 0) + 1
        for k in sorted(counts):
            print(f"  {k:<20}{counts[k]:>8,}")
    return 0


def _cmd_convert(a) -> int:
    entries = read(a.input)
    for extra in a.features:
        for e2 in read(extra):
            target = next((e for e in entries if e.name == e2.name), entries[0])
            for f in list(e2.features):
                target.add(f)
    write(entries, a.output, a.to)
    return 0


def _cmd_translate(a) -> int:
    with _out(a.output) as fh:
        for e in read(a.file):
            for f in e.find(key=a.key):
                prot = f.translate(table=a.genetic_code)
                fh.write(f">{f.label} {e.name}:{f.location}\n")
                for i in range(0, len(prot), 60):
                    fh.write(prot[i : i + 60] + "\n")
    return 0


def _cmd_orfs(a) -> int:
    from .entry import Entry
    from .feature import Feature
    from .location import Location

    out = []
    for e in read(a.file):
        if e.sequence is None:
            continue
        code = a.genetic_code or e.translation_table
        orfs = Entry(e.name, sequence=None, format="gff3")
        for i, o in enumerate(e.sequence.orfs(a.min_length, code), 1):
            orfs.add(Feature("CDS", Location.simple(o.start, o.end, o.strand), [("ID", f"{e.name}_orf{i}"), ("note", f"frame {o.frame}")]))
        orfs.header["sequence_region"] = (1, e.length)
        out.append(orfs)
    if a.output == "-":
        write(out, sys.stdout, "gff3")
    else:
        write(out, a.output)
    return 0


def _cmd_gc(a) -> int:
    print("seqid\tposition\tvalue")
    for e in read(a.file):
        if e.sequence is not None:
            for pos, v in e.sequence.window_plot(a.kind, a.window, a.step):
                print(f"{e.name}\t{pos}\t{v:.4f}")
    return 0


def _cmd_stops(a) -> int:
    print("seqid\tframe\tposition")
    for e in read(a.file):
        if e.sequence is None:
            continue
        for frame, positions in e.sequence.stop_codons(a.genetic_code or e.translation_table).items():
            for pos in positions:
                print(f"{e.name}\t{frame}\t{pos}")
    return 0


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
