"""Command line interface: ``artemis [files]`` opens the desktop app; sub-commands
give scriptable access to the core library."""

from __future__ import annotations

import argparse
import sys

from . import __version__
from .io import FORMATS, read, write

COMMANDS = {"view", "info", "convert", "translate", "orfs", "stops", "gc", "blast", "coverage", "install-desktop", "act", "dnaplotter"}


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

    s = sub.add_parser("act", help="ACT: compare genomes (seq1 comparison seq2 [comparison seq3 ...])")
    s.add_argument("files", nargs="*", help="sequence, comparison (crunch or BLAST tabular), sequence, ...")

    s = sub.add_parser("dnaplotter", help="circular genome plot (DNAPlotter)")
    s.add_argument("files", nargs="+", help="sequence file, then optional feature files")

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

    s = sub.add_parser("blast", help="search the genome with query sequences (BLAST+ needed); hits as GFF3/EMBL")
    s.add_argument("genome")
    s.add_argument("query", help="FASTA file of query sequences")
    s.add_argument("-p", "--program", default="tblastn", choices=["blastn", "tblastn", "tblastx"])
    s.add_argument("-e", "--evalue", type=float, default=1e-5)
    s.add_argument("-o", "--output", default="-", help="output file (format from extension; default GFF3 to stdout)")

    s = sub.add_parser("coverage", help="read depth from a BAM file as TSV")
    s.add_argument("bam")
    s.add_argument("region", help="contig or contig:start-end")
    s.add_argument("-b", "--bins", type=int, default=100)

    sub.add_parser("install-desktop", help="Linux: add Artemis to the applications menu (icon + .desktop file)")

    a = p.parse_args(argv)
    return globals()[f"_cmd_{a.cmd.replace('-', '_')}"](a)


def _out(path: str):
    import contextlib

    return contextlib.nullcontext(sys.stdout) if path == "-" else open(path, "w")


def _cmd_view(a) -> int:
    from .gui import run

    return run(a.files)


def _cmd_act(a) -> int:
    from .gui import run

    return run(a.files, "act")


def _cmd_dnaplotter(a) -> int:
    from .gui import run

    return run(a.files, "dnaplotter")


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


def _cmd_blast(a) -> int:
    from pathlib import Path

    from .blast import hits_to_features, run_blast
    from .entry import Entry

    query = Path(a.query).read_text()
    out = []
    for e in read(a.genome):
        if e.sequence is None:
            continue
        hits = run_blast(a.program, query, subject_fasta=f">{e.name}\n{e.sequence}\n", evalue=a.evalue, genetic_code=e.translation_table)
        hits_entry = Entry(e.name, format="gff3")
        hits_entry.header["sequence_region"] = (1, e.length)
        key = "BLASTN_HIT" if a.program == "blastn" else "BLASTCDS"
        for f in hits_to_features(hits, side="subject", key=key, program=a.program):
            hits_entry.add(f)
        out.append(hits_entry)
    if a.output == "-":
        write(out, sys.stdout, "gff3")
    else:
        write(out, a.output)
    return 0


def _cmd_coverage(a) -> int:
    from .bam import BamFile

    with BamFile(a.bam) as b:
        ref, _, rng = a.region.partition(":")
        length = dict(b.references)[ref]
        start, end = (int(x.replace(",", "")) for x in rng.split("-")) if rng else (1, length)
        bins = min(a.bins, end - start + 1)
        size = (end - start + 1) / bins
        print("contig\tstart\tend\tmean_depth")
        for i, v in enumerate(b.coverage(ref, start, end, bins)):
            print(f"{ref}\t{start + int(i * size)}\t{start + int((i + 1) * size) - 1}\t{v:.2f}")
    return 0


def _cmd_install_desktop(a) -> int:
    import os
    import shutil
    from importlib.resources import files
    from pathlib import Path

    data = Path(os.environ.get("XDG_DATA_HOME", Path.home() / ".local/share"))
    icon_dir = data / "icons/hicolor/scalable/apps"
    app_dir = data / "applications"
    icon_dir.mkdir(parents=True, exist_ok=True)
    app_dir.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(str(files("artemis_genome") / "resources" / "artemis.svg"), icon_dir / "artemis-genome.svg")
    exe = shutil.which("artemis-gui") or f"{sys.executable} -m artemis_genome view"
    (app_dir / "artemis-genome.desktop").write_text(
        "[Desktop Entry]\nType=Application\nName=Artemis\nGenericName=Genome browser and annotation tool\n"
        f"Exec={exe} %F\nIcon=artemis-genome\nTerminal=false\nCategories=Science;Biology;Education;\n"
    )
    print(f"Installed {app_dir / 'artemis-genome.desktop'}")
    return 0


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
