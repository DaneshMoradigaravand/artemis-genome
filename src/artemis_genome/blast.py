"""Run NCBI BLAST+ and turn hits into features.

BLAST+ itself is not bundled: install it with ``conda install -c bioconda blast``
(or your OS package manager). With ``remote=True`` the search runs on NCBI's
servers (``-remote``), which needs only the client programs and internet.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

from .feature import Feature
from .location import Location, Segment

PROGRAMS = ("blastn", "blastp", "blastx", "tblastn", "tblastx")
QUERY_TYPE = {"blastn": "dna", "blastx": "dna", "tblastx": "dna", "blastp": "protein", "tblastn": "protein"}
SUBJECT_TYPE = {"blastn": "dna", "tblastn": "dna", "tblastx": "dna", "blastp": "protein", "blastx": "protein"}
OUTFMT = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore stitle positive qseq sseq"
REMOTE_DATABASES = ("nt", "core_nt", "nr", "refseq_protein", "refseq_select_rna", "swissprot", "pdb")


class BlastError(RuntimeError):
    pass


@dataclass(slots=True)
class BlastHit:
    query: str
    subject: str
    pident: float
    length: int
    mismatch: int
    gapopen: int
    qstart: int
    qend: int
    sstart: int
    send: int
    evalue: float
    bitscore: float
    title: str = ""
    positive: int | None = None
    qseq: str = ""
    sseq: str = ""

    @property
    def subject_strand(self) -> int:
        return 1 if self.send >= self.sstart else -1

    @property
    def query_strand(self) -> int:
        return 1 if self.qend >= self.qstart else -1


def parse_tabular(text_or_path: str | os.PathLike) -> list[BlastHit]:
    """Parse BLAST tabular output (``-outfmt 6``/``-m 8``, optionally with stitle)."""
    text = str(text_or_path)
    if isinstance(text_or_path, os.PathLike) or ("\n" not in text and os.path.exists(text)):
        text = Path(text_or_path).read_text()
    hits = []
    for line in text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        c = line.rstrip("\n").split("\t")
        if len(c) < 12:
            raise BlastError(f"not BLAST tabular output: {line[:80]!r}")
        hits.append(BlastHit(c[0], c[1], float(c[2]), int(c[3]), int(c[4]), int(c[5]), int(c[6]), int(c[7]),
                             int(c[8]), int(c[9]), float(c[10]), float(c[11]), c[12] if len(c) > 12 else "",
                             int(c[13]) if len(c) > 13 and c[13].isdigit() else None,
                             c[14] if len(c) > 14 else "", c[15] if len(c) > 15 else ""))
    return hits


# BLOSUM62 off-diagonal pairs with a positive score: BLAST's "+" (conservative substitution).
_POSITIVE_PAIRS = {frozenset(p) for p in ("AS", "RQ", "RK", "ND", "NH", "NS", "DE", "QE", "QK", "EK", "HY",
                                          "IL", "IM", "IV", "LM", "LV", "MV", "FW", "FY", "ST", "WY")}


def alignment_text(hit: BlastHit, width: int = 60, protein: bool | None = None) -> str:
    """BLAST-style pairwise alignment of a hit (needs qseq/sseq): query on
    top, subject below, and between them the residue for identities, '+'
    for conservative substitutions (positives) and a space otherwise."""
    q, s = hit.qseq, hit.sseq
    if not q or not s:
        return "(no alignment: these results were made without qseq/sseq columns)"
    if protein is None:
        protein = bool(set(q.upper()) - set("ACGTUN-"))
    mid = []
    ident = pos = gaps = 0
    for a, b in zip(q.upper(), s.upper()):
        if a == "-" or b == "-":
            gaps += 1
            mid.append(" ")
        elif a == b:
            ident += 1
            pos += 1
            mid.append(a if protein else "|")
        elif protein and frozenset((a, b)) in _POSITIVE_PAIRS:
            pos += 1
            mid.append("+")
        else:
            mid.append(" ")
    n = len(q)
    head = [f"{hit.title or hit.subject}",
            f"Score = {hit.bitscore:g} bits, Expect = {hit.evalue:g}",
            f"Identities = {ident}/{n} ({100 * ident // max(1, n)}%)"
            + (f", Positives = {pos}/{n} ({100 * pos // max(1, n)}%)" if protein else "")
            + f", Gaps = {gaps}/{n} ({100 * gaps // max(1, n)}%)", ""]
    qstep = 1 if hit.qend >= hit.qstart else -1
    sstep = 1 if hit.send >= hit.sstart else -1
    # residues per alignment column in query/subject coordinates (3 for translated sides)
    qmul = 3 if protein and _is_translated(hit, "q") else 1
    smul = 3 if protein and _is_translated(hit, "s") else 1
    qpos, spos = hit.qstart, hit.sstart
    mids = "".join(mid)
    for i in range(0, n, width):
        qa, sa, ma = q[i : i + width], s[i : i + width], mids[i : i + width]
        qn = sum(c != "-" for c in qa) * qmul
        sn = sum(c != "-" for c in sa) * smul
        qe = qpos + qstep * (qn - 1) if qn else qpos
        se = spos + sstep * (sn - 1) if sn else spos
        head += [f"Query  {qpos:<8} {qa}  {qe}", f"       {'':<8} {ma}", f"Sbjct  {spos:<8} {sa}  {se}", ""]
        qpos = qe + qstep if qn else qpos
        spos = se + sstep if sn else spos
    return "\n".join(head)


def _is_translated(hit: BlastHit, side: str) -> bool:
    # A translated side spans ~3x the aligned residues in nucleotide coordinates.
    span = abs((hit.qend if side == "q" else hit.send) - (hit.qstart if side == "q" else hit.sstart)) + 1
    seq = hit.qseq if side == "q" else hit.sseq
    residues = sum(c != "-" for c in seq)
    return residues > 0 and span >= 2.5 * residues


def ncbi_blast_url(program: str, sequence: str) -> str:
    """The NCBI web BLAST page for ``program`` with the query filled in."""
    from urllib.parse import urlencode

    params = {"PAGE_TYPE": "BlastSearch", "PROGRAM": program, "LINK_LOC": "blasthome"}
    if sequence:
        params["QUERY"] = sequence
    return "https://blast.ncbi.nlm.nih.gov/Blast.cgi?" + urlencode(params)


def find_program(program: str) -> str | None:
    """Path to a BLAST+ executable, looking at ``$BLAST_PATH`` then ``$PATH``."""
    extra = os.environ.get("BLAST_PATH")
    return shutil.which(program, path=extra) if extra and shutil.which(program, path=extra) else shutil.which(program)


def available_programs() -> dict[str, str | None]:
    return {p: find_program(p) for p in PROGRAMS}


class BlastJob:
    """One BLAST run. ``start()`` launches it; ``wait()`` returns the hits.

    Give either ``db`` (a local database or, with ``remote=True``, an NCBI
    database name) or ``subject_fasta`` (sequences to search directly, no
    database needed).
    """

    def __init__(self, program: str, query_fasta: str, *, db: str | None = None, subject_fasta: str | None = None,
                 remote: bool = False, evalue: float = 1e-5, max_target_seqs: int = 50, threads: int = 1,
                 genetic_code: int | None = None, extra_args: Sequence[str] = ()):
        if program not in PROGRAMS:
            raise BlastError(f"unknown BLAST program {program!r}")
        if (db is None) == (subject_fasta is None):
            raise BlastError("give exactly one of db or subject_fasta")
        if remote and subject_fasta is not None:
            raise BlastError("remote searches need an NCBI database name, not subject sequences")
        exe = find_program(program)
        if exe is None:
            raise BlastError(f"{program} not found. Install BLAST+ (conda install -c bioconda blast) or set BLAST_PATH.")
        self._tmp = tempfile.TemporaryDirectory(prefix="artemis-blast-")
        tmp = Path(self._tmp.name)
        (tmp / "query.fa").write_text(query_fasta)
        args = [exe, "-query", str(tmp / "query.fa"), "-outfmt", OUTFMT, "-evalue", str(evalue), "-out", str(tmp / "hits.tsv")]
        if subject_fasta is not None:
            (tmp / "subject.fa").write_text(subject_fasta)
            args += ["-subject", str(tmp / "subject.fa")]
        else:
            args += ["-db", db]
            args += ["-max_target_seqs", str(max_target_seqs)]
            if remote:
                args.append("-remote")
            elif threads > 1:
                args += ["-num_threads", str(threads)]
        if genetic_code and program in ("blastx", "tblastx"):
            args += ["-query_gencode", str(genetic_code)]
        if genetic_code and program in ("tblastn", "tblastx"):
            args += ["-db_gencode", str(genetic_code)]
        args += list(extra_args)
        self.args = args
        self.program = program
        self._proc: subprocess.Popen | None = None

    def start(self) -> "BlastJob":
        self._proc = subprocess.Popen(self.args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        return self

    def cancel(self) -> None:
        if self._proc and self._proc.poll() is None:
            self._proc.kill()

    def wait(self, timeout: float | None = None) -> list[BlastHit]:
        if self._proc is None:
            self.start()
        try:
            _, err = self._proc.communicate(timeout=timeout)
        except subprocess.TimeoutExpired:
            self.cancel()
            raise BlastError("BLAST timed out")
        try:
            if self._proc.returncode != 0:
                raise BlastError(f"{self.program} failed (exit {self._proc.returncode}): {err.strip()[-2000:]}")
            out = Path(self._tmp.name) / "hits.tsv"
            return parse_tabular(out.read_text()) if out.exists() else []
        finally:
            self._tmp.cleanup()


def run_blast(program: str, query_fasta: str, **kwargs) -> list[BlastHit]:
    timeout = kwargs.pop("timeout", None)
    return BlastJob(program, query_fasta, **kwargs).wait(timeout)


# ---- mapping hits onto the genome ------------------------------------------

def map_position(segments: Sequence[Segment], pos: int) -> int:
    """Map a 1-based position in a spliced sequence (segments in biological
    order) back to a genome coordinate."""
    done = 0
    for s in segments:
        if pos <= done + s.length:
            off = pos - done - 1
            return s.start + off if s.strand >= 0 else s.end - off
        done += s.length
    raise ValueError(f"position {pos} beyond spliced length {done}")


def _mapped_location(segments: Sequence[Segment], a: int, b: int) -> Location:
    """Genome location of spliced positions ``a..b`` (may cross exon joins)."""
    lo, hi = sorted((a, b))
    pieces = []
    done = 0
    for s in segments:
        s_lo, s_hi = done + 1, done + s.length
        x, y = max(lo, s_lo), min(hi, s_hi)
        if x <= y:
            g1, g2 = map_position([s], x - done), map_position([s], y - done)
            strand = s.strand if a <= b else -s.strand
            pieces.append(Segment(min(g1, g2), max(g1, g2), strand))
        done += s.length
    if not pieces:
        raise ValueError(f"positions {a}..{b} outside the query")
    if a > b:  # hit on the reverse strand of the query: reverse biological order
        pieces.reverse()
    return Location(pieces)


def hits_to_features(hits: Iterable[BlastHit], *, side: str = "query", segments: dict[str, Sequence[Segment]] | None = None,
                     key: str = "BLASTN_HIT", program: str = "blast", aa_coords: bool = False) -> list[Feature]:
    """Turn hits into features on the genome.

    ``side`` says which side of the hit lies on the genome: ``"query"`` when
    pieces of the genome were the query, ``"subject"`` when the genome was
    searched with an outside query. ``segments`` maps each genome-side
    sequence id to its genome segments (biological order); ids not in the
    map are taken as genome coordinates directly. ``aa_coords`` multiplies
    positions by three (protein coordinates on a CDS).
    """
    feats = []
    for h in hits:
        if side == "query":
            gid, a, b, other, oa, ob = h.query, h.qstart, h.qend, h.subject, h.sstart, h.send
        else:
            gid, a, b, other, oa, ob = h.subject, h.sstart, h.send, h.query, h.qstart, h.qend
        if aa_coords:
            a, b = (a - 1) * 3 + 1, b * 3
        segs = (segments or {}).get(gid)
        if segs:
            loc = _mapped_location(segs, a, b)
        else:
            loc = Location([Segment(min(a, b), max(a, b), 1 if b >= a else -1)])
        title = h.title if h.title and h.title != "N/A" else other
        quals = [
            ("label", other),
            ("note", f"{program} hit to {title}; {h.pident:.1f}% identity over {h.length}; E={h.evalue:g}; score {h.bitscore:g}; hit {oa}..{ob}"),
            ("blast_score", f"{h.bitscore:g}"),
            ("score", f"{h.pident:.1f}"),
            ("colour", "6"),
        ]
        feats.append(Feature(key, loc, quals))
    return feats
