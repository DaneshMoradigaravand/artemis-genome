import shutil

import pytest

import artemis_genome as art
from artemis_genome.blast import BlastHit, hits_to_features, map_position, parse_tabular, run_blast
from artemis_genome.location import Segment

has_blast = pytest.mark.skipif(shutil.which("tblastn") is None, reason="BLAST+ not installed")


def test_parse_tabular(data):
    hits = parse_tabular(data / "blast_test_results.blast")
    assert len(hits) == 46 and hits[0].pident == 86.667 and hits[0].subject_strand == 1
    assert hits[1].subject_strand == -1


def test_mapping_through_splices():
    segs = [Segment(31, 40, -1), Segment(11, 20, -1)]  # complement(join(11..20,31..40))
    assert map_position(segs, 1) == 40 and map_position(segs, 10) == 31 and map_position(segs, 11) == 20
    h = BlastHit("q", "s", 100.0, 10, 0, 0, 6, 15, 1, 10, 1e-10, 50.0)
    f = hits_to_features([h], side="query", segments={"q": segs})[0]
    assert str(f.location) == "complement(join(16..20,31..35))"
    f = hits_to_features([h], side="query", segments={"q": segs}, aa_coords=True)[0]  # aa 6..15 -> nt 16..45
    assert str(f.location) == "complement(11..15)"  # spliced 16..20, clipped to the 20-base query


@has_blast
def test_tblastn_finds_cds_in_genome(data):
    e = art.load(data / "c1215.embl")
    cds = e.get("SPBC1215.01")
    hits = run_blast("tblastn", ">p\n" + cds.translate() + "\n", subject_fasta=f">{e.name}\n{e.sequence}\n")
    feats = hits_to_features(hits, side="subject")
    assert any(f.start >= 1501 and f.end <= 2456 and f.strand == 1 for f in feats)


@has_blast
def test_blastn_region_maps_back(data):
    e = art.load(data / "c1215.embl")
    q = ">region\n" + e.sequence.sub(3001, 3500) + "\n"
    hits = run_blast("blastn", q, subject_fasta=f">{e.name}\n{e.sequence}\n")
    f = hits_to_features(hits[:1], side="query", segments={"region": [Segment(3001, 3500, 1)]})[0]
    assert (f.start, f.end) == (3001, 3500)
