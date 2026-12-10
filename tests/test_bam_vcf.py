from pathlib import Path

import pytest

from artemis_genome.bam import BamFile, reg2bins
from artemis_genome.vcf import VcfFile


def test_bam_header_and_index(data):
    with BamFile(data / "MAL_8h.bam") as b:
        assert b.references[0] == ("MAL1", 643292)
        assert b.index is not None
        reads = list(b.fetch("MAL1"))
        assert len(reads) == 2497
        assert all(r.start <= r2.start for r, r2 in zip(reads, reads[1:]))
        r = reads[0]
        assert r.end >= r.start and r.cigar_string != "*" and len(r.seq) > 0


def test_bam_region_matches_unindexed(data, tmp_path):
    noidx = tmp_path / "copy.bam"
    noidx.write_bytes((data / "MAL_8h.bam").read_bytes())
    with BamFile(data / "MAL_8h.bam") as a, BamFile(noidx) as b:
        assert b.index is None
        for s, e in [(1, 50_000), (100_000, 150_000), (640_000, 643_292)]:
            assert [(r.name, r.start, r.end) for r in a.fetch("MAL1", s, e)] == [(r.name, r.start, r.end) for r in b.fetch("MAL1", s, e)]


def test_bam_matches_pysam_if_available(data):
    pysam = pytest.importorskip("pysam")
    ps = pysam.AlignmentFile(str(data / "MAL_8h.bam"))
    with BamFile(data / "MAL_8h.bam") as b:
        mine = [(r.name, r.start, r.end, r.cigar_string, r.seq, r.flag) for r in b.fetch("MAL1", 100_000, 120_000)]
        theirs = [(r.query_name, r.reference_start + 1, r.reference_end, r.cigarstring, r.query_sequence, r.flag)
                  for r in ps.fetch("MAL1", 99_999, 120_000)]
        assert mine == theirs


def test_coverage(data):
    with BamFile(data / "MAL_8h.bam") as b:
        per_base = b.coverage("MAL1", 100_000, 100_999)
        assert len(per_base) == 1000 and max(per_base) > 0
        binned = b.coverage("MAL1", 100_000, 100_999, bins=10)
        assert len(binned) == 10
        assert abs(sum(binned) * 100 - sum(per_base)) < 1e-6
    with pytest.raises(KeyError):
        BamFile(data / "MAL_8h.bam").coverage("nope", 1, 10)


def test_reg2bins():
    assert reg2bins(0, 1) == [0, 1, 9, 73, 585, 4681]


def test_vcf(data):
    v = VcfFile(data / "test.vcf.gz")
    assert len(v) == 2014 and v.chromosomes == ["test"] and len(v.samples) == 1
    first = v.fetch("test", 11_000, 12_000)
    assert [(x.pos, x.ref, x.alts) for x in first] == [(11203, "C", ("T",))]
    assert first[0].kind == "snp" and first[0].genotype_class(0) == "hom_alt"
    assert first[0].info["DP"] == "66"
    kinds = {x.kind for x in v}
    assert {"snp", "insertion", "deletion"} <= kinds


def test_vcf_plain_text(tmp_path):
    p = tmp_path / "x.vcf"
    p.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n"
                 "c1\t10\t.\tA\tG,T\t.\tq10\t.\tGT\t0/1\t./.\n")
    v = VcfFile(p)
    x = v.fetch("c1")[0]
    assert x.qual is None and not x.is_pass and x.genotype_class(0) == "het" and x.genotype_class(1) == "missing"


def test_tags_pileup_and_snp_columns(tmp_path):
    import sys
    sys.path.insert(0, str(Path(__file__).parent))
    from bamwriter import snp_dataset
    from artemis_genome.bam import BamFile, pileup, variant_columns

    path = tmp_path / "snp.bam"
    genome, alt = snp_dataset(path)
    bam = BamFile(path)
    assert bam.read_groups == ["lib1", "lib2"]
    reads = list(bam.fetch("chr", 1, 2000))
    ins = next(r for r in reads if r.name == "ins")
    assert ins.read_group == "lib1" and ins.tag("NM") == 0 and ins.insertions() == [(319, "TT")]
    dl = next(r for r in reads if r.name == "del")
    assert dl.deletions() == [(420, 422)] and dl.base_quality(400) == 30
    counts = pileup(reads, genome, 990, 1010)
    cols = variant_columns(counts, genome, 0.2)
    assert [(p, a) for p, _, a, _, _ in cols] == [(1000, alt)]
    assert 0.7 < cols[0][4] < 0.9
    assert pileup([dl], genome, 420, 422) == {420: {"-": 1}, 421: {"-": 1}, 422: {"-": 1}}
