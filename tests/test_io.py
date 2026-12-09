import io

import pytest

import artemis_genome as art
from artemis_genome.io import detect_format, embl, genbank, gff3

FILES = ["c1215.embl", "c1215.genbank", "SeaOtter_chrMT.gbk.gz", "test.gff.gz"]
PARSERS = {"embl": embl, "genbank": genbank, "gff3": gff3}


def test_detect():
    assert detect_format("ID   X; ;") == "embl"
    assert detect_format("LOCUS  X") == "genbank"
    assert detect_format("##gff-version 3") == "gff3"
    assert detect_format(">x\nacgt") == "fasta"
    assert detect_format("acgtacgt") == "raw"


def test_embl_reading(data):
    e = art.load(data / "c1215.embl")
    assert e.name == "SPBC1215" and e.length == 6490 and len(e.features) == 23
    cds = e.find(key="CDS")
    assert [c.label for c in cds] == ["SPBC1215.01", "SPBC1215.02c"]
    assert cds[1].location.strand == -1 and len(cds[1].location.segments) == 8
    for c in cds:
        prot = c.translate()
        assert prot.startswith("M") and "*" not in prot


def test_genbank_matches_embl(data):
    a = art.load(data / "c1215.embl")
    b = art.load(data / "c1215.genbank")
    assert str(a.sequence) == str(b.sequence)
    assert [c.translate() for c in a.find(key="CDS")] == [c.translate() for c in b.find(key="CDS")]
    t = b.find(key="CDS")[0].qualifiers.get("translation")
    assert b.find(key="CDS")[0].translate() == t


def test_mito_code_from_transl_table(data):
    e = art.load(data / "SeaOtter_chrMT.gbk.gz")
    assert e.translation_table == 2 and e.header["topology"] == "circular"
    assert all("*" not in f.translate() for f in e.find(key="CDS"))


def test_gff_merges_exons_and_translations_match(data):
    e = art.load(data / "test.gff.gz")
    assert e.name == "Pf3D7_02_v3" and e.length == 164487
    e.translation_table = 1
    peps = {f.qualifiers.get("Derives_from"): f.qualifiers.get("translation") for f in e.find(key="polypeptide")}
    cds = [f for f in e.find(key="CDS") if f.qualifiers.get("Parent") in peps]
    assert len(cds) > 20
    assert any(len(f.location.segments) > 1 for f in cds)
    for f in cds:
        assert f.translate() == peps[f.qualifiers.get("Parent")]


@pytest.mark.parametrize("name", FILES)
@pytest.mark.parametrize("fmt", ["embl", "genbank", "gff3"])
def test_round_trip(data, name, fmt):
    e = art.load(data / name)
    buf = io.StringIO()
    art.write(e, buf, fmt)
    buf.seek(0)
    e2 = list(PARSERS[fmt].parse(buf))[0]
    assert str(e2.sequence) == str(e.sequence)
    assert [f.key for f in e2.features] == [f.key for f in e.features]
    assert [str(f.location) for f in e2.features] == [str(f.location) for f in e.features]
    strip = lambda f: [q for q in f.qualifiers if q[0] != "ID"]  # GFF may add IDs
    assert [strip(f) for f in e2.features] == [strip(f) for f in e.features]


def test_write_by_extension_and_gzip(tmp_path, data):
    e = art.load(data / "c1215.embl")
    for ext in ("gbk", "gff3", "fasta", "embl.gz"):
        p = tmp_path / f"out.{ext}"
        art.write(e, p)
        e2 = art.load(p)
        assert str(e2.sequence) == str(e.sequence)


def test_long_qualifier_wrapping_round_trips():
    f = art.Feature("misc_feature", "1..10", [("note", "x" * 150 + " short words " + "y" * 70), ("db_xref", "PMID:1,PMID:2," * 10)])
    e = art.Entry("t", [f], "a" * 10)
    buf = io.StringIO()
    art.write(e, buf, "embl")
    buf.seek(0)
    g = list(embl.parse(buf))[0].features[0]
    assert list(g.qualifiers) == list(f.qualifiers)
