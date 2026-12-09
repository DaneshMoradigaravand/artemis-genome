import artemis_genome as art
from artemis_genome.layout import segment_lanes


def test_feature_qualifiers_and_colour():
    f = art.Feature("CDS", "1..9", [("gene", "abc"), ("colour", "2"), ("pseudo", None)])
    assert f.label == "abc" and f.colour == (255, 0, 0)
    f.qualifiers.set("colour", "10 20 30")
    assert f.colour == (10, 20, 30)
    f.qualifiers.add("note", "a")
    f.qualifiers.add("note", "b")
    assert f.qualifiers.get_all("note") == ["a", "b"]
    f.qualifiers.set("note", "c")
    assert f.qualifiers.get_all("note") == ["c"]
    assert f.qualifiers.names() == ["gene", "colour", "pseudo", "note"]


def test_entry_sorting_find_and_base_edits():
    e = art.Entry("t", sequence="a" * 100)
    b = e.add(art.Feature("gene", "50..60", [("gene", "b")]))
    a = e.add(art.Feature("gene", "10..20", [("gene", "a")]))
    assert e.features == [a, b]
    assert e.find(start=1, end=30) == [a]
    assert e.find(qualifier="gene", value="B") == [b]
    e.insert_bases(30, "ccc")
    assert (a.start, b.start, b.end, e.length) == (10, 53, 63, 103)
    e.delete_bases(30, 32)
    assert (b.start, e.length) == (50, 100)


def test_lanes_follow_reading_frame():
    seq_len = 100
    f = art.Feature("CDS", "join(4..9,20..31)")  # 6 bases then phase 0
    lanes = [lane for _, lane in segment_lanes(f, seq_len)]
    assert lanes == ["+1", "+2"]
    r = art.Feature("CDS", "complement(91..99)")
    assert segment_lanes(r, seq_len)[0][1] == "-2"  # (100 - 99) % 3 == 1
    assert segment_lanes(art.Feature("gene", "complement(1..5)"), seq_len)[0][1] == "rev"


def test_entry_group(data):
    g = art.load_group(data / "c1215.embl", data / "c1215.genbank")
    assert len(g.entries) == 2 and g.length == 6490
    assert len(g.features) == 23 + 25
