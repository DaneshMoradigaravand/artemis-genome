from artemis_genome import FRAMES, Sequence, get_code, reverse_complement, translate


def test_translate_tables():
    assert translate("atggcctaa") == "MA*"
    assert translate("gtgtggtaa", 11, cds=True) == "MW"
    assert translate("atgtga", 2) == "MW"  # TGA = Trp in vertebrate mito
    assert get_code(4).translate_codon("tga") == "W"


def test_reverse_complement():
    assert reverse_complement("aacgtn") == "nacgtt"


def test_frames_and_stops():
    s = Sequence("ATGAAATAGCCCTAA")
    stops = s.stop_codons(11)
    assert stops["+1"] == [7, 13]
    assert all(pos == sorted(pos) for pos in [v for v in stops.values()])
    # reverse frame stops: reverse complement contains 'tta' etc. Check consistency
    n = len(s)
    for f in FRAMES:
        for pos in s.codon_positions(f, get_code(11).stop_codons):
            codon = s.sub(pos, pos + 2) if f.strand > 0 else s.sub(pos - 2, pos, -1)
            assert codon in get_code(11).stop_codons
            if f.strand > 0:
                assert (pos - 1) % 3 == f.offset
            else:
                assert (n - pos) % 3 == f.offset


def test_orfs_both_strands():
    orf = "atg" + "gct" * 40 + "taa"
    s = Sequence("cc" + orf + "gg" + reverse_complement(orf) + "c")
    found = list(s.orfs(min_length=100))
    assert {(o.strand, o.length) for o in found} >= {(1, 126), (-1, 126)}
    fwd = next(o for o in found if o.strand == 1)
    assert s.sub(fwd.start, fwd.end) == orf
    rev = next(o for o in found if o.strand == -1)
    assert s.sub(rev.start, rev.end, -1) == orf


def test_gc_windows():
    s = Sequence("gggg" * 25 + "aaaa" * 25)
    pts = s.window_plot("gc", window=100, step=100)
    assert pts == [(51, 1.0), (151, 0.0)]
    assert s.gc_content(1, 100) == 1.0
    assert s.window_plot("gc_skew", 10, 10)[0][1] == 1.0


def test_insert_delete():
    s = Sequence("aaaccc")
    s.insert(4, "GG")
    assert str(s) == "aaaggccc"
    assert s.delete(4, 5) == "gg"
