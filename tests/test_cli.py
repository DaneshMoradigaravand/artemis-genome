from artemis_genome.cli import main


def test_info(data, capsys):
    assert main(["info", str(data / "c1215.embl")]) == 0
    out = capsys.readouterr().out
    assert "SPBC1215" in out and "CDS" in out


def test_convert_and_translate(tmp_path, data, capsys):
    out = tmp_path / "x.gff3"
    assert main(["convert", str(data / "c1215.embl"), str(out)]) == 0
    assert out.read_text().startswith("##gff-version 3")
    assert main(["translate", str(out)]) == 0
    assert capsys.readouterr().out.count(">") == 2


def test_orfs_gc_stops(data, capsys):
    assert main(["orfs", str(data / "c1215.embl"), "-m", "600"]) == 0
    assert "\tCDS\t" in capsys.readouterr().out
    assert main(["gc", str(data / "c1215.embl"), "-w", "500", "-s", "500"]) == 0
    assert capsys.readouterr().out.count("\n") > 10
    assert main(["stops", str(data / "c1215.embl")]) == 0
    assert "+1" in capsys.readouterr().out


def test_coverage_cli(data, capsys):
    assert main(["coverage", str(data / "MAL_8h.bam"), "MAL1:100000-100999", "-b", "10"]) == 0
    lines = capsys.readouterr().out.strip().splitlines()
    assert len(lines) == 11 and lines[1].startswith("MAL1\t100000\t100099\t")


def test_blast_cli(data, tmp_path, capsys):
    import shutil

    import pytest

    if shutil.which("tblastn") is None:
        pytest.skip("BLAST+ not installed")
    import artemis_genome as art

    e = art.load(data / "c1215.embl")
    q = tmp_path / "q.fa"
    q.write_text(">p\n" + e.get("SPBC1215.01").translate() + "\n")
    assert main(["blast", str(data / "c1215.embl"), str(q)]) == 0
    assert "\tBLASTCDS\t" in capsys.readouterr().out


def test_comparison_parsing(data, tmp_path):
    from artemis_genome.comparison import Match, orient, parse, write

    ms = parse(data / "af063097_v_b132222.crunch")
    assert len(ms) == 199 and ms[0].score == 76 and ms[0].pid == 50.0 and (ms[0].start1, ms[0].end2) == (207, 434)
    blast = tmp_path / "x.tsv"
    blast.write_text("q\ts\t90.0\t100\t10\t0\t1\t100\t200\t101\t1e-20\t150\n")
    (b,) = parse(blast)
    assert b.is_reverse and b.score == 150 and b.pid == 90.0
    o, swapped = orient([Match(5000, 5100, 10, 20, 1, 1)], 100, 10000)
    assert swapped and o[0].start1 == 10
    write(ms[:3], tmp_path / "o.crunch")
    assert parse(tmp_path / "o.crunch") == ms[:3]
