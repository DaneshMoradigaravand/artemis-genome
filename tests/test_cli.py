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
