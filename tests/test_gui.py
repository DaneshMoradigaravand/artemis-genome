import pytest

pytest.importorskip("PySide6")
pytest.importorskip("pytestqt")

import artemis_genome as art  # noqa: E402
from artemis_genome.gui.dialogs import FeatureEditor, Navigator  # noqa: E402
from artemis_genome.gui.main_window import MainWindow  # noqa: E402


@pytest.fixture
def window(qtbot, data):
    w = MainWindow()
    w.confirm_close = False
    qtbot.addWidget(w)
    w.open_path(str(data / "c1215.embl"))
    w.resize(1200, 800)
    w.show()
    return w


def test_open_and_select_syncs_views(window):
    d = window.doc
    f = d.group.default_entry.get("SPBC1215.02c")
    d.select([f], goto=True)
    c = window.detail.canvas
    assert c.start <= f.start and c.end >= f.end
    assert window.features.table.selectionModel().selectedRows()
    assert "SPBC1215.02c" in window.statusBar().currentMessage()


def test_paint_at_all_zoom_levels(window):
    for disp in (window.overview, window.detail):
        disp.canvas.show_all()
        disp.canvas.grab()
        disp.canvas.set_view(2400, 1 / 12)
        disp.canvas.grab()


def test_editor_applies_changes(window, qtbot, monkeypatch):
    d = window.doc
    f = d.group.default_entry.get("SPBC1215.01")
    ed = FeatureEditor(d, f, window)
    qtbot.addWidget(ed)
    ed.location.setText("join(1501..1760,1844..2456)")
    ed.quals.setPlainText('/gene="newname"\n/note="edited"')
    assert ed.apply()
    assert f.label == "newname" and f.qualifiers.get("note") == "edited" and d.modified
    warnings = []

    class FakeBox:
        @staticmethod
        def warning(*args):
            warnings.append(args)

    monkeypatch.setattr("artemis_genome.gui.dialogs.QMessageBox", FakeBox)
    ed.location.setText("join(1..")
    assert not ed.apply()
    assert warnings


def test_navigator_and_orfs(window, qtbot):
    d = window.doc
    nav = Navigator(d, window)
    qtbot.addWidget(nav)
    nav.mode_pattern.setChecked(True)
    nav.text.setText("gtacgt")
    nav.go()
    assert d.selected_range is not None
    nav.mode_aa.setChecked(True)
    prot = d.group.default_entry.get("SPBC1215.02c").translate()[:8]
    nav.text.setText(prot)
    nav.go()
    a, b = d.selected_range
    assert b - a + 1 == 24


def test_new_feature_and_save(window, tmp_path):
    d = window.doc
    d.select_range(100, 200)
    f = d.new_feature_from_selection("misc_feature")
    assert f in d.group.default_entry.features
    out = tmp_path / "saved.gbk"
    d.save_entry(d.group.default_entry, str(out))
    e = art.load(out)
    assert any(x.location.to_string() == "100..200" for x in e.features)


def test_tracks_paint(window, data):
    from artemis_genome.gui.tracks import BamTrack, VcfTrack

    assert window.add_track(str(data / "MAL_8h.bam"))
    assert window.add_track(str(data / "test.vcf.gz"))
    kinds = [type(t) for t in window.tracks.tracks]
    assert kinds == [BamTrack, VcfTrack]
    c = window.detail.canvas
    for bpp in (1 / 12, 2, 50):
        c.set_view(1, bpp)
        for t in window.tracks.tracks:
            t.grab()
    bam = window.tracks.tracks[0]
    assert bam.reference == "MAL1"  # no name match -> first contig
    window.tracks.remove(bam)
    assert len(window.tracks.tracks) == 1


def test_blast_dialog_prepares_jobs(window, monkeypatch):
    import shutil

    if shutil.which("blastn") is None:
        pytest.skip("BLAST+ not installed")
    from artemis_genome.gui.blast_dialog import BlastDialog, add_hits_entry

    d = window.doc
    d.select([d.group.default_entry.get("SPBC1215.01")])
    dlg = BlastDialog(d, window)
    assert dlg.source == "features"
    dlg.src_paste.setChecked(True)
    dlg.paste.setPlainText(d.group.default_entry.get("SPBC1215.01").translate())
    dlg.program.setCurrentIndex(dlg.program.findData("tblastn"))
    job, info = dlg.prepare()
    hits = job.wait()
    entry = add_hits_entry(d, hits, info)
    assert entry in d.group.entries and any(f.start >= 1501 and f.end <= 2456 for f in entry.features)
