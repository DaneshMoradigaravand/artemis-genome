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


def test_selection_extraction(window, tmp_path):
    from artemis_genome.sequence import reverse_complement, translate

    d = window.doc
    seq = d.sequence
    cds = d.group.default_entry.get("SPBC1215.02c")
    d.select([cds])
    (name, bases), = d.selection_records("bases")
    assert bases == cds.bases() and "SPBC1215.02c" in name
    assert d.selection_records("aa")[0][1] == cds.translate()
    (_, up), = d.selection_records(flank=(10, 0))  # reverse-strand CDS: upstream is to the right
    assert up == seq.sub(cds.end + 1, cds.end + 10, -1)
    d.select_range(101, 130, -1)
    (_, rc), = d.selection_records()
    assert rc == reverse_complement(seq.sub(101, 130))
    assert d.selection_records(strand=1)[0][1] == seq.sub(101, 130)
    assert d.selection_records("aa")[0][1] == translate(rc, d.translation_table)
    assert window.copy_selection("bases") == rc
    from PySide6.QtWidgets import QApplication
    assert QApplication.clipboard().text() == rc
    out = window.write_selection("aa", str(tmp_path / "x.faa"))
    assert open(out).read().startswith(">")


def test_drag_selects_bases_over_features(window, qtbot):
    from PySide6.QtCore import QPoint, Qt

    c = window.detail.canvas
    c.set_view(100, 1 / 10)  # 'source' covers the whole forward line here
    y = c.lane_rect("fwd").center().y()
    qtbot.mousePress(c, Qt.LeftButton, pos=QPoint(20, y))
    qtbot.mouseMove(c, QPoint(200, y))
    qtbot.mouseRelease(c, Qt.LeftButton, pos=QPoint(200, y))
    d = window.doc
    assert d.selected_range is not None and not d.selected
    a, b = d.selected_range
    assert b - a > 10 and d.selected_strand == 1
    y = c.lane_rect("rev").center().y()
    qtbot.mousePress(c, Qt.LeftButton, pos=QPoint(20, y))
    qtbot.mouseMove(c, QPoint(120, y))
    qtbot.mouseRelease(c, Qt.LeftButton, pos=QPoint(120, y))
    assert d.selected_strand == -1
    # a click without dragging still selects the feature under the pointer
    qtbot.mouseClick(c, Qt.LeftButton, pos=QPoint(50, window.detail.canvas.lane_rect("fwd").center().y()))
    assert d.selected and d.selected[0].key in ("source", "misc_feature", "tRNA", "rRNA")


def test_sequence_viewer(window, qtbot):
    from artemis_genome.gui.dialogs import SequenceViewer

    d = window.doc
    d.select([d.group.default_entry.get("SPBC1215.01")])
    v = SequenceViewer(d, "aa", window)
    qtbot.addWidget(v)
    assert v.text.toPlainText().startswith(">SPBC1215.01") and "aa" in v.info.text()
    v.bases.setChecked(True)
    assert "GC" in v.info.text()


def test_app_icon_and_smoke(monkeypatch, capsys, data):
    from artemis_genome.gui.main_window import app_icon

    assert not app_icon().isNull()
    from artemis_genome.cli import main

    import os
    import tempfile

    with tempfile.TemporaryDirectory() as d:
        monkeypatch.setenv("XDG_DATA_HOME", d)
        assert main(["install-desktop"]) == 0
        assert os.path.exists(os.path.join(d, "applications", "artemis-genome.desktop"))
        assert os.path.exists(os.path.join(d, "icons/hicolor/scalable/apps/artemis-genome.svg"))


def _at(c, base, lane):
    from PySide6.QtCore import QPoint

    return QPoint(int(c.x_of(base) + 2), c.lane_rect(lane).center().y())


def test_click_frame_line_selects_codon(window, qtbot):
    from PySide6.QtCore import Qt

    c, d = window.detail.canvas, window.doc
    c.set_view(100, 1 / 10)
    qtbot.mouseClick(c, Qt.LeftButton, pos=_at(c, 120, "+1"))
    assert d.selected_range == (118, 120) and d.selected_strand == 1
    assert "codon" in window.selection_info.text()
    qtbot.mouseClick(c, Qt.LeftButton, pos=_at(c, 120, "-1"))
    assert d.selected_range == (119, 121) and d.selected_strand == -1  # (n - 121) % 3 == 0
    assert "complement(119..121)" in window.selection_info.text()
    qtbot.mouseClick(c, Qt.LeftButton, Qt.ShiftModifier, pos=_at(c, 130, "-1"))
    assert d.selected_range == (119, 130)
    qtbot.mouseClick(c, Qt.LeftButton, pos=_at(c, 120, "fwd"))
    assert d.selected_range == (120, 120)


def test_option_click_in_cds_shows_amino_acid_position(window, qtbot):
    from PySide6.QtCore import Qt

    c, d = window.detail.canvas, window.doc
    c.set_view(1490, 1 / 10)
    f = d.group.default_entry.get("SPBC1215.01")
    for mod in (Qt.AltModifier, Qt.MetaModifier, Qt.ControlModifier):
        qtbot.mouseClick(c, Qt.LeftButton, mod, pos=_at(c, 1511, "+1"))
        assert d.selected_range == (1510, 1512) and not d.selected
        assert f"codon 4 ({f.translate()[3]})" in window.selection_info.text()
        assert "SPBC1215.01" in window.statusBar().currentMessage()
    assert "codon 4" in c.hover_text(c.x_of(1511) + 2, c.lane_rect("+1").center().y())


def test_click_exon_selects_segment(window, qtbot):
    from PySide6.QtCore import Qt
    from artemis_genome.layout import segment_lanes

    c, d = window.detail.canvas, window.doc
    f = d.group.default_entry.get("SPBC1215.01")
    lane = segment_lanes(f, d.length, True)[1][1]
    c.set_view(1990, 1 / 10)
    qtbot.mouseClick(c, Qt.LeftButton, pos=_at(c, 2000, lane))
    assert d.selected == [f] and d.selected_segments[id(f)] == {1}
    assert "exon no. 2" in window.selection_info.text()
    c.grab()
    # dragging the end of a selected exon moves it (Artemis direct edit)
    c.set_view(2440, 1 / 10)
    qtbot.mousePress(c, Qt.LeftButton, pos=_at(c, 2456, lane))
    qtbot.mouseMove(c, _at(c, 2450, lane))
    qtbot.mouseRelease(c, Qt.LeftButton, pos=_at(c, 2450, lane))
    assert f.location.segments[1].end == 2450 and d.modified


def test_z_zooms_and_option_double_click_orf(window, qtbot):
    from PySide6.QtCore import Qt

    c, d = window.detail.canvas, window.doc
    d.select_range(3000, 3600)
    c.setFocus()
    qtbot.keyClick(c, Qt.Key_Z)
    assert c.start <= 3000 and c.end >= 3600 and c.end - c.start < 1000
    c.set_view(100, 1 / 10)
    qtbot.mouseDClick(c, Qt.LeftButton, Qt.AltModifier, pos=_at(c, 140, "+2"))
    a, b = d.selected_range
    assert a <= 140 <= b and (b - a + 1) % 3 == 0 and d.selected_strand == 1


def test_source_and_entry_visibility(window):
    d = window.doc
    assert not any(f.key == "source" for f in d.features_in(1, 100))
    window.a_source.trigger()
    assert any(f.key == "source" for f in d.features_in(1, 100))
    box = next(iter(window._entry_boxes.values()))
    box.setChecked(False)
    assert d.features_in(1, d.length) == []
