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


def test_course_goto_and_navigator(window):
    from artemis_genome.gui.dialogs import GotoFeaturePositionDialog

    d = window.doc
    f = d.group.default_entry.get("SPBC1215.02c")  # reverse strand, 8 exons
    d.select([f])
    window._goto_feature_end(True)
    c = window.detail.canvas
    assert c.start <= f.end <= c.end
    dlg = GotoFeaturePositionDialog(d, f, True, window)
    lo, hi = dlg.goto(1)
    assert (lo, hi) == (f.end - 2, f.end) and d.selected_strand == -1
    assert "codon 1 (M)" in d.selection_text()
    dlg = GotoFeaturePositionDialog(d, f, False, window)
    assert dlg.goto(34) == (5389, 5389)  # first base of exon 2 (reverse strand)

    nav = Navigator(d, window)
    nav.mode_key.setChecked(True)
    nav.key.setCurrentText("tRNA")
    nav.go()
    assert d.selected[0].key == "tRNA"
    nav.mode_name.setChecked(True)
    nav.name.setText("SPBC1215.0")
    nav.go()
    nav.go()
    assert d.selected[0].label == "SPBC1215.02c" and "2 of 2" in nav.status.text()
    nav.mode_qual.setChecked(True)
    nav.qual.setText("splice donor")
    nav.go()
    assert d.selected[0].key == "misc_feature"
    prot = f.translate()
    nav.mode_aa.setChecked(True)
    nav.aa.setText(prot[10] + "X" + prot[12:16])
    nav.go()
    assert d.selected_strand == -1 and "frame" in nav.status.text()
    nav.mode_pattern.setChecked(True)
    nav.pattern.setText("gtacgnn")
    nav.go()
    assert d.selected_range and d.selected_range[1] - d.selected_range[0] == 6


def test_course_views_and_plots(window, qtbot):
    from artemis_genome.gui.plots import coiled_coil_plot, scale_plot, KYTE_DOOLITTLE

    d = window.doc
    f = d.group.default_entry.get("SPBC1215.01")
    d.select([f])
    v = window.view_selection_embl()
    assert v.edit.toPlainText().startswith("FT   CDS             join(1501..1760,1844..2456)")
    dlg = window.feature_plots()
    assert len(dlg.plots) == 3 and all(p.points for p in dlg.plots[:2])
    dlg.grab()
    assert scale_plot("IIIIIII", KYTE_DOOLITTLE) == [(4, 4.5)]
    cc = coiled_coil_plot("LKELEKRLEELEKKLKELEKRLEELEKKLKELEK")  # leucine zipper-like
    assert cc and max(v for _, v in cc) > 0.9
    assert coiled_coil_plot("P" * 40)[0][1] < 0.01
    window.zoom_to_selection()
    assert window.detail.canvas.start <= f.start and window.detail.canvas.end >= f.end
    for kind in ("gc_frame", "gc_skew"):
        window._graph_actions[kind].trigger()
        assert not window.graphs.plots[kind].isHidden()
    window.graphs.plots["gc_frame"].set_window(240)
    window.graphs.grab()
    assert d.plot("gc_frame", 240) and len(d.plot("gc_frame", 240)[0][1]) == 3


def test_course_entries_subsequence_and_save(window, tmp_path, data):
    import artemis_genome as art

    d = window.doc
    e2 = window.new_entry()
    assert len(d.group.entries) == 2 and e2.name == "no name"
    tr = [f for f in d.group.features if f.key == "tRNA"]
    d.select(tr)
    window.copy_features_to(e2)
    assert len(e2.features) == 1 and len(d.group.default_entry.get_all if False else d.group.entries[0].features) > 1
    d.select([d.group.entries[0].get("SPBC1215.01")])
    window.copy_features_to(e2, move=True)
    assert len(e2.features) == 2 and d.group.entries[0].get("SPBC1215.01") is None
    window.set_default_entry(e2)
    assert d.group.default_entry is e2
    path = window.save_entry_as(e2, str(tmp_path / "ssa.tab"))
    assert path and len(art.io.read(path)[0].features) == 2

    d.select_range(1400, 2600)
    w = window.subsequence_window()
    sub = w.doc
    assert sub.length == 1201 and [e.name for e in sub.group.entries] == ["no name", "no name"]
    g = next(f for f in sub.group.features if f.label == "SPBC1215.01")
    assert str(g.location) == "join(102..361,445..1057)"
    assert g.translate() == d.group.entries[1].get("SPBC1215.01").translate()
    # copy annotation into the sequence entry and save as EMBL (course exercise 4)
    seq_entry, feat_entry = sub.group.entries
    sub.copy_features_to(list(feat_entry.features), seq_entry)
    out = w.save_entry_as(seq_entry, str(tmp_path / "spi2.embl"))
    back = art.io.load(out)
    assert back.length == 1201 and len(back.features) == len(feat_entry.features)
    w.close()


def test_blast_alignment_text():
    from artemis_genome.blast import BlastHit, alignment_text, ncbi_blast_url

    h = BlastHit("q", "s", 80.0, 5, 1, 0, 1, 5, 10, 14, 1e-5, 20.0, "gyrA", 4, "MKILV", "MRIL-")
    text = alignment_text(h)
    assert "M+IL " in text and "Positives = 4/5" in text and "Gaps = 1/5" in text
    assert "QUERY=MKILV" in ncbi_blast_url("blastp", "MKILV")


def test_bam_reads_select_snps_and_menu(qtbot, tmp_path):
    import sys
    from pathlib import Path
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtWidgets import QMenu

    sys.path.insert(0, str(Path(__file__).parent))
    from bamwriter import snp_dataset

    genome, alt = snp_dataset(tmp_path / "snp.bam")
    (tmp_path / "chr.fasta").write_text(">chr\n" + genome + "\n")
    w = MainWindow()
    w.confirm_close = False
    qtbot.addWidget(w)
    w.open_path(str(tmp_path / "chr.fasta"))
    w.resize(1200, 900)
    w.show()
    assert w.add_track(str(tmp_path / "snp.bam"))
    t = w.tracks.tracks[0]
    t.setMinimumHeight(500)
    c, d = w.detail.canvas, w.doc
    c.set_view(980, 1 / 10)  # base level: reads drawn as letters
    t.area.resize(c.width(), 500)
    t.area.grab()
    assert t.variant_columns(980, 1100)[0][:3] == (1000, genome[999], alt)
    # click a read: it is selected and described on the selection line
    y, rh, r = t._layout[0]
    x = c.x_of(max(r.start, 981)) + 3
    qtbot.mouseClick(t.area, Qt.LeftButton, pos=QPoint(int(x), int(y + rh / 2)))
    assert t.selected_reads == [r]
    assert d.selected_range == (r.start, r.end)
    info = w.selection_info.text()
    assert f"Read {r.name}" in info and "MAPQ" in info and "CIGAR 50M" in info and "strand" in info
    # shift-click adds a second read
    y2, rh2, r2 = t._layout[1]
    qtbot.mouseClick(t.area, Qt.LeftButton, Qt.ShiftModifier, pos=QPoint(int(c.x_of(max(r2.start, 981)) + 3), int(y2 + rh2 / 2)))
    assert len(t.selected_reads) == 2 and "2 reads selected" in w.selection_info.text()
    # the Artemis right-click menu
    m = QMenu()
    t.context_menu(m, x, y)
    labels = [a.text() for a in m.actions()]
    for item in ("Views", "Colour By", "Show", "Analyse", "Read Groups…", "Filter Reads…", "Read Coverage Threshold…", "List Reads…"):
        assert item in labels
    show = next(a.menu() for a in m.actions() if a.text() == "Show")
    snp = next(a for a in show.actions() if a.text() == "SNP marks")
    snp.trigger()
    assert not t.show_snps
    for view in t.VIEWS:
        t.set_view(view)
        for cb in t.COLOUR_BY:
            t.colour_by = cb
            t.area.grab()
    t.set_view("stack")
    c.set_view(1, 2)
    t.show_orientation = True
    t.area.grab()
    # filters and read groups
    n_all = len(t._reads)
    dlg = t.filter_dialog()
    dlg.mapq.setValue(30)
    dlg.ok()
    t.area.grab()
    assert all(r.mapq >= 30 for r in t._reads) and len(t._reads) < n_all
    t.min_mapq = 0
    rg = t.read_groups_dialog()
    assert rg.list.count() == 2
    t.hidden_read_groups = {"lib2"}
    t.options_changed()
    t.area.grab()
    assert all(r.read_group == "lib1" for r in t._reads)
    t.hidden_read_groups = set()
    t.options_changed()
    t.area.grab()
    lst = t.list_reads()
    assert lst.table.rowCount() > 10
    lst.table.cellClicked.emit(3, 0)
    assert len(t.selected_reads) == 1
    cols = t.list_variant_columns()
    assert cols.table.rowCount() == 1 and cols.table.item(0, 0).text() == "1000"
    t.coverage_threshold = 5
    t.area.grab()


def test_undo_redo(window):
    d = window.doc
    f = d.group.default_entry.get("SPBC1215.01")
    n0 = len(d.group.features)
    d.delete_features([f])
    assert d.group.default_entry.get("SPBC1215.01") is None
    window.undo()
    g = d.group.default_entry.get("SPBC1215.01")
    assert g is not None and len(d.group.features) == n0 and str(g.location) == "join(1501..1760,1844..2456)"
    window.redo()
    assert d.group.default_entry.get("SPBC1215.01") is None
    window.undo()
    # base insertion is undone too, with the features moved back
    seq0 = str(d.sequence)
    d.insert_bases(100, "acgt")
    assert d.length == len(seq0) + 4 and d.group.default_entry.get("SPBC1215.01").start == 1505
    window.undo()
    assert str(d.sequence) == seq0 and d.group.default_entry.get("SPBC1215.01").start == 1501
    e = window.new_entry()
    assert len(d.group.entries) == 2
    window.undo()
    assert len(d.group.entries) == 1 and len(window._entry_boxes) == 1
    assert not d.can_undo and d.can_redo and not d.undo()


def test_circular_plot(window, tmp_path, data):
    from artemis_genome.gui.circular import TrackManager

    cw = window.circular_plot()
    cw.resize(700, 760)
    cw.canvas.grab()
    c = cw.canvas
    f = next(f for _, f in c._hits if f.key == "CDS")
    path = next(p for p, g in c._hits if g is f)
    from PySide6.QtCore import QPoint, Qt

    pt = path.pointAtPercent(0.25)
    assert c.feature_at(pt) is not None
    assert cw.save_image(str(tmp_path / "c.png")) and (tmp_path / "c.png").stat().st_size > 1000
    assert cw.save_image(str(tmp_path / "c.svg")) and "<svg" in (tmp_path / "c.svg").read_text()
    tm = cw.track_manager()
    assert tm.table.rowCount() == len(c.tracks)
    tm.table.cellWidget(0, 0).setChecked(False)
    tm.apply()
    assert not c.tracks[0].show
    cw.set_circular(False)
    c.grab()
    entries = cw.read_entry_track(str(data / "c1215.embl"))
    assert entries and any(t.entry is entries[0] for t in c.tracks)
    c.grab()


def test_act_with_original_sample_files(qtbot, data, tmp_path):
    from PySide6.QtCore import QPointF
    from artemis_genome.comparison import parse
    from artemis_genome.gui.act import build_act

    w = build_act([str(data / "af063097.embl"), str(data / "af063097_v_b132222.crunch"), str(data / "b132222.embl")])
    qtbot.addWidget(w)
    w.show()
    v = w.views[0]
    assert len(v.matches) == 199 and not v.swapped
    w.grab()
    poly, m = max(v._polys, key=lambda pm: pm[1].score)
    v.select_matches([m])
    top, bottom = w.docs
    assert top.selected_range == (m.lo1, m.hi1) and bottom.selected_range == (m.lo2, m.hi2)
    assert "identity" in w.panels[0].info.text()
    v.align(m)
    v.set_score_cutoffs(1000)
    assert all(x.score >= 1000 for x in v.visible_matches()) and v.slider.value() == 1000
    dlg = v.view_selected()
    assert dlg.table.rowCount() == 1
    out = v.save_dialog(str(tmp_path / "out.crunch"))
    assert len(parse(out)) == 199
    # Lock Sequences: scrolling the top moves the bottom by the same amount
    v.set_score_cutoffs(0)
    for p in w.panels:
        p.canvas.set_view(1, 5)
    v._last = {id(p): (p.canvas.start, p.canvas.bpp) for p in w.panels}
    v.locked = True
    b0 = w.panels[1].canvas.start
    w.panels[0].canvas.set_view(w.panels[0].canvas.start + 500)
    assert abs(w.panels[1].canvas.start - (b0 + 500)) < 2
    # a swapped comparison file is turned round
    swapped = tmp_path / "swapped.crunch"
    swapped.write_text("\n".join(f"{x.score} {x.pid} {x.start2} {x.end2} B132222 {x.start1} {x.end1} AF063097" for x in parse(data / "af063097_v_b132222.crunch")))
    w2 = build_act([str(data / "af063097.embl"), str(swapped), str(data / "b132222.embl")])
    qtbot.addWidget(w2)
    assert w2.views[0].swapped
    art = w.panels[0].open_in_artemis()
    qtbot.addWidget(art)
    art.confirm_close = False
    assert art.doc.length == 33593
