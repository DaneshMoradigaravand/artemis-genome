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
