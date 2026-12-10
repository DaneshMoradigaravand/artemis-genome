"""ACT, the Artemis Comparison Tool: two or more genomes, one above the
other, with the matches between neighbours drawn as red (same strand) and
blue (inverted) bands shaded by percent identity."""

from __future__ import annotations

import os

from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QAction, QColor, QPainter, QPen, QPolygonF
from PySide6.QtWidgets import (
    QApplication, QCheckBox, QDialog, QDialogButtonBox, QFileDialog, QFormLayout, QHBoxLayout, QHeaderView,
    QInputDialog, QLabel, QLineEdit, QMainWindow, QMenu, QMessageBox, QProgressDialog, QPushButton, QSlider,
    QSplitter, QTableWidget, QTableWidgetItem, QToolButton, QVBoxLayout, QWidget,
)

from ..comparison import ComparisonError, Match, orient, parse, write
from ..entry import EntryGroup
from ..io import ParseError, load
from .document import Document
from .feature_display import FeatureDisplay

N_SHADES = 16


def _shades(rgb_full):
    out = []
    for i in range(N_SHADES):
        v = 255 - int(256 * i / N_SHADES)
        r, g, b = rgb_full
        out.append(QColor(255 if r else v, 255 if g else v, 255 if b else v))
    return out


RED = _shades((1, 0, 0))
BLUE = _shades((0, 0, 1))


class GenomePanel(QWidget):
    """One genome in ACT: a title bar and an Artemis feature display."""

    def __init__(self, doc: Document, index: int, parent=None):
        super().__init__(parent)
        self.doc = doc
        self.display = FeatureDisplay(doc)
        self.canvas = self.display.canvas
        title = QLabel(f"<b>{index + 1}. {doc.title}</b>  ({doc.length:,} bp)")
        self.info = QLabel()
        self.info.setStyleSheet("QLabel { background: #ffffd0; padding: 1px 4px; }")
        self.info.setTextInteractionFlags(Qt.TextSelectableByMouse)
        edit = QToolButton(text="Edit in Artemis")
        edit.setAutoRaise(True)
        edit.clicked.connect(self.open_in_artemis)
        head = QHBoxLayout()
        head.setContentsMargins(4, 0, 4, 0)
        head.addWidget(title)
        head.addStretch(1)
        head.addWidget(edit)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(1)
        lay.addLayout(head)
        lay.addWidget(self.info)
        lay.addWidget(self.display, 1)
        doc.selectionChanged.connect(lambda: self.info.setText(doc.selection_text()))
        self.canvas.editRequested.connect(self._edit)
        self.info.setText(doc.selection_text())

    def _edit(self, feature):
        from .dialogs import FeatureEditor

        ed = FeatureEditor(self.doc, feature, self)
        ed.show()

    def open_in_artemis(self):
        from .main_window import MainWindow

        w = MainWindow()
        w.set_group(self.doc.group)
        w.show()
        self._artemis = w
        return w


class ComparisonView(QWidget):
    """The band between two genomes showing their matches."""

    matchesSelected = Signal(list)

    def __init__(self, top: GenomePanel, bottom: GenomePanel, matches: list[Match], parent=None):
        super().__init__(parent)
        self.top, self.bottom = top, bottom
        self.matches = sorted(matches, key=lambda m: m.score)
        self.selected: list[Match] = []
        self.min_score = 0
        self.max_score = max((m.score for m in matches), default=0)
        self.min_pid, self.max_pid = 0.0, 100.0
        self.same_colour = False
        self.ignore_self = False
        self.locked = False
        self.setMinimumHeight(60)
        self.setMouseTracking(True)
        self._polys: list[tuple[QPolygonF, Match]] = []
        for p in (top, bottom):
            p.canvas.viewChanged.connect(self.update)
            p.doc.selectionChanged.connect(self.update)
        top.canvas.viewChanged.connect(lambda: self._follow(top, bottom))
        bottom.canvas.viewChanged.connect(lambda: self._follow(bottom, top))
        self._last = {id(top): (top.canvas.start, top.canvas.bpp), id(bottom): (bottom.canvas.start, bottom.canvas.bpp)}
        self._following = False

    # ---- Lock Sequences --------------------------------------------------------
    def _follow(self, src: GenomePanel, dst: GenomePanel):
        old = self._last.get(id(src))
        self._last[id(src)] = (src.canvas.start, src.canvas.bpp)
        if not self.locked or self._following or old is None:
            return
        self._following = True
        try:
            d_start = src.canvas.start - old[0]
            scale = src.canvas.bpp / old[1] if old[1] else 1
            c = dst.canvas
            if abs(scale - 1) > 1e-9:
                mid = c.start + c.visible_bases() / 2
                c.bpp = c.bpp * scale
                c.set_view(mid - c.visible_bases() / 2)
            else:
                c.set_view(c.start + d_start * (dst.canvas.bpp / src.canvas.bpp))
            self._last[id(dst)] = (c.start, c.bpp)
        finally:
            self._following = False

    # ---- filtering ---------------------------------------------------------------
    def is_visible(self, m: Match) -> bool:
        if self.ignore_self and m.name1 and m.name1 == m.name2 and m.lo1 == m.lo2 and m.hi1 == m.hi2:
            return False
        if not (self.min_score <= m.score <= self.max_score):
            return False
        if m.pid >= 0 and not (self.min_pid <= m.pid <= self.max_pid):
            return False
        return True

    def visible_matches(self) -> list[Match]:
        return [m for m in self.matches if self.is_visible(m)]

    def _highlighted(self) -> set[int]:
        out = {id(m) for m in self.selected}
        for doc, first in ((self.top.doc, True), (self.bottom.doc, False)):
            if doc.selected:
                for f in doc.selected:
                    for m in self.matches:
                        lo, hi = (m.lo1, m.hi1) if first else (m.lo2, m.hi2)
                        if lo <= f.end and hi >= f.start and self.is_visible(m):
                            out.add(id(m))
        return out

    # ---- painting --------------------------------------------------------------
    def _shape(self, m: Match) -> QPolygonF | None:
        tc, bc = self.top.canvas, self.bottom.canvas
        w = self.width()
        t0, t1 = tc.x_of(m.lo1), tc.x_of(m.hi1 + 1)
        if not m.is_reverse:
            b0, b1 = bc.x_of(m.lo2), bc.x_of(m.hi2 + 1)
        else:
            b0, b1 = bc.x_of(m.hi2 + 1), bc.x_of(m.lo2)
        if max(t0, t1, b0, b1) < 0 or min(t0, t1, b0, b1) > w:
            return None
        h = self.height()
        return QPolygonF([QPointF(t0, 0), QPointF(b0, h), QPointF(b1, h), QPointF(t1, 0)])

    def paintEvent(self, _):
        p = QPainter(self)
        p.fillRect(self.rect(), Qt.white)
        self._polys = []
        hi = self._highlighted()
        span = max(1e-9, self.max_pid - self.min_pid)
        for m in self.matches:  # low scores first so strong matches are on top
            if not self.is_visible(m):
                continue
            poly = self._shape(m)
            if poly is None:
                continue
            if id(m) in hi:
                colour = QColor("yellow")
            else:
                shades = BLUE if (m.is_reverse and not self.same_colour) else RED
                idx = N_SHADES - 1 if m.pid < 0 else int(max(0, min(N_SHADES - 1, N_SHADES * 0.999 * (m.pid - self.min_pid) / span)))
                colour = shades[idx]
            p.setBrush(colour)
            narrow = abs(poly[3].x() - poly[0].x()) < 5
            p.setPen(QPen(colour if narrow else QColor("black"), 0.6))
            p.drawPolygon(poly)
            self._polys.append((poly, m))
        p.setPen(QColor("#444"))
        n = len(self._polys)
        p.drawText(QRectF(4, 0, self.width() - 8, 14), Qt.AlignRight,
                   f"{n:,} matches shown (score ≥ {self.min_score}{', locked' if self.locked else ''})")
        p.end()

    # ---- mouse ----------------------------------------------------------------
    def match_at(self, pos) -> Match | None:
        for poly, m in reversed(self._polys):
            if poly.containsPoint(QPointF(pos), Qt.OddEvenFill):
                return m
        return None

    def mouseMoveEvent(self, e):
        m = self.match_at(e.position())
        if m:
            self.setToolTip(self.describe(m))
        else:
            self.setToolTip("")

    @staticmethod
    def describe(m: Match) -> str:
        pid = f"{m.pid:.1f}% identity" if m.pid >= 0 else "identity unknown"
        return (f"{'reverse' if m.is_reverse else 'forward'} match, score {m.score}, {pid}\n"
                f"top {m.start1:,}..{m.end1:,}   bottom {m.start2:,}..{m.end2:,}  ({m.length:,} bp)")

    def mousePressEvent(self, e):
        if e.button() != Qt.LeftButton:
            return
        m = self.match_at(e.position())
        if m is None:
            if not (e.modifiers() & Qt.ShiftModifier):
                self.select_matches([])
            return
        if e.modifiers() & Qt.ShiftModifier:
            sel = [x for x in self.selected if x is not m] if m in self.selected else self.selected + [m]
        else:
            sel = [m]
        self.select_matches(sel)

    def mouseDoubleClickEvent(self, e):
        m = self.match_at(e.position())
        if m is not None:
            self.select_matches([m])
            self.align(m)

    def select_matches(self, matches: list[Match]) -> None:
        """Selecting matches selects the matched bases in both genomes."""
        self.selected = list(matches)
        if matches:
            self.top.doc.select_range(min(m.lo1 for m in matches), max(m.hi1 for m in matches))
            self.bottom.doc.select_range(min(m.lo2 for m in matches), max(m.hi2 for m in matches),
                                         -1 if all(m.is_reverse for m in matches) else 1)
            note = self.describe(matches[0]).replace("\n", "  ") if len(matches) == 1 else f"{len(matches)} matches selected"
            self.top.doc.set_selection_note(note)
            self.bottom.doc.set_selection_note(note)
        self.matchesSelected.emit(self.selected)
        self.update()

    def align(self, m: Match) -> None:
        """Centre both genomes on a match (ACT's double-click)."""
        was = self.locked
        self.locked = False
        self.top.canvas.centre_on(m.lo1, m.hi1)
        self.bottom.canvas.centre_on(m.lo2, m.hi2)
        self._last[id(self.top)] = (self.top.canvas.start, self.top.canvas.bpp)
        self._last[id(self.bottom)] = (self.bottom.canvas.start, self.bottom.canvas.bpp)
        self.locked = was

    def contextMenuEvent(self, e):
        m = QMenu(self)
        hit = self.match_at(e.position())
        if hit is not None:
            m.addAction("Align on this match", lambda: (self.select_matches([hit]), self.align(hit)))
        m.addAction("View Selected Matches…", self.view_selected)
        m.addAction("Save Comparison File…", self.save_dialog)
        m.addSeparator()
        m.addAction("Set Score Cutoffs…", self.ask_score_cutoffs)
        m.addAction("Set Percent ID Cutoffs…", self.ask_pid_cutoffs)
        for attr, label in (("locked", "Lock Sequences"), ("same_colour", "Colour reverse && forward matches the same"),
                            ("ignore_self", "Ignore Self Matches")):
            a = QAction(label, m, checkable=True, checked=getattr(self, attr))
            a.toggled.connect(lambda on, at=attr: (setattr(self, at, on), self.update()))
            m.addAction(a)
        m.exec(e.globalPos())

    # ---- dialogs ---------------------------------------------------------------
    def ask_score_cutoffs(self):
        top = max((m.score for m in self.matches), default=0)
        lo, ok = QInputDialog.getInt(self, "Score cutoffs", "Minimum score:", self.min_score, 0, max(0, top))
        if not ok:
            return
        hi, ok = QInputDialog.getInt(self, "Score cutoffs", "Maximum score:", self.max_score, lo, max(lo, top))
        if ok:
            self.set_score_cutoffs(lo, hi)

    def set_score_cutoffs(self, lo: int, hi: int | None = None):
        self.min_score = lo
        if hi is not None:
            self.max_score = hi
        self.scoreChanged()
        self.update()

    def scoreChanged(self):
        pass  # replaced by the ActWindow to keep its slider in step

    def ask_pid_cutoffs(self):
        lo, ok = QInputDialog.getDouble(self, "Percent ID cutoffs", "Minimum % identity:", self.min_pid, 0, 100, 1)
        if not ok:
            return
        hi, ok = QInputDialog.getDouble(self, "Percent ID cutoffs", "Maximum % identity:", self.max_pid, lo, 100, 1)
        if ok:
            self.min_pid, self.max_pid = lo, hi
            self.update()

    def view_selected(self) -> QDialog:
        rows = self.selected or self.visible_matches()
        dlg = QDialog(self)
        dlg.setWindowTitle(f"{'Selected' if self.selected else 'Visible'} matches ({len(rows)})")
        cols = ("Score", "% ID", "Top start", "Top end", "Bottom start", "Bottom end", "Length", "Strand")
        t = QTableWidget(len(rows), len(cols), dlg)
        t.setHorizontalHeaderLabels(cols)
        rows = sorted(rows, key=lambda m: -m.score)
        for i, m in enumerate(rows):
            for j, v in enumerate((m.score, f"{m.pid:.1f}", m.start1, m.end1, m.start2, m.end2, m.length, "reverse" if m.is_reverse else "forward")):
                it = QTableWidgetItem(str(v))
                it.setFlags(it.flags() & ~Qt.ItemIsEditable)
                t.setItem(i, j, it)
        t.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        t.cellDoubleClicked.connect(lambda r, _c: (self.select_matches([rows[r]]), self.align(rows[r])))
        lay = QVBoxLayout(dlg)
        lay.addWidget(QLabel("Double-click a match to align the genomes on it."))
        lay.addWidget(t)
        dlg.table = t
        dlg.resize(760, 380)
        dlg.show()
        return dlg

    def save_dialog(self, path: str | None = None):
        if path is None:
            path, _ = QFileDialog.getSaveFileName(self, "Save comparison file", "comparison.crunch", "Crunch (*.crunch);;All files (*)")
            if not path:
                return None
        write(self.matches, path)
        return path


class ActWindow(QMainWindow):
    """ACT main window: genomes interleaved with comparison bands."""

    def __init__(self, groups: list[EntryGroup], comparisons: list[list[Match]], parent=None):
        super().__init__(parent)
        if len(groups) < 2 or len(comparisons) != len(groups) - 1:
            raise ValueError("ACT needs n genomes and n-1 comparisons")
        self.setWindowTitle("ACT: " + " vs ".join(g.default_entry.name for g in groups))
        self.docs = [Document(g, self) for g in groups]
        self.panels = [GenomePanel(d, i) for i, d in enumerate(self.docs)]
        self.views: list[ComparisonView] = []
        split = QSplitter(Qt.Vertical)
        for i, panel in enumerate(self.panels):
            split.addWidget(panel)
            if i < len(comparisons):
                matches, swapped = orient(comparisons[i], self.docs[i].length, self.docs[i + 1].length,
                                          self.docs[i].title, self.docs[i + 1].title)
                view = ComparisonView(panel, self.panels[i + 1], matches)
                view.swapped = swapped
                holder = QWidget()
                row = QHBoxLayout(holder)
                row.setContentsMargins(0, 0, 0, 0)
                row.setSpacing(2)
                row.addWidget(view, 1)
                slider = QSlider(Qt.Vertical)
                slider.setRange(0, max(1, view.max_score))
                slider.setToolTip("Minimum score: drag up to hide weaker matches")
                slider.valueChanged.connect(lambda v, vw=view: vw.set_score_cutoffs(v))
                view.scoreChanged = lambda vw=view, s=slider: (s.blockSignals(True), s.setValue(vw.min_score), s.blockSignals(False))
                row.addWidget(slider)
                view.slider = slider
                split.addWidget(holder)
                self.views.append(view)
        for p in self.panels:
            p.canvas.lane_h = 13
            p.canvas._set_frames(False)
        sizes = []
        for i in range(len(self.panels)):
            sizes.append(150)
            if i < len(self.views):
                sizes.append(260)
        split.setSizes(sizes)
        self.splitter = split
        self.setCentralWidget(split)
        self._build_menus()
        self.resize(1300, min(1000, 170 * len(groups) + 280 * len(self.views) + 60))
        self.statusBar().showMessage("Click a match to select it in both genomes, double-click to line them up. Right-click for options.")

    def showEvent(self, e):
        super().showEvent(e)
        for p in self.panels:
            p.canvas.show_all()

    def _build_menus(self):
        mb = self.menuBar()
        m = mb.addMenu("&File")
        m.addAction("Open another comparison…", lambda: open_act_dialog(self))
        for i, p in enumerate(self.panels):
            m.addAction(f"Edit {i + 1}. {p.doc.title} in Artemis", p.open_in_artemis)
        for i, v in enumerate(self.views):
            m.addAction(f"Save comparison {i + 1} file…", v.save_dialog)
        m.addAction("Save As Image (png)…", self.save_image)
        m.addSeparator()
        m.addAction("Close", self.close)
        m = mb.addMenu("&View")
        m.addAction("Zoom all to whole sequences", lambda: [p.canvas.show_all() for p in self.panels])
        a = QAction("Show frame lines", self, checkable=True, checked=False)
        a.toggled.connect(lambda on: [p.canvas._set_frames(on) for p in self.panels])
        m.addAction(a)
        a = QAction("Lock sequences", self, checkable=True, checked=False)
        a.toggled.connect(lambda on: [setattr(v, "locked", on) or v.update() for v in self.views])
        m.addAction(a)
        self.a_lock = a
        m = mb.addMenu("&Comparison")
        for i, v in enumerate(self.views):
            sub = m.addMenu(f"{i + 1}. {self.docs[i].title} vs {self.docs[i + 1].title}")
            sub.addAction("View Selected Matches…", v.view_selected)
            sub.addAction("Set Score Cutoffs…", v.ask_score_cutoffs)
            sub.addAction("Set Percent ID Cutoffs…", v.ask_pid_cutoffs)

    def save_image(self, path: str | None = None):
        if path is None:
            path, _ = QFileDialog.getSaveFileName(self, "Save image", "act.png", "PNG (*.png)")
            if not path:
                return None
        self.centralWidget().grab().save(path)
        return path


class ActDialog(QDialog):
    """Pick sequences and comparison files (ACT's opening dialog)."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("ACT: open a comparison")
        self.form = QFormLayout(self)
        self.rows: list[QLineEdit] = []
        self.blast = QCheckBox("If a comparison file is left empty, make it with BLAST (blastn, BLAST+ needed)")
        self._add("Sequence file 1:", True)
        self._add("Comparison file 1 v 2:", False)
        self._add("Sequence file 2:", True)
        more = QPushButton("More files")
        more.clicked.connect(lambda: (self._add(f"Comparison file {len(self.rows) // 2} v {len(self.rows) // 2 + 1}:", False),
                                      self._add(f"Sequence file {len(self.rows) // 2 + 1}:", True)))
        self.form.addRow(self.blast)
        box = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        box.addButton(more, QDialogButtonBox.ActionRole)
        box.accepted.connect(self.accept)
        box.rejected.connect(self.reject)
        self.form.addRow(box)

    def _add(self, label: str, is_seq: bool):
        edit = QLineEdit()
        btn = QPushButton("Browse…")
        flt = ("Sequence files (*.embl *.gbk *.gb *.genbank *.fa *.fasta *.fna *.seq *.dna *.gz);;All files (*)" if is_seq
               else "Comparison files (*.crunch *.blast *.tsv *.m8 *.tab *.txt *.out);;All files (*)")
        btn.clicked.connect(lambda: edit.setText(QFileDialog.getOpenFileName(self, label, "", flt)[0] or edit.text()))
        row = QHBoxLayout()
        row.addWidget(edit, 1)
        row.addWidget(btn)
        self.form.insertRow(len(self.rows), label, row)
        self.rows.append(edit)

    def paths(self) -> list[str]:
        return [e.text().strip() for e in self.rows]


def blast_comparison(group1: EntryGroup, group2: EntryGroup, program: str = "blastn") -> list[Match]:
    """Make a comparison by BLASTing genome 1 against genome 2 (-subject)."""
    from ..blast import run_blast
    from ..comparison import from_blast_hits

    q = f">{group1.default_entry.name or 'seq1'}\n{group1.sequence}\n"
    s = f">{group2.default_entry.name or 'seq2'}\n{group2.sequence}\n"
    return from_blast_hits(run_blast(program, q, subject_fasta=s, evalue=1e-5))


def build_act(paths: list[str], use_blast: bool = False, parent=None) -> ActWindow:
    """Open ``seq1 comparison1 seq2 [comparison2 seq3 ...]`` as an ACT window."""
    if len(paths) < 3 or len(paths) % 2 == 0:
        raise ValueError("give sequence, comparison, sequence [, comparison, sequence ...]")
    groups = [EntryGroup([load(p)]) for p in paths[0::2]]
    for p, g in zip(paths[0::2], groups):
        if g.sequence is None:
            raise ValueError(f"{p} has no sequence")
    comps = []
    for i, p in enumerate(paths[1::2]):
        if p:
            comps.append(parse(p))
        elif use_blast:
            comps.append(blast_comparison(groups[i], groups[i + 1]))
        else:
            comps.append([])
    return ActWindow(groups, comps, parent)


def open_act_dialog(parent=None) -> ActWindow | None:
    dlg = ActDialog(parent)
    if dlg.exec() != QDialog.Accepted:
        return None
    paths = dlg.paths()
    if not all(paths[0::2]):
        QMessageBox.warning(parent, "ACT", "Choose a sequence file for every genome.")
        return None
    QApplication.setOverrideCursor(Qt.WaitCursor)
    try:
        w = build_act(paths, dlg.blast.isChecked(), None)
    except (OSError, ParseError, ComparisonError, ValueError, RuntimeError) as e:
        QApplication.restoreOverrideCursor()
        QMessageBox.critical(parent, "ACT", str(e))
        return None
    QApplication.restoreOverrideCursor()
    w.show()
    if parent is not None:
        parent._act_windows = getattr(parent, "_act_windows", []) + [w]
    return w
