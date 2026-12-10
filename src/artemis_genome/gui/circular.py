"""A DNAPlotter-style circular (or linear) genome map.

Rings ("tracks") of features chosen by key and strand, GC content and GC
skew rings, tick marks with numbers and the name and length in the centre,
as in Artemis's Circular-Plot (DNAPlotter). Click a feature to select it in
the Artemis window; save the picture as PNG or SVG.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from PySide6.QtCore import QPointF, QRectF, QSize, Qt
from PySide6.QtGui import QAction, QColor, QFont, QPainter, QPainterPath, QPen
from PySide6.QtWidgets import (
    QCheckBox, QColorDialog, QComboBox, QDialog, QDialogButtonBox, QDoubleSpinBox, QFileDialog, QHBoxLayout,
    QHeaderView, QInputDialog, QLineEdit, QMainWindow, QMessageBox, QPushButton, QScrollArea, QSpinBox,
    QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget,
)

from ..feature import Feature
from .document import Document


@dataclass
class Track:
    """One ring: features whose key is in ``keys`` (empty = any key except
    source) on ``strand`` (1, -1 or 0 for both)."""

    name: str
    keys: list[str] = field(default_factory=list)
    strand: int = 0
    colour: tuple[int, int, int] | None = None  # None: the feature's own colour
    width: float = 0.06  # fraction of the radius
    show: bool = True
    entry: object | None = None  # limit to one entry (a separate track)
    kind: str = "features"  # 'features', 'gc' or 'gc_skew'
    window: int = 10_000

    def matches(self, f: Feature) -> bool:
        if f.key == "source":
            return False
        if self.entry is not None and f.entry is not self.entry:
            return False
        if self.keys and f.key not in self.keys:
            return False
        if self.strand and (f.strand or 1) != self.strand:
            return False
        return True


def default_tracks() -> list[Track]:
    """DNAPlotter's usual layout: CDS on each strand, RNAs and other
    features, then GC content and GC skew rings."""
    return [
        Track("CDS forward", ["CDS"], 1),
        Track("CDS reverse", ["CDS"], -1),
        Track("RNA genes", ["tRNA", "rRNA", "ncRNA", "tmRNA", "misc_RNA"], 0, (0, 150, 0), 0.04),
        Track("Other features", [], 0, (120, 120, 120), 0.03),  # see _assign_other
        Track("GC content", kind="gc", width=0.10),
        Track("GC skew", kind="gc_skew", width=0.10),
    ]


def nice_tick(length: int, target: int = 12) -> int:
    raw = max(1, length / target)
    mag = 10 ** int(math.floor(math.log10(raw)))
    for m in (1, 2, 5, 10):
        if raw <= m * mag:
            return m * mag
    return 10 * mag


class CircularCanvas(QWidget):
    def __init__(self, doc: Document, parent=None):
        super().__init__(parent)
        self.doc = doc
        self.tracks = default_tracks()
        self._assign_other()
        self.circular = True
        self.show_tick_numbers = True
        self.tick_interval = 0  # 0: automatic
        self.zoom = 1.0
        self.title = doc.title
        self._hits: list[tuple[QPainterPath, Feature]] = []
        self.setMouseTracking(True)
        self.setMinimumSize(500, 500)
        doc.featuresChanged.connect(self.update)
        doc.selectionChanged.connect(self.update)
        doc.sequenceChanged.connect(self.update)

    def _assign_other(self):
        """'Other features' means features no other feature track shows."""
        named = {k for t in self.tracks if t.kind == "features" and t.keys for k in t.keys} | {"gene", "mRNA"}
        for t in self.tracks:
            if t.kind == "features" and not t.keys and t.name.startswith("Other"):
                t.exclude = named
            elif not hasattr(t, "exclude"):
                t.exclude = set()

    def sizeHint(self):
        s = int(700 * self.zoom)
        return QSize(s, s if self.circular else int(s * 0.5))

    def set_zoom(self, z: float):
        self.zoom = max(0.3, min(8.0, z))
        self.setMinimumSize(self.sizeHint())
        self.resize(self.sizeHint())
        self.update()

    # ---- geometry ---------------------------------------------------------------
    def _geometry(self):
        w, h = self.width(), self.height()
        r = min(w, h) / 2 * 0.80
        return QPointF(w / 2, h / 2), r

    def angle_of(self, base: float) -> float:
        """Degrees clockwise from 12 o'clock."""
        return 360.0 * (base - 1) / max(1, self.doc.length)

    def _xy(self, centre: QPointF, r: float, base: float) -> QPointF:
        a = math.radians(self.angle_of(base) - 90)
        return QPointF(centre.x() + r * math.cos(a), centre.y() + r * math.sin(a))

    def _arc(self, centre, r_in, r_out, start, end) -> QPainterPath:
        path = QPainterPath()
        a0 = -(self.angle_of(start) - 90)
        span = -max(360.0 * (end - start + 1) / max(1, self.doc.length), 0.15)
        outer = QRectF(centre.x() - r_out, centre.y() - r_out, 2 * r_out, 2 * r_out)
        inner = QRectF(centre.x() - r_in, centre.y() - r_in, 2 * r_in, 2 * r_in)
        path.arcMoveTo(outer, a0)
        path.arcTo(outer, a0, span)
        path.arcTo(inner, a0 + span, -span)
        path.closeSubpath()
        return path

    def _linear_rect(self, top, height, start, end) -> QPainterPath:
        w = self.width() - 60
        x0 = 30 + w * (start - 1) / max(1, self.doc.length)
        x1 = 30 + w * end / max(1, self.doc.length)
        path = QPainterPath()
        path.addRect(QRectF(x0, top, max(0.8, x1 - x0), height))
        return path

    # ---- painting ------------------------------------------------------------
    def paintEvent(self, _):
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        p.fillRect(self.rect(), Qt.white)
        self.paint(p)
        p.end()

    def paint(self, p: QPainter) -> None:
        self._hits = []
        if self.doc.length == 0:
            return
        if self.circular:
            self._paint_circular(p)
        else:
            self._paint_linear(p)

    def _track_features(self, t: Track) -> list[Feature]:
        ex = getattr(t, "exclude", set())
        return [f for e in self.doc.group.entries if id(e) not in self.doc.hidden_entries
                for f in e.features if t.matches(f) and f.key not in ex]

    def _colour(self, t: Track, f: Feature) -> QColor:
        if f in self.doc.selected:
            return QColor("#ffd400")
        c = t.colour or f.colour
        if c == (255, 255, 255):
            c = (150, 150, 150)
        return QColor(*c)

    def _plot_values(self, t: Track, n_points: int):
        """Window plot over the whole (circular) sequence: the ends are
        padded with the bases from the other end so the ring is complete."""
        from ..sequence import Sequence

        seq = self.doc.sequence
        if seq is None or len(seq) < 20:
            return []
        n = len(seq)
        window = max(10, min(t.window, n // 10))
        step = max(1, n // max(1, n_points))
        window = max(window, step)
        if window % step:
            step = next(d for d in range(step, 0, -1) if window % d == 0)
        half = window // 2
        raw = str(seq)
        padded = Sequence(raw[n - half :] + raw + raw[:half])
        out = []
        for centre, v in padded.window_plot("gc" if t.kind == "gc" else "gc_skew", window, step):
            pos = centre - half
            if 1 <= pos <= n:
                out.append((pos, v))
        return out

    def _paint_circular(self, p: QPainter):
        centre, r = self._geometry()
        n = self.doc.length
        # backbone
        p.setPen(QPen(QColor("black"), 1.5))
        p.drawEllipse(centre, r, r)
        self._paint_ticks(p, centre, r)
        radius = r - 4
        gap = r * 0.01
        for t in self.tracks:
            if not t.show:
                continue
            width = r * t.width
            r_out, r_in = radius, radius - width
            if t.kind == "features":
                p.setPen(QPen(QColor("#dddddd"), 0.5))
                p.setBrush(Qt.NoBrush)
                p.drawEllipse(centre, (r_in + r_out) / 2, (r_in + r_out) / 2)
                for f in self._track_features(t):
                    for s in f.location.segments:
                        path = self._arc(centre, r_in, r_out, s.start, s.end)
                        p.fillPath(path, self._colour(t, f))
                        self._hits.append((path, f))
            else:
                self._paint_ring_plot(p, t, centre, r_in, r_out)
            radius = r_in - gap
        # title in the centre
        p.setPen(QColor("black"))
        f = QFont()
        f.setPointSizeF(max(8.0, 11 * self.zoom))
        f.setBold(True)
        p.setFont(f)
        rect = QRectF(centre.x() - radius * 0.8, centre.y() - 30 * self.zoom, radius * 1.6, 60 * self.zoom)
        p.drawText(rect, Qt.AlignCenter, f"{self.title}\n{n:,} bp")
        p.setFont(QFont())

    def _paint_ring_plot(self, p, t: Track, centre, r_in, r_out):
        pts = self._plot_values(t, 720)
        if not pts:
            return
        vals = [v for _, v in pts]
        mean = sum(vals) / len(vals)
        dev = max(1e-9, max(abs(v - mean) for v in vals))
        mid = (r_in + r_out) / 2
        half = (r_out - r_in) / 2
        above, below = (QColor(120, 0, 120), QColor(200, 200, 0)) if t.kind == "gc" else (QColor(0, 120, 0), QColor(150, 0, 150))
        for i, (c_pos, v) in enumerate(pts):
            nxt = pts[i + 1][0] if i + 1 < len(pts) else self.doc.length
            r_v = mid + (v - mean) / dev * half
            path = QPainterPath()
            a0 = -(self.angle_of(c_pos) - 90)
            span = -360.0 * (nxt - c_pos) / max(1, self.doc.length)
            lo, hi = sorted((mid, r_v))
            outer = QRectF(centre.x() - hi, centre.y() - hi, 2 * hi, 2 * hi)
            inner = QRectF(centre.x() - lo, centre.y() - lo, 2 * lo, 2 * lo)
            path.arcMoveTo(outer, a0)
            path.arcTo(outer, a0, span)
            path.arcTo(inner, a0 + span, -span)
            path.closeSubpath()
            p.fillPath(path, above if v >= mean else below)

    def _paint_ticks(self, p, centre, r):
        n = self.doc.length
        step = self.tick_interval or nice_tick(n)
        f = QFont()
        f.setPointSizeF(max(6.0, 8 * self.zoom))
        p.setFont(f)
        p.setPen(QPen(QColor("black"), 1))
        pos = 0
        while pos < n:
            base = max(1, pos)
            a = self._xy(centre, r, base)
            b = self._xy(centre, r + 8, base)
            p.drawLine(a, b)
            if self.show_tick_numbers:
                c = self._xy(centre, r + 22 * max(1.0, self.zoom ** 0.5), base)
                label = f"{pos // 1000:,} kb" if step >= 1000 else f"{pos:,}"
                p.drawText(QRectF(c.x() - 40, c.y() - 8, 80, 16), Qt.AlignCenter, label)
            minor = step / 5
            for k in range(1, 5):
                mb = pos + k * minor
                if mb < n:
                    p.drawLine(self._xy(centre, r, mb), self._xy(centre, r + 4, mb))
            pos += step
        p.setFont(QFont())

    def _paint_linear(self, p: QPainter):
        n = self.doc.length
        w = self.width() - 60
        y = 50.0
        p.setPen(QPen(QColor("black"), 1.5))
        p.drawLine(QPointF(30, y), QPointF(30 + w, y))
        step = self.tick_interval or nice_tick(n)
        pos = 0
        f = QFont()
        f.setPointSizeF(max(6.0, 8 * self.zoom))
        p.setFont(f)
        while pos < n:
            x = 30 + w * pos / n
            p.drawLine(QPointF(x, y), QPointF(x, y - 6))
            if self.show_tick_numbers:
                label = f"{pos // 1000:,} kb" if step >= 1000 else f"{pos:,}"
                p.drawText(QRectF(x - 40, y - 24, 80, 14), Qt.AlignCenter, label)
            pos += step
        p.setFont(QFont())
        p.drawText(QRectF(30, 4, w, 16), Qt.AlignLeft, f"{self.title}  {n:,} bp")
        y += 8
        band = max(14.0, 0.5 * self.height() * 0.12)
        for t in self.tracks:
            if not t.show:
                continue
            h = band * t.width / 0.06
            if t.kind == "features":
                for feat in self._track_features(t):
                    for s in feat.location.segments:
                        path = self._linear_rect(y, h, s.start, s.end)
                        p.fillPath(path, self._colour(t, feat))
                        self._hits.append((path, feat))
            else:
                pts = self._plot_values(t, w)
                if pts:
                    vals = [v for _, v in pts]
                    mean = sum(vals) / len(vals)
                    dev = max(1e-9, max(abs(v - mean) for v in vals))
                    mid = y + h / 2
                    for c_pos, v in pts:
                        x = 30 + w * c_pos / n
                        p.setPen(QColor(120, 0, 120) if v >= mean else QColor(200, 200, 0))
                        p.drawLine(QPointF(x, mid), QPointF(x, mid - (v - mean) / dev * h / 2))
            y += h + 4

    # ---- mouse -------------------------------------------------------------------
    def feature_at(self, pos) -> Feature | None:
        for path, f in reversed(self._hits):
            if path.contains(QPointF(pos)):
                return f
        return None

    def mouseMoveEvent(self, e):
        f = self.feature_at(e.position())
        if f is not None:
            self.setToolTip(f"{f.key} {f.label}\n{f.location}\n{f.qualifiers.get('product') or ''}".strip())
        elif self.circular:
            centre, _ = self._geometry()
            d = e.position() - centre
            ang = (math.degrees(math.atan2(d.y(), d.x())) + 90) % 360
            self.setToolTip(f"base {int(ang / 360 * self.doc.length) + 1:,}")
        else:
            self.setToolTip("")

    def mousePressEvent(self, e):
        if e.button() != Qt.LeftButton:
            return
        f = self.feature_at(e.position())
        if f is None:
            return
        if e.modifiers() & Qt.ShiftModifier:
            self.doc.toggle(f)
        else:
            self.doc.select([f], goto=True)

    def render_image(self, path: str, scale: float = 2.0) -> str:
        """Save as PNG/JPEG (by extension) or SVG."""
        if path.lower().endswith(".svg"):
            from PySide6.QtSvg import QSvgGenerator

            gen = QSvgGenerator()
            gen.setFileName(path)
            gen.setSize(self.size())
            gen.setViewBox(QRectF(0, 0, self.width(), self.height()))
            gen.setTitle(self.title)
            p = QPainter(gen)
            p.fillRect(QRectF(0, 0, self.width(), self.height()), Qt.white)
            self.paint(p)
            p.end()
            return path
        from PySide6.QtGui import QImage

        img = QImage(int(self.width() * scale), int(self.height() * scale), QImage.Format_ARGB32)
        img.fill(Qt.white)
        p = QPainter(img)
        p.setRenderHint(QPainter.Antialiasing)
        p.scale(scale, scale)
        self.paint(p)
        p.end()
        img.save(path)
        return path


class TrackManager(QDialog):
    """DNAPlotter's Track Manager: which rings to draw, from what."""

    COLS = ("Show", "Name", "Type", "Feature keys (comma-separated, empty = all)", "Strand", "Colour", "Width %", "Window")

    def __init__(self, canvas: CircularCanvas, parent=None):
        super().__init__(parent)
        self.canvas = canvas
        self.setWindowTitle("Track Manager")
        self.table = QTableWidget(0, len(self.COLS))
        self.table.setHorizontalHeaderLabels(self.COLS)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        for t in canvas.tracks:
            self._add_row(t)
        add = QPushButton("Add feature track")
        add.clicked.connect(lambda: self._add_row(Track("New track", ["CDS"], 0)))
        remove = QPushButton("Remove selected")
        remove.clicked.connect(lambda: [self.table.removeRow(r) for r in sorted({i.row() for i in self.table.selectedIndexes()}, reverse=True)])
        up = QPushButton("Move up")
        up.clicked.connect(lambda: self._move(-1))
        down = QPushButton("Move down")
        down.clicked.connect(lambda: self._move(1))
        row = QHBoxLayout()
        for b in (add, remove, up, down):
            row.addWidget(b)
        row.addStretch(1)
        box = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Apply | QDialogButtonBox.Cancel)
        box.accepted.connect(lambda: (self.apply(), self.accept()))
        box.button(QDialogButtonBox.Apply).clicked.connect(self.apply)
        box.rejected.connect(self.reject)
        lay = QVBoxLayout(self)
        lay.addWidget(self.table)
        lay.addLayout(row)
        lay.addWidget(box)
        self.resize(900, 360)

    def _add_row(self, t: Track):
        r = self.table.rowCount()
        self.table.insertRow(r)
        show = QCheckBox()
        show.setChecked(t.show)
        self.table.setCellWidget(r, 0, show)
        self.table.setItem(r, 1, QTableWidgetItem(t.name))
        kind = QComboBox()
        kind.addItems(["features", "gc", "gc_skew"])
        kind.setCurrentText(t.kind)
        self.table.setCellWidget(r, 2, kind)
        self.table.setItem(r, 3, QTableWidgetItem(", ".join(t.keys)))
        strand = QComboBox()
        strand.addItems(["both", "forward", "reverse"])
        strand.setCurrentIndex({0: 0, 1: 1, -1: 2}[t.strand])
        self.table.setCellWidget(r, 4, strand)
        colour = QPushButton("feature colour" if t.colour is None else "")
        colour.setProperty("rgb", t.colour)
        if t.colour:
            colour.setStyleSheet(f"background: rgb{tuple(t.colour)}")

        def pick(_=False, b=colour):
            c = QColorDialog.getColor(QColor(*(b.property("rgb") or (200, 0, 0))), self)
            if c.isValid():
                b.setProperty("rgb", (c.red(), c.green(), c.blue()))
                b.setText("")
                b.setStyleSheet(f"background: {c.name()}")

        colour.clicked.connect(pick)
        self.table.setCellWidget(r, 5, colour)
        width = QSpinBox()
        width.setRange(1, 40)
        width.setValue(int(round(t.width * 100)))
        self.table.setCellWidget(r, 6, width)
        win = QSpinBox()
        win.setRange(10, 1_000_000)
        win.setValue(t.window)
        self.table.setCellWidget(r, 7, win)
        self.table.item(r, 1).setData(Qt.UserRole, t)

    def _move(self, d: int):
        r = self.table.currentRow()
        if r < 0 or not (0 <= r + d < self.table.rowCount()):
            return
        tracks = self.tracks()
        tracks[r], tracks[r + d] = tracks[r + d], tracks[r]
        self.table.setRowCount(0)
        for t in tracks:
            self._add_row(t)
        self.table.selectRow(r + d)

    def tracks(self) -> list[Track]:
        out = []
        for r in range(self.table.rowCount()):
            old = self.table.item(r, 1).data(Qt.UserRole)
            keys = [k.strip() for k in (self.table.item(r, 3).text() if self.table.item(r, 3) else "").split(",") if k.strip()]
            t = Track(self.table.item(r, 1).text(), keys, {0: 0, 1: 1, 2: -1}[self.table.cellWidget(r, 4).currentIndex()],
                      self.table.cellWidget(r, 5).property("rgb"), self.table.cellWidget(r, 6).value() / 100,
                      self.table.cellWidget(r, 0).isChecked(), getattr(old, "entry", None), self.table.cellWidget(r, 2).currentText(),
                      self.table.cellWidget(r, 7).value())
            out.append(t)
        return out

    def apply(self):
        self.canvas.tracks = self.tracks()
        self.canvas._assign_other()
        self.canvas.update()


class CircularPlotWindow(QMainWindow):
    """Artemis's Circular-Plot (DNAPlotter) window."""

    def __init__(self, doc: Document, parent=None):
        super().__init__(parent)
        self.doc = doc
        self.setWindowTitle(f"Circular plot: {doc.title}")
        self.canvas = CircularCanvas(doc)
        self.scroll = QScrollArea()
        self.scroll.setWidget(self.canvas)
        self.scroll.setWidgetResizable(True)
        self.setCentralWidget(self.scroll)
        mb = self.menuBar()
        m = mb.addMenu("&File")
        m.addAction("Read In Entry on Separate Track…", self.read_entry_track)
        m.addAction("Save As Image (png/jpeg/svg)…", self.save_image)
        m.addSeparator()
        m.addAction("Close", self.close)
        m = mb.addMenu("&View")
        m.addAction("Zoom In", lambda: self._zoom(1.25), "Ctrl+=")
        m.addAction("Zoom Out", lambda: self._zoom(0.8), "Ctrl+-")
        m.addAction("Fit Window", lambda: self._zoom(None))
        m = mb.addMenu("&Graph")
        for kind, label in (("gc", "GC plot"), ("gc_skew", "GC Skew")):
            a = QAction(f"Draw {label}", self, checkable=True, checked=any(t.kind == kind and t.show for t in self.canvas.tracks))
            a.toggled.connect(lambda on, k=kind: self._toggle_plot(k, on))
            m.addAction(a)
        m.addAction("Window size…", self.set_window)
        m = mb.addMenu("&Options")
        m.addAction("Track Manager…", self.track_manager)
        m.addAction("Tick marks…", self.tick_marks)
        a = QAction("Show tick numbers", self, checkable=True, checked=True)
        a.toggled.connect(lambda on: (setattr(self.canvas, "show_tick_numbers", on), self.canvas.update()))
        m.addAction(a)
        self.a_circular = QAction("Display as Circular Plot", self, checkable=True, checked=True)
        self.a_circular.toggled.connect(self.set_circular)
        m.addAction(self.a_circular)
        m.addAction("Title…", self.set_title)
        self.resize(820, 860)

    def _zoom(self, factor):
        if factor is None:
            self.scroll.setWidgetResizable(True)
            self.canvas.zoom = 1.0
            self.canvas.setMinimumSize(500, 300)
        else:
            self.scroll.setWidgetResizable(False)
            self.canvas.set_zoom(self.canvas.zoom * factor)

    def _toggle_plot(self, kind, on):
        for t in self.canvas.tracks:
            if t.kind == kind:
                t.show = on
                break
        else:
            if on:
                self.canvas.tracks.append(Track("GC content" if kind == "gc" else "GC skew", kind=kind, width=0.10))
        self.canvas.update()

    def set_window(self):
        cur = next((t.window for t in self.canvas.tracks if t.kind != "features"), 10_000)
        v, ok = QInputDialog.getInt(self, "Graph window size", "Window size (bases):", cur, 10, 1_000_000)
        if ok:
            for t in self.canvas.tracks:
                if t.kind != "features":
                    t.window = v
            self.canvas.update()

    def set_circular(self, on: bool):
        self.canvas.circular = on
        self.canvas.update()

    def set_title(self):
        t, ok = QInputDialog.getText(self, "Title", "Title:", text=self.canvas.title)
        if ok:
            self.canvas.title = t
            self.canvas.update()

    def tick_marks(self):
        v, ok = QInputDialog.getInt(self, "Tick marks", "Major tick interval in bases (0 = automatic):",
                                    self.canvas.tick_interval, 0, 100_000_000)
        if ok:
            self.canvas.tick_interval = v
            self.canvas.update()

    def track_manager(self) -> TrackManager:
        dlg = TrackManager(self.canvas, self)
        dlg.show()
        return dlg

    def read_entry_track(self, path: str | None = None):
        from ..io import ParseError, read

        if path is None:
            path, _ = QFileDialog.getOpenFileName(self, "Read entry onto a separate track", "",
                                                  "Feature files (*.embl *.gbk *.gb *.gff *.gff3 *.tab *.gz);;All files (*)")
            if not path:
                return None
        try:
            entries = read(path)
        except (OSError, ParseError, ValueError) as e:
            QMessageBox.critical(self, "Could not read entry", str(e))
            return None
        import os

        for e in entries:
            if e.sequence is not None and len(e.sequence) != self.doc.length:
                e.sequence = None
            self.doc.group.add(e)
            t = Track(os.path.basename(path), [], 0, (200, 60, 0), 0.04)
            t.entry = e
            self.canvas.tracks.insert(len([x for x in self.canvas.tracks if x.kind == "features"]), t)
        self.doc.record_undo()
        self.doc.featuresChanged.emit()
        self.canvas._assign_other()
        self.canvas.update()
        return entries

    def save_image(self, path: str | None = None):
        if path is None:
            path, _ = QFileDialog.getSaveFileName(self, "Save image", f"{self.doc.title}_circular.png",
                                                  "PNG (*.png);;JPEG (*.jpg);;SVG (*.svg)")
            if not path:
                return None
        return self.canvas.render_image(path)
