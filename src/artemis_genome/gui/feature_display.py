"""The Artemis-style sequence/feature display.

Nine lanes, top to bottom: forward frames +3 +2 +1, forward DNA, scale,
reverse DNA, reverse frames -1 -2 -3. Stop codons are drawn as black ticks in
the frame lanes, coding features in the frame they are translated in, other
features on the DNA lines. Zoomed in far enough the DNA bases and amino acids
are written out, as in Artemis's lower panel.
"""

from __future__ import annotations

import math

from PySide6.QtCore import QPoint, QRect, QRectF, Qt, Signal
from PySide6.QtGui import QAction, QColor, QFont, QFontMetrics, QPainter, QPen
from PySide6.QtWidgets import QHBoxLayout, QMenu, QScrollBar, QSlider, QVBoxLayout, QWidget

from ..codon import get_code
from ..feature import Feature
from ..layout import LANES, segment_lanes
from ..sequence import complement
from .document import Document, visible_positions

FRAME_BG = {"+1": "#f4f4f4", "+2": "#ececec", "+3": "#f4f4f4", "-1": "#f4f4f4", "-2": "#ececec", "-3": "#f4f4f4"}
DNA_BG = "#dcdcdc"
SELECTION = QColor(255, 255, 0, 110)


class FeatureCanvas(QWidget):
    """Paints the lanes. ``start`` is the first visible base (1-based) and
    ``bpp`` the number of bases per pixel (fractional when zoomed in)."""

    viewChanged = Signal()
    editRequested = Signal(object)  # Feature

    def __init__(self, doc: Document, parent=None):
        super().__init__(parent)
        self.doc = doc
        self.start = 1.0
        self.bpp = 1.0
        self.lane_h = 18
        self.show_frames = True
        self.setMouseTracking(True)
        self.setFocusPolicy(Qt.StrongFocus)
        self.setMinimumHeight(self.lane_h * len(LANES) + 4)
        self.font_ = QFont("Monospace")
        self.font_.setStyleHint(QFont.TypeWriter)
        self.font_.setPointSize(9)
        self._drag_from: int | None = None
        self.max_codon_bpp = 200.0
        self.fit_on_resize = False  # keep the whole sequence in view until the user zooms
        doc.featuresChanged.connect(self.update)
        doc.selectionChanged.connect(self.update)
        doc.optionsChanged.connect(self.update)
        doc.sequenceChanged.connect(self.update)

    # ---- geometry -------------------------------------------------------
    def lanes(self) -> list[str]:
        return list(LANES) if self.show_frames else ["fwd", "scale", "rev"]

    def lane_rect(self, lane: str) -> QRect:
        i = self.lanes().index(lane)
        return QRect(0, 2 + i * self.lane_h, self.width(), self.lane_h)

    def visible_bases(self) -> float:
        return self.width() * self.bpp

    @property
    def end(self) -> int:
        return min(self.doc.length, int(self.start + self.visible_bases()))

    def x_of(self, base: float) -> float:
        return (base - self.start) / self.bpp

    def base_at(self, x: float) -> int:
        return max(1, min(self.doc.length, int(self.start + x * self.bpp)))

    def set_view(self, start: float, bpp: float | None = None) -> None:
        if bpp is not None:
            self.bpp = max(1 / 14, min(bpp, max(1.0, self.doc.length / max(1, self.width()))))
        max_start = max(1.0, self.doc.length - self.visible_bases() + 1)
        self.start = max(1.0, min(start, max_start))
        self.update()
        self.viewChanged.emit()

    def zoom(self, factor: float, around: float | None = None) -> None:
        self.fit_on_resize = False
        around = around if around is not None else self.start + self.visible_bases() / 2
        new_bpp = self.bpp * factor
        frac = (around - self.start) / max(1e-9, self.visible_bases())
        new_bpp = max(1 / 14, min(new_bpp, max(1.0, self.doc.length / max(1, self.width()))))
        self.bpp = new_bpp
        self.set_view(around - frac * self.visible_bases())

    def show_all(self) -> None:
        self.fit_on_resize = True
        self.set_view(1, self.doc.length / max(1, self.width()))

    def centre_on(self, start: int, end: int) -> None:
        self.fit_on_resize = False
        span = end - start + 1
        if span > self.visible_bases() * 0.9:
            self.set_view(start - span * 0.05, span * 1.1 / max(1, self.width()))
        elif start < self.start or end > self.end:
            self.set_view((start + end) / 2 - self.visible_bases() / 2)

    def resizeEvent(self, e):
        super().resizeEvent(e)
        if self.fit_on_resize:
            self.set_view(1, self.doc.length / max(1, self.width()))
        else:
            self.set_view(self.start)

    # ---- painting ---------------------------------------------------------
    def paintEvent(self, _):
        p = QPainter(self)
        p.fillRect(self.rect(), Qt.white)
        if self.doc.length == 0:
            p.drawText(self.rect(), Qt.AlignCenter, "No sequence loaded")
            return
        p.setFont(self.font_)
        start, end = int(self.start), self.end
        char_w = QFontMetrics(self.font_).horizontalAdvance("M")
        show_bases = 1 / self.bpp >= char_w * 0.9
        for lane in self.lanes():
            r = self.lane_rect(lane)
            if lane in FRAME_BG:
                p.fillRect(r, QColor(FRAME_BG[lane]))
            elif lane in ("fwd", "rev"):
                p.fillRect(r.adjusted(0, 3, 0, -3), QColor(DNA_BG))
        self._paint_selection_range(p)
        # Like Artemis, stop codons are hidden when zoomed far out (they would
        # cover the frame lines completely).
        if self.show_frames and self.bpp <= self.max_codon_bpp:
            self._paint_codons(p, start, end)
        self._paint_features(p, start, end, labels=self.doc.show_labels and not show_bases)
        self._paint_scale(p, start, end)
        if show_bases:
            self._paint_bases(p, start, end)
        p.end()

    def _paint_selection_range(self, p: QPainter):
        r = self.doc.selected_range
        if not r:
            return
        x0, x1 = self.x_of(r[0]), self.x_of(r[1] + 1)
        p.fillRect(QRectF(x0, 0, max(1.0, x1 - x0), self.height()), SELECTION)

    def _paint_codons(self, p: QPainter, start: int, end: int):
        tracks = []
        if self.doc.show_stop_codons:
            tracks.append((self.doc.stop_codons(), QColor("black")))
        if self.doc.show_start_codons:
            tracks.append((self.doc.start_codons(), QColor("#d000d0")))
        for codons, colour in tracks:
            p.setPen(QPen(colour, 1))
            for label, positions in codons.items():
                r = self.lane_rect(label)
                seen = set()
                for pos in visible_positions(positions, start - 3, end + 3):
                    lo = pos if label.startswith("+") else pos - 2
                    x = int(self.x_of(lo))
                    w = max(1, int(3 / self.bpp))
                    if w == 1:
                        if x in seen:
                            continue
                        seen.add(x)
                        p.drawLine(x, r.top() + 2, x, r.bottom() - 2)
                    else:
                        p.fillRect(QRect(x, r.top() + 2, w, r.height() - 4), colour)

    def _paint_features(self, p: QPainter, start: int, end: int, labels: bool = True):
        n = self.doc.length
        fm = QFontMetrics(self.font_)
        selected = set(map(id, self.doc.selected))
        for f in self.doc.features_in(start, end):
            colour = QColor(*f.colour)
            is_sel = id(f) in selected
            prev = None
            for seg, lane in segment_lanes(f, n, self.show_frames):
                if lane not in self.lanes():
                    lane = "fwd" if seg.strand >= 0 else "rev"
                r = self.lane_rect(lane)
                x0 = self.x_of(seg.start)
                x1 = self.x_of(seg.end + 1)
                box = QRectF(x0, r.top() + 2, max(1.0, x1 - x0), r.height() - 4)
                if box.right() < 0 or box.left() > self.width():
                    prev = (box, r)
                    continue
                p.fillRect(box, colour)
                p.setPen(QPen(QColor("black"), 3 if is_sel else 1))
                p.drawRect(box)
                if prev is not None:  # connect exons
                    pb, pr = prev
                    a = QPoint(int(pb.right() if seg.strand >= 0 else pb.left()), pr.center().y())
                    b = QPoint(int(box.left() if seg.strand >= 0 else box.right()), r.center().y())
                    mid = QPoint((a.x() + b.x()) // 2, min(pr.top(), r.top()) + 1)
                    p.setPen(QPen(QColor("black"), 1))
                    p.drawLine(a, mid)
                    p.drawLine(mid, b)
                prev = (box, r)
                if labels and box.width() > fm.horizontalAdvance(f.label) + 4:
                    p.setPen(QColor("black"))
                    p.drawText(box.adjusted(2, 0, 0, 0), Qt.AlignVCenter | Qt.AlignLeft, f.label)
            if is_sel:
                for seg, lane in segment_lanes(f, n, self.show_frames):
                    if lane not in self.lanes():
                        lane = "fwd" if seg.strand >= 0 else "rev"
                    r = self.lane_rect(lane)
                    x0, x1 = self.x_of(seg.start), self.x_of(seg.end + 1)
                    p.fillRect(QRectF(x0, r.top(), max(1.0, x1 - x0), r.height()), SELECTION)

    def _paint_scale(self, p: QPainter, start: int, end: int):
        r = self.lane_rect("scale")
        span = max(1.0, self.visible_bases())
        raw = span / max(1, self.width() / 90)
        mag = 10 ** int(math.floor(math.log10(raw))) if raw >= 1 else 1
        step = next(m * mag for m in (1, 2, 5, 10) if m * mag >= raw)
        step = max(1, int(step))
        p.setPen(QColor("black"))
        first = ((start - 1) // step + 1) * step
        for pos in range(first, end + 1, step):
            x = int(self.x_of(pos))
            p.drawLine(x, r.top() + 2, x, r.top() + 6)
            p.drawText(x + 2, r.bottom() - 2, f"{pos:,}")

    def _paint_bases(self, p: QPainter, start: int, end: int):
        seq = self.doc.sequence
        s = seq.sub(start, end)
        w = 1 / self.bpp
        code = get_code(self.doc.translation_table)
        fwd, rev = self.lane_rect("fwd"), self.lane_rect("rev")
        p.setPen(QColor("black"))
        comp = complement(s)
        for i, (b, c) in enumerate(zip(s, comp)):
            x = self.x_of(start + i)
            p.drawText(QRectF(x, fwd.top(), w, fwd.height()), Qt.AlignCenter, b)
            p.drawText(QRectF(x, rev.top(), w, rev.height()), Qt.AlignCenter, c)
        if not self.show_frames:
            return
        n = self.doc.length
        full = str(seq)
        for frame in range(3):
            r = self.lane_rect(f"+{frame + 1}")
            first = start + ((frame - (start - 1)) % 3)
            for pos in range(first, end - 1, 3):
                aa = code.translate_codon(full[pos - 1 : pos + 2])
                p.drawText(QRectF(self.x_of(pos), r.top(), 3 * w, r.height()), Qt.AlignCenter, aa)
            r = self.lane_rect(f"-{frame + 1}")
            # reverse frame k: codons whose first base (highest coord) satisfies (n - pos) % 3 == k
            hi = end - ((end - (n - frame)) % 3)
            for pos in range(hi, start + 1, -3):
                if pos > n or pos - 2 < 1:
                    continue
                cod = complement(full[pos - 3 : pos])[::-1]
                aa = code.translate_codon(cod)
                p.drawText(QRectF(self.x_of(pos - 2), r.top(), 3 * w, r.height()), Qt.AlignCenter, aa)

    # ---- interaction ------------------------------------------------------
    def feature_at(self, pos: QPoint) -> Feature | None:
        base = self.base_at(pos.x())
        tol = max(1, int(2 * self.bpp))
        hits = []
        for f in self.doc.features_in(base - tol, base + tol):
            for seg, lane in segment_lanes(f, self.doc.length, self.show_frames):
                if lane not in self.lanes():
                    lane = "fwd" if seg.strand >= 0 else "rev"
                if self.lane_rect(lane).contains(pos) and seg.start - tol <= base <= seg.end + tol:
                    hits.append(f)
        return min(hits, key=lambda f: f.length) if hits else None

    def _lane_strand(self, y: float) -> int:
        """-1 when the pointer is on the reverse DNA line or a reverse frame lane."""
        for lane in ("rev", "-1", "-2", "-3"):
            if lane in self.lanes() and self.lane_rect(lane).top() <= y <= self.lane_rect(lane).bottom():
                return -1
        return 1

    def mousePressEvent(self, e):
        # A press only records where it started: dragging selects bases (even
        # across a feature such as 'source'), a click without dragging selects
        # the feature under the pointer.
        if e.button() != Qt.LeftButton:
            return
        pos = e.position()
        self._press = (pos.x(), pos.y(), self.feature_at(pos.toPoint()), e.modifiers())
        self._drag_from = self.base_at(pos.x())
        self._dragging = False

    def mouseMoveEvent(self, e):
        press = getattr(self, "_press", None)
        if press is not None and e.buttons() & Qt.LeftButton:
            if not self._dragging and abs(e.position().x() - press[0]) >= 4:
                self._dragging = True
            if self._dragging:
                self.doc.select_range(self._drag_from, self.base_at(e.position().x()), self._lane_strand(press[1]))
        else:
            f = self.feature_at(e.position().toPoint())
            base = self.base_at(e.position().x())
            self.setToolTip(f"{f.key} {f.label}\n{f.location}" if f else f"base {base:,}")

    def mouseReleaseEvent(self, e):
        press = getattr(self, "_press", None)
        self._press = None
        if press is None or e.button() != Qt.LeftButton or self._dragging:
            self._dragging = False
            return
        _, y, f, mods = press
        if f is not None:
            if mods & Qt.ShiftModifier:
                self.doc.toggle(f)
            else:
                self.doc.select([f])
        elif not (mods & Qt.ShiftModifier):
            base = self.base_at(e.position().x())
            if self._lane_strand(y) < 0 or self.lane_rect("fwd").top() <= y <= self.lane_rect("fwd").bottom():
                self.doc.select_range(base, base, self._lane_strand(y))
            else:
                self.doc.clear_selection()

    def mouseDoubleClickEvent(self, e):
        f = self.feature_at(e.position().toPoint())
        if f is not None:
            self.editRequested.emit(f)

    def wheelEvent(self, e):
        delta = e.angleDelta().y() or e.angleDelta().x()
        if e.modifiers() & Qt.ControlModifier:
            self.zoom(0.8 if delta > 0 else 1.25, self.base_at(e.position().x()))
        else:
            self.set_view(self.start - delta / 120 * self.visible_bases() / 10)

    def keyPressEvent(self, e):
        k = e.key()
        if k == Qt.Key_Left:
            self.set_view(self.start - self.visible_bases() / 10)
        elif k == Qt.Key_Right:
            self.set_view(self.start + self.visible_bases() / 10)
        elif k in (Qt.Key_Plus, Qt.Key_Equal):
            self.zoom(0.5)
        elif k == Qt.Key_Minus:
            self.zoom(2)
        else:
            super().keyPressEvent(e)

    def contextMenuEvent(self, e):
        m = QMenu(self)
        f = self.feature_at(e.pos())
        if f is not None:
            if f not in self.doc.selected:
                self.doc.select([f])
            m.addAction("Edit feature…", lambda: self.editRequested.emit(f))
            m.addAction("Delete feature", lambda: self.doc.delete_features([f]))
            m.addSeparator()
        if self.doc.selection_bounds():
            win = self.window()
            if hasattr(win, "view_selection"):
                m.addAction("View / extract bases of selection…", lambda: win.view_selection("bases"))
                m.addAction("View / extract amino acids of selection…", lambda: win.view_selection("aa"))
                m.addAction("Copy bases of selection", lambda: win.copy_selection("bases"))
                m.addAction("Copy amino acids of selection", lambda: win.copy_selection("aa"))
                m.addSeparator()
        a = QAction("Show stop codons", m, checkable=True, checked=self.doc.show_stop_codons)
        a.toggled.connect(lambda v: (setattr(self.doc, "show_stop_codons", v), self.doc.optionsChanged.emit()))
        m.addAction(a)
        a = QAction("Show start codons", m, checkable=True, checked=self.doc.show_start_codons)
        a.toggled.connect(lambda v: (setattr(self.doc, "show_start_codons", v), self.doc.optionsChanged.emit()))
        m.addAction(a)
        a = QAction("Show six-frame lines", m, checkable=True, checked=self.show_frames)
        a.toggled.connect(self._set_frames)
        m.addAction(a)
        m.addAction("Zoom to whole sequence", self.show_all)
        m.exec(e.globalPos())

    def _set_frames(self, on: bool):
        self.show_frames = on
        self.setMinimumHeight(self.lane_h * len(self.lanes()) + 4)
        self.update()


class FeatureDisplay(QWidget):
    """Canvas + horizontal scrollbar + vertical zoom slider (as in Artemis)."""

    def __init__(self, doc: Document, parent=None):
        super().__init__(parent)
        self.canvas = FeatureCanvas(doc, self)
        self.scroll = QScrollBar(Qt.Horizontal, self)
        self.zoom = QSlider(Qt.Vertical, self)
        self.zoom.setRange(0, 1000)
        self.zoom.setToolTip("Zoom")
        left = QVBoxLayout()
        left.setContentsMargins(0, 0, 0, 0)
        left.setSpacing(0)
        left.addWidget(self.canvas, 1)
        left.addWidget(self.scroll)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(2)
        lay.addLayout(left, 1)
        lay.addWidget(self.zoom)
        self._syncing = False
        self.canvas.viewChanged.connect(self._sync_controls)
        self.scroll.valueChanged.connect(self._scrolled)
        self.zoom.valueChanged.connect(self._zoomed)

    def _max_bpp(self) -> float:
        return max(1.0, self.canvas.doc.length / max(1, self.canvas.width()))

    def _sync_controls(self):
        self._syncing = True
        c = self.canvas
        length = max(1, c.doc.length)
        page = int(min(length, c.visible_bases()))
        self.scroll.setRange(1, max(1, length - page + 1))
        self.scroll.setPageStep(max(1, page))
        self.scroll.setSingleStep(max(1, page // 20))
        self.scroll.setValue(int(c.start))
        lo, hi = math.log(1 / 14), math.log(self._max_bpp())
        frac = (math.log(c.bpp) - lo) / (hi - lo) if hi > lo else 1.0
        self.zoom.setValue(int(1000 - frac * 1000))
        self._syncing = False

    def _scrolled(self, v: int):
        if not self._syncing:
            self.canvas.set_view(v)

    def _zoomed(self, v: int):
        if self._syncing:
            return
        lo, hi = math.log(1 / 14), math.log(self._max_bpp())
        bpp = math.exp(lo + (1000 - v) / 1000 * (hi - lo))
        c = self.canvas
        mid = c.start + c.visible_bases() / 2
        c.bpp = bpp
        c.fit_on_resize = False
        c.set_view(mid - c.visible_bases() / 2)
