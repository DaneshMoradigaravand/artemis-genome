"""Sliding-window base composition plots (Artemis's "Graph" menu)."""

from __future__ import annotations

from PySide6.QtCore import QPointF, Qt
from PySide6.QtGui import QColor, QPainter, QPen, QPolygonF
from PySide6.QtWidgets import QWidget

from .document import Document

PLOTS = {
    "gc": ("GC content (%)", 0.0, 1.0),
    "gc_skew": ("GC skew (G-C)/(G+C)", -1.0, 1.0),
    "at_skew": ("AT skew (A-T)/(A+T)", -1.0, 1.0),
    "gc3": ("GC at 3rd codon position, frame +1", 0.0, 1.0),
}


class PlotWidget(QWidget):
    """Draws one plot kind for the range shown by a :class:`FeatureCanvas`."""

    def __init__(self, doc: Document, canvas, kind: str = "gc", window: int = 120, parent=None):
        super().__init__(parent)
        self.doc, self.canvas, self.kind, self.window = doc, canvas, kind, window
        self.setMinimumHeight(70)
        canvas.viewChanged.connect(self.update)
        doc.sequenceChanged.connect(self.update)

    def set_kind(self, kind: str) -> None:
        self.kind = kind
        self.update()

    def set_window(self, window: int) -> None:
        self.window = max(3, int(window))
        self.update()

    def paintEvent(self, _):
        p = QPainter(self)
        p.fillRect(self.rect(), Qt.white)
        title, lo, hi = PLOTS[self.kind]
        if self.doc.sequence is None or self.doc.length == 0:
            return
        c = self.canvas
        start, end = int(c.start), c.end
        # Use a larger window when zoomed far out so the line stays readable.
        window = max(self.window, int(c.bpp * 4) // 10 * 10 or self.window)
        window = min(window, max(3, self.doc.length // 2))
        points = self.doc.plot(self.kind, window)
        h = self.height() - 14
        top = 12

        def y(v: float) -> float:
            return top + (hi - v) / (hi - lo) * (h - 2)

        mean = sum(v for _, v in points) / len(points) if points else 0
        p.setPen(QPen(QColor("#b0b0b0"), 1, Qt.DashLine))
        p.drawLine(0, int(y(mean)), self.width(), int(y(mean)))
        if lo < 0:
            p.setPen(QPen(QColor("#d0d0d0"), 1))
            p.drawLine(0, int(y(0)), self.width(), int(y(0)))
        poly = QPolygonF()
        last_x = None
        for centre, v in points:
            if centre < start - window or centre > end + window:
                continue
            x = c.x_of(centre)
            if last_x is not None and int(x) == int(last_x):
                continue
            last_x = x
            poly.append(QPointF(x, y(v)))
        p.setPen(QPen(QColor(0, 0, 200), 1))
        p.drawPolyline(poly)
        p.setPen(QColor("black"))
        scale = 100 if self.kind in ("gc", "gc3") else 1
        p.drawText(4, 11, f"{title}   window {window}   mean {mean * scale:.2f}")
        p.end()
