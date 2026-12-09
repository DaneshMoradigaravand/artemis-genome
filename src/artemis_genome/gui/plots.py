"""Sliding-window plots: Artemis's "Graph" menu (DNA plots that follow a
feature display) and "View ▸ Feature Plots" (protein plots of one CDS)."""

from __future__ import annotations

import math

from PySide6.QtCore import QPointF, Qt
from PySide6.QtGui import QColor, QPainter, QPen, QPolygonF
from PySide6.QtWidgets import (
    QDialog, QHBoxLayout, QInputDialog, QLabel, QMenu, QScrollBar, QVBoxLayout, QWidget,
)

from .document import Document

# kind: (title, min, max, scale for the mean shown in the title)
PLOTS = {
    "gc": ("GC Content (%)", 0.0, 1.0),
    "gc_frame": ("GC Frame Plot", 0.0, 100.0),
    "gc_skew": ("GC Deviation (G-C)/(G+C)", -1.0, 1.0),
    "at_skew": ("AT Deviation (A-T)/(A+T)", -1.0, 1.0),
    "gc3": ("GC at 3rd codon position, frame +1", 0.0, 1.0),
}
FRAME_COLOURS = (QColor(255, 0, 0), QColor(0, 150, 0), QColor(0, 0, 255))
MAX_WINDOW = 50_000


class PlotWidget(QWidget):
    """One plot for the range shown by a :class:`FeatureCanvas`, with
    Artemis's vertical window-size scrollbar on the right and a popup menu."""

    def __init__(self, doc: Document, canvas, kind: str = "gc", window: int = 120, parent=None):
        super().__init__(parent)
        self.doc, self.canvas, self.kind, self.window = doc, canvas, kind, window
        self.setMinimumHeight(70)
        self.area = _PlotArea(self)
        self.slider = QScrollBar(Qt.Vertical)
        self.slider.setRange(3, MAX_WINDOW)
        self.slider.setPageStep(50)
        self.slider.setValue(window)
        self.slider.setToolTip("Window size")
        self.slider.valueChanged.connect(self.set_window)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)
        lay.addWidget(self.area, 1)
        lay.addWidget(self.slider)
        canvas.viewChanged.connect(self.area.update)
        doc.sequenceChanged.connect(self.area.update)

    @property
    def title(self) -> str:
        return PLOTS[self.kind][0]

    def set_kind(self, kind: str) -> None:
        self.kind = kind
        self.area.update()

    def set_window(self, window: int) -> None:
        self.window = max(3, min(MAX_WINDOW, int(window)))
        if self.slider.value() != self.window:
            self.slider.blockSignals(True)
            self.slider.setValue(self.window)
            self.slider.blockSignals(False)
        self.area.update()

    def effective_window(self) -> int:
        # Use a larger window when zoomed far out so the line stays readable.
        c = self.canvas
        window = max(self.window, int(c.bpp * 4) // 10 * 10)
        return min(window, max(3, self.doc.length // 2))

    def values(self, window: int):
        return self.doc.plot(self.kind, window)

    def ask_window(self):
        v, ok = QInputDialog.getInt(self, "Set the Window Size", "Window size (bases):", self.window, 3, MAX_WINDOW)
        if ok:
            self.set_window(v)

    def contextMenuEvent(self, e):
        m = QMenu(self)
        m.addAction("Set the Window Size…", self.ask_window)
        m.addAction("Hide", lambda: self.setVisible(False))
        m.exec(e.globalPos())


class _PlotArea(QWidget):
    def __init__(self, plot: PlotWidget):
        super().__init__(plot)
        self.plot = plot

    def paintEvent(self, _):
        pw = self.plot
        p = QPainter(self)
        p.fillRect(self.rect(), Qt.white)
        title, lo, hi = PLOTS[pw.kind]
        doc, c = pw.doc, pw.canvas
        if doc.sequence is None or doc.length == 0:
            return
        start, end = int(c.start), c.end
        window = pw.effective_window()
        points = pw.values(window)
        h = self.height() - 14
        top = 12

        def y(v: float) -> float:
            return top + (hi - v) / (hi - lo) * (h - 2)

        multi = bool(points) and isinstance(points[0][1], tuple)
        lines = 3 if multi else 1
        means = [sum((v[i] if multi else v) for _, v in points) / len(points) if points else 0 for i in range(lines)]
        if not multi:
            p.setPen(QPen(QColor("#b0b0b0"), 1, Qt.DashLine))
            p.drawLine(0, int(y(means[0])), self.width(), int(y(means[0])))
        if lo < 0:
            p.setPen(QPen(QColor("#d0d0d0"), 1))
            p.drawLine(0, int(y(0)), self.width(), int(y(0)))
        polys = [QPolygonF() for _ in range(lines)]
        last_x = None
        for centre, v in points:
            if centre < start - window or centre > end + window:
                continue
            x = c.x_of(centre)
            if last_x is not None and int(x) == int(last_x):
                continue
            last_x = x
            for i in range(lines):
                polys[i].append(QPointF(x, y(v[i] if multi else v)))
        for i, poly in enumerate(polys):
            p.setPen(QPen(FRAME_COLOURS[i] if multi else QColor(0, 0, 200), 1))
            p.drawPolyline(poly)
        p.setPen(QColor("black"))
        if multi:
            text = f"{title}   window {window}   frames +1 +2 +3 (red, green, blue)   mean " + " ".join(f"{m:.1f}" for m in means)
        else:
            scale = 100 if pw.kind in ("gc", "gc3") else 1
            text = f"{title}   window {window}   mean {means[0] * scale:.2f}"
        p.drawText(4, 11, text)
        p.end()


class GraphPanel(QWidget):
    """The stack of DNA graphs above the overview; each can be ticked on or
    off in the Graph menu, as in Artemis."""

    def __init__(self, doc: Document, canvas, parent=None):
        super().__init__(parent)
        self.doc, self.canvas = doc, canvas
        self.plots: dict[str, PlotWidget] = {}
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(2)
        for kind in PLOTS:
            pw = PlotWidget(doc, canvas, kind)
            pw.setVisible(False)
            lay.addWidget(pw)
            self.plots[kind] = pw

    def show_plot(self, kind: str, on: bool = True) -> None:
        self.plots[kind].setVisible(on)

    def visible_kinds(self) -> list[str]:
        return [k for k, pw in self.plots.items() if not pw.isHidden()]


# ---- protein feature plots ------------------------------------------------------
# Amino-acid scales as in Artemis (uk.ac.sanger.artemis.plot.*Algorithm).
_HYDRO_ORDER = "rkdqnehstpycgamwlvfi"
KYTE_DOOLITTLE = dict(zip(_HYDRO_ORDER.upper(), (
    -4.5, -3.9, -3.5, -3.5, -3.5, -3.5, -3.2, -0.8, -0.7, -1.6,
    -1.3, 2.5, -0.4, 1.8, 1.9, -0.9, 3.8, 4.2, 2.8, 4.5)))
HOPP_WOODS = dict(zip(_HYDRO_ORDER.upper(), (
    3.0, 3.0, 3.0, 0.2, 0.2, 3.0, -0.5, 0.3, -0.4, 0.0,
    -2.3, -1.0, 0.0, -0.5, -1.3, -3.4, -1.8, -1.5, -2.5, -1.8)))
# Lupas et al. (1991) MTK heptad weights for positions a..g, as in Artemis.
_COIL = {
    "A": (1.297, 1.551, 1.084, 2.612, 0.377, 1.248, 0.877),
    "R": (0.659, 1.163, 1.210, 0.031, 1.358, 1.937, 1.798),
    "N": (0.835, 1.475, 1.534, 0.039, 1.722, 2.456, 2.280),
    "D": (0.030, 2.352, 2.268, 0.237, 0.663, 1.620, 1.448),
    "C": (0.824, 0.022, 0.308, 0.152, 0.180, 0.156, 0.044),
    "Q": (0.179, 2.114, 1.778, 0.631, 2.550, 1.578, 2.526),
    "E": (0.262, 3.496, 3.108, 0.998, 5.685, 2.494, 3.048),
    "G": (0.045, 0.275, 0.578, 0.216, 0.211, 0.426, 0.156),
    "H": (0.347, 0.275, 0.679, 0.395, 0.294, 0.579, 0.213),
    "I": (2.597, 0.098, 0.345, 0.894, 0.514, 0.471, 0.431),
    "L": (3.167, 0.297, 0.398, 3.902, 0.585, 0.501, 0.483),
    "K": (1.375, 2.639, 1.763, 0.191, 1.815, 1.961, 2.795),
    "M": (2.240, 0.370, 0.480, 1.409, 0.541, 0.772, 0.663),
    "F": (0.531, 0.076, 0.403, 0.662, 0.189, 0.106, 0.013),
    "P": (0.0, 0.008, 0.0, 0.013, 0.0, 0.0, 0.0),
    "S": (0.382, 0.583, 1.052, 0.419, 0.525, 0.916, 0.628),
    "T": (0.169, 0.702, 0.955, 0.654, 0.791, 0.843, 0.647),
    "W": (0.240, 0.0, 0.0, 0.456, 0.019, 0.0, 0.0),
    "Y": (1.417, 0.090, 0.122, 1.659, 0.190, 0.130, 0.155),
    "V": (1.665, 0.403, 0.386, 0.949, 0.211, 0.342, 0.360),
}
COIL_WINDOW = 28


def scale_plot(protein: str, scale: dict[str, float], window: int = 7) -> list[tuple[int, float]]:
    """Mean scale value over each window: ``(window centre (1-based aa), value)``."""
    vals = [scale.get(a, 0.0) for a in protein.upper()]
    out = []
    if len(vals) < window:
        return out
    total = sum(vals[:window])
    for i in range(len(vals) - window + 1):
        if i:
            total += vals[i + window - 1] - vals[i - 1]
        out.append((i + window // 2 + 1, total / window))
    return out


def coiled_coil_plot(protein: str, window: int = COIL_WINDOW) -> list[tuple[int, float]]:
    """Probability of a coiled coil (Lupas, Van Dyke & Stock 1991), computed
    as in Artemis: best heptad frame's geometric mean, then the Gaussian
    ratio with the MTK means."""
    prot = protein.upper()
    out = []

    def gauss(mean, sd, x):
        return math.exp(-0.5 * ((x - mean) / sd) ** 2) / (sd * 2.0 * math.pi)

    for start in range(0, len(prot) - window + 1):
        best = -1.0
        for frame in range(7):
            k = (frame - start % 7) % 7
            logsum = 0.0
            zero = False
            for ch in prot[start : start + window]:
                w = _COIL.get(ch, (0.0,) * 7)[k]
                if w <= 0:
                    zero = True
                    break
                logsum += math.log(w)
                k = (k + 1) % 7
            score = 0.0 if zero else math.exp(logsum / window)
            best = max(best, score)
        gcc, gg = gauss(1.63, 0.24, best), gauss(0.77, 0.20, best)
        out.append((start + window // 2 + 1, gcc / (30.0 * gg + gcc)))
    return out


FEATURE_PLOTS = {
    "hydrophobicity": ("Kyte-Doolittle Hydrophobicity", -3.0, 4.0, 7),
    "hydrophilicity": ("Hopp-Woods Hydrophilicity", -2.0, 3.0, 7),
    "coiled_coil": ("Coiled Coils (Lupas)", -0.01, 1.01, COIL_WINDOW),
}


def feature_plot_values(kind: str, protein: str, window: int | None = None):
    title, lo, hi, default = FEATURE_PLOTS[kind]
    if kind == "coiled_coil":
        return coiled_coil_plot(protein)
    return scale_plot(protein, KYTE_DOOLITTLE if kind == "hydrophobicity" else HOPP_WOODS, window or default)


class _ProteinPlot(QWidget):
    def __init__(self, protein: str, kind: str, parent=None):
        super().__init__(parent)
        self.protein, self.kind = protein, kind
        self.window = FEATURE_PLOTS[kind][3]
        self.points = feature_plot_values(kind, protein, self.window)
        self.setMinimumSize(500, 110)
        self.setMouseTracking(True)

    def contextMenuEvent(self, e):
        if self.kind == "coiled_coil":
            return
        m = QMenu(self)
        m.addAction("Set the Window Size…", self._ask)
        m.exec(e.globalPos())

    def _ask(self):
        v, ok = QInputDialog.getInt(self, "Set the Window Size", "Window size (amino acids):", self.window, 3, 100)
        if ok:
            self.window = v
            self.points = feature_plot_values(self.kind, self.protein, v)
            self.update()

    def mouseMoveEvent(self, e):
        n = max(1, len(self.protein))
        i = int(e.position().x() / max(1, self.width()) * n) + 1
        near = min(self.points, key=lambda pt: abs(pt[0] - i), default=None)
        if near:
            self.setToolTip(f"amino acid {i} ({self.protein[i - 1] if i <= len(self.protein) else ''})  value {near[1]:.2f}")

    def paintEvent(self, _):
        title, lo, hi, _ = FEATURE_PLOTS[self.kind]
        p = QPainter(self)
        p.fillRect(self.rect(), Qt.white)
        n = max(1, len(self.protein))
        h, top = self.height() - 16, 14

        def y(v):
            return top + (hi - v) / (hi - lo) * (h - 2)

        if lo < 0 < hi:
            p.setPen(QPen(QColor("#d0d0d0"), 1))
            p.drawLine(0, int(y(0)), self.width(), int(y(0)))
        poly = QPolygonF([QPointF((i - 0.5) / n * self.width(), y(v)) for i, v in self.points])
        p.setPen(QPen(QColor(0, 0, 200), 1))
        p.drawPolyline(poly)
        p.setPen(QColor("black"))
        win = "" if self.kind == "coiled_coil" else f"   window {self.window}"
        p.drawText(4, 11, f"{title}{win}   ({len(self.protein)} aa)")
        p.end()


class FeaturePlotDialog(QDialog):
    """View ▸ Feature Plots: hydrophobicity, hydrophilicity and coiled-coil
    plots of the protein of a selected CDS."""

    def __init__(self, feature, parent=None):
        super().__init__(parent)
        self.feature = feature
        self.setWindowTitle(f"Feature plots: {feature.key} {feature.label}")
        prot = feature.translate().rstrip("*")
        lay = QVBoxLayout(self)
        lay.addWidget(QLabel(f"{feature.key} {feature.label}  {feature.location}  {len(prot)} amino acids"))
        self.plots = [_ProteinPlot(prot, k, self) for k in FEATURE_PLOTS]
        for pl in self.plots:
            lay.addWidget(pl, 1)
        self.resize(800, 420)
