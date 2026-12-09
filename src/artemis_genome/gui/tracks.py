"""BAM read/coverage tracks and VCF variant tracks, drawn under the base view
and kept in step with it (like Artemis's BamView and VCF panels)."""

from __future__ import annotations

import os

from PySide6.QtCore import QRectF, Qt, Signal
from PySide6.QtGui import QColor, QFont, QPainter, QPen
from PySide6.QtWidgets import QComboBox, QHBoxLayout, QLabel, QSizePolicy, QToolButton, QVBoxLayout, QWidget

from ..bam import BamFile
from ..vcf import VcfFile
from .document import Document

BASE_COLOURS = {"A": QColor("#1a9850"), "C": QColor("#2166ac"), "G": QColor("#e08214"), "T": QColor("#d73027"), "N": QColor("#888888")}
KIND_COLOURS = {"snp": None, "mnp": QColor("#7b3294"), "insertion": QColor("#5e3c99"), "deletion": QColor("#000000"),
                "complex": QColor("#555555"), "other": QColor("#999999")}
GT_COLOURS = {"het": QColor("#74add1"), "hom_alt": QColor("#313695"), "hom_ref": QColor("#e6e6e6"), "missing": QColor("#ffffff")}


def guess_reference(names_lengths: list[tuple[str, int]], entry_name: str, seq_len: int) -> str | None:
    """Pick the BAM/VCF contig matching the open sequence: same name, else same length."""
    names = [n for n, _ in names_lengths]
    for n in names:
        if n == entry_name or n.split(".")[0] == entry_name.split(".")[0]:
            return n
    same = [n for n, ln in names_lengths if ln == seq_len]
    if same:
        return same[0]
    return names[0] if names else None


class TrackBase(QWidget):
    closeRequested = Signal(object)

    def __init__(self, doc: Document, canvas, title: str, refs: list[tuple[str, int]], parent=None):
        super().__init__(parent)
        self.doc, self.canvas = doc, canvas
        self.ref_box = QComboBox()
        self.ref_box.addItems([n for n, _ in refs])
        ref = guess_reference(refs, doc.title, doc.length)
        if ref:
            self.ref_box.setCurrentText(ref)
        self.ref_box.currentTextChanged.connect(lambda _: self._ref_changed())
        self.ref_box.setToolTip("Sequence in this file that matches the open genome")
        close = QToolButton(text="✕")
        close.setAutoRaise(True)
        close.setToolTip("Remove track")
        close.clicked.connect(lambda: self.closeRequested.emit(self))
        head = QHBoxLayout()
        head.setContentsMargins(4, 0, 4, 0)
        lbl = QLabel(f"<b>{title}</b>")
        lbl.setTextInteractionFlags(Qt.TextSelectableByMouse)
        head.addWidget(lbl)
        head.addStretch(1)
        head.addWidget(QLabel("contig:"))
        head.addWidget(self.ref_box)
        head.addWidget(close)
        self.area = _TrackArea(self)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 2, 0, 2)
        lay.setSpacing(0)
        lay.addLayout(head)
        lay.addWidget(self.area, 1)
        canvas.viewChanged.connect(self.area.update)
        doc.sequenceChanged.connect(self.area.update)

    @property
    def reference(self) -> str:
        return self.ref_box.currentText()

    def _ref_changed(self):
        self.area.update()

    # implemented by subclasses
    def paint_area(self, p: QPainter, w: int, h: int) -> None: ...

    def tooltip_at(self, x: float, y: float) -> str: ...

    def double_clicked(self, x: float, y: float) -> None: ...


class _TrackArea(QWidget):
    def __init__(self, track: TrackBase):
        super().__init__(track)
        self.track = track
        self.setMouseTracking(True)
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)

    def paintEvent(self, _):
        p = QPainter(self)
        p.fillRect(self.rect(), Qt.white)
        f = QFont("Monospace")
        f.setStyleHint(QFont.TypeWriter)
        f.setPointSize(8)
        p.setFont(f)
        self.track.paint_area(p, self.width(), self.height())
        p.end()

    def mouseMoveEvent(self, e):
        self.setToolTip(self.track.tooltip_at(e.position().x(), e.position().y()) or "")

    def wheelEvent(self, e):
        self.track.canvas.wheelEvent(e)

    def mouseDoubleClickEvent(self, e):
        self.track.double_clicked(e.position().x(), e.position().y())


class BamTrack(TrackBase):
    """Coverage plus stacked reads. Reads are drawn when the view spans at most
    ``max_read_span`` bases; coverage up to ``max_coverage_span``."""

    max_read_span = 30_000
    max_coverage_span = 500_000
    cov_h = 36

    def __init__(self, doc: Document, canvas, path: str, parent=None):
        self.bam = BamFile(path)
        super().__init__(doc, canvas, f"BAM: {os.path.basename(path)}", self.bam.references, parent)
        self.setMinimumHeight(170)
        self.show_mismatches = True
        self._cache_key = None
        self._reads: list = []
        self._rows: list[int] = []
        self._cov: list[float] = []
        self._cov_key = None
        self._layout: list[tuple] = []

    def _ref_changed(self):
        self._cache_key = self._cov_key = None
        super()._ref_changed()

    def _ensure_reads(self, start: int, end: int):
        if self._cache_key and self._cache_key[0] == self.reference and self._cache_key[1] <= start and end <= self._cache_key[2]:
            return
        span = end - start + 1
        a, b = max(1, start - span), end + span
        reads = [r for r in self.bam.fetch(self.reference, a, b) if not r.is_secondary]
        # greedy row packing, like BamView's stack view
        row_ends: list[int] = []
        rows = []
        for r in reads:
            for i, last in enumerate(row_ends):
                if r.start > last + 2:
                    row_ends[i] = r.end
                    rows.append(i)
                    break
            else:
                row_ends.append(r.end)
                rows.append(len(row_ends) - 1)
        self._reads, self._rows = reads, rows
        self._cache_key = (self.reference, a, b)

    def _ensure_coverage(self, start: int, end: int, bins: int):
        key = (self.reference, start, end, bins)
        if key != self._cov_key:
            self._cov = self.bam.coverage(self.reference, start, end, bins)
            self._cov_key = key

    def paint_area(self, p: QPainter, w: int, h: int) -> None:
        c = self.canvas
        if not self.reference:
            return
        start, end = int(c.start), c.end
        span = end - start + 1
        self._layout = []
        if span > self.max_coverage_span:
            p.setPen(QColor("#666"))
            p.drawText(QRectF(0, 0, w, h), Qt.AlignCenter, f"Zoom in to {self.max_coverage_span // 1000:,} kb or less to see coverage and reads")
            return
        bins = max(1, min(w, span))
        self._ensure_coverage(start, end, bins)
        mx = max(self._cov) if self._cov else 0
        p.fillRect(QRectF(0, 0, w, self.cov_h), QColor("#f7f7f7"))
        if mx > 0:
            bw = w / bins
            for i, v in enumerate(self._cov):
                bh = v / mx * (self.cov_h - 10)
                p.fillRect(QRectF(i * bw, self.cov_h - bh, max(1.0, bw), bh), QColor("#7f7f7f"))
        p.setPen(QColor("black"))
        p.drawText(3, 10, f"coverage (max {mx:.0f})")
        if span > self.max_read_span:
            p.setPen(QColor("#666"))
            p.drawText(QRectF(0, self.cov_h, w, h - self.cov_h), Qt.AlignCenter, f"Zoom in to {self.max_read_span // 1000} kb or less to see reads")
            return
        self._ensure_reads(start, end)
        ppb = 1 / c.bpp
        row_h = 9 if ppb >= 6 else 4
        top = self.cov_h + 4
        seq = str(self.doc.sequence) if self.doc.sequence is not None else ""
        fwd, rev, lowq = QColor("#4575b4"), QColor("#d73027"), QColor("#bbbbbb")
        for r, row in zip(self._reads, self._rows):
            y = top + row * (row_h + 1)
            if y > h:
                continue
            if r.end < start or r.start > end:
                continue
            colour = lowq if r.mapq == 0 else (rev if r.is_reverse else fwd)
            blocks = r.blocks()
            for i, (a, b) in enumerate(blocks):
                x0, x1 = c.x_of(a), c.x_of(b + 1)
                p.fillRect(QRectF(x0, y, max(1.0, x1 - x0), row_h), colour)
                if i:
                    px = c.x_of(blocks[i - 1][1] + 1)
                    p.setPen(QPen(QColor("#999"), 1))
                    p.drawLine(int(px), int(y + row_h / 2), int(x0), int(y + row_h / 2))
            self._layout.append((y, row_h, r))
            if self.show_mismatches and seq and ppb >= 1:
                for pos, base in r.aligned_pairs():
                    if start <= pos <= end and pos <= len(seq) and base != "=" and base.lower() != seq[pos - 1] and base != "N":
                        x = c.x_of(pos)
                        p.fillRect(QRectF(x, y, max(1.0, ppb), row_h), BASE_COLOURS.get(base, QColor("black")))
                        if ppb >= 7 and row_h >= 8:
                            p.setPen(QColor("white"))
                            p.drawText(QRectF(x, y - 1, ppb, row_h + 2), Qt.AlignCenter, base)
            # insertions: purple tick
            pos = r.start
            for op, n in r.cigar:
                if op == "I":
                    p.fillRect(QRectF(c.x_of(pos) - 1, y - 1, 2, row_h + 2), QColor("#9933cc"))
                elif op in "MDN=X":
                    pos += n
        p.setPen(QColor("black"))
        shown = len(self._reads)
        p.drawText(w - 160, 10, f"{shown:,} reads cached")

    def _read_at(self, x: float, y: float):
        base = self.canvas.base_at(x)
        for ry, rh, r in self._layout:
            if ry <= y <= ry + rh and r.start <= base <= r.end:
                return r
        return None

    def tooltip_at(self, x, y):
        if y < self.cov_h and self._cov:
            i = int(x / max(1, self.width()) * len(self._cov))
            if 0 <= i < len(self._cov):
                return f"depth ~{self._cov[i]:.1f} at base {self.canvas.base_at(x):,}"
        r = self._read_at(x, y)
        if r is None:
            return ""
        mate = f"\nmate at {r.mate_start:,}, insert {abs(r.tlen):,}" if r.is_paired and r.mate_start else ""
        return f"{r.name}\n{r.start:,}..{r.end:,} {'-' if r.is_reverse else '+'}  MAPQ {r.mapq}\nCIGAR {r.cigar_string}  flag {r.flag}{mate}"

    def double_clicked(self, x, y):
        r = self._read_at(x, y)
        if r is not None:
            self.doc.select_range(r.start, r.end)


class VcfTrack(TrackBase):
    """Variants as ticks (coloured by alternate base or type) plus one row per sample."""

    head_h = 18
    row_h = 10

    def __init__(self, doc: Document, canvas, path: str, parent=None):
        self.vcf = VcfFile(path)
        refs = [(c, doc.length) for c in self.vcf.chromosomes]
        super().__init__(doc, canvas, f"VCF: {os.path.basename(path)} ({len(self.vcf):,} variants, {len(self.vcf.samples)} samples)", refs, parent)
        n = min(len(self.vcf.samples), 20)
        self.setMinimumHeight(34 + self.head_h + n * (self.row_h + 1))
        self.show_filtered = True
        self._layout: list[tuple[float, float, object]] = []

    def paint_area(self, p: QPainter, w: int, h: int) -> None:
        c = self.canvas
        start, end = int(c.start), c.end
        variants = self.vcf.fetch(self.reference, start, end)
        self._layout = []
        n_samples = len(self.vcf.samples)
        rows_top = self.head_h + 2
        for i, name in enumerate(self.vcf.samples[:20]):
            y = rows_top + i * (self.row_h + 1)
            p.fillRect(QRectF(0, y, w, self.row_h), QColor("#fafafa"))
        min_w = 2.0
        for v in variants:
            if not self.show_filtered and not v.is_pass:
                continue
            x0 = c.x_of(v.pos)
            x1 = max(x0 + min_w, c.x_of(v.end + 1))
            kc = KIND_COLOURS.get(v.kind)
            colour = kc if kc is not None else BASE_COLOURS.get(v.alts[0][:1].upper(), QColor("black"))
            if not v.is_pass:
                colour = QColor("#cccccc")
            p.fillRect(QRectF(x0, 2, x1 - x0, self.head_h - 4), colour)
            self._layout.append((x0, x1, v))
            for i in range(min(n_samples, 20)):
                gc = v.genotype_class(i)
                if gc in ("het", "hom_alt"):
                    y = rows_top + i * (self.row_h + 1)
                    p.fillRect(QRectF(x0, y, x1 - x0, self.row_h), GT_COLOURS[gc])
        p.setPen(QColor("#444"))
        for i, name in enumerate(self.vcf.samples[:20]):
            y = rows_top + i * (self.row_h + 1)
            p.drawText(QRectF(3, y - 1, 200, self.row_h + 2), Qt.AlignVCenter | Qt.AlignLeft, name)
        if n_samples > 20:
            p.drawText(3, h - 2, f"(+{n_samples - 20} more samples not shown)")
        if not variants:
            p.drawText(QRectF(0, 0, w, self.head_h), Qt.AlignCenter, "no variants in view")

    def _variant_at(self, x):
        best = None
        for x0, x1, v in self._layout:
            if x0 - 2 <= x <= x1 + 2:
                best = v
        return best

    def tooltip_at(self, x, y):
        v = self._variant_at(x)
        if v is None:
            return ""
        lines = [f"{v.chrom}:{v.pos:,} {v.ref} > {','.join(v.alts)} ({v.kind})",
                 f"QUAL {v.qual if v.qual is not None else '.'}  FILTER {v.filter}", v.info_text[:200]]
        row = int((y - self.head_h - 2) // (self.row_h + 1))
        if 0 <= row < min(len(self.vcf.samples), 20) and y > self.head_h:
            lines.append(f"{self.vcf.samples[row]}: {v.sample(row)}")
        return "\n".join(lines)

    def double_clicked(self, x, y):
        v = self._variant_at(x)
        if v is not None:
            self.doc.select_range(v.pos, v.end)


class TrackPanel(QWidget):
    """Holds the BAM/VCF tracks under the base view."""

    def __init__(self, doc: Document, canvas, parent=None):
        super().__init__(parent)
        self.doc, self.canvas = doc, canvas
        self.tracks: list[TrackBase] = []
        self.lay = QVBoxLayout(self)
        self.lay.setContentsMargins(0, 0, 0, 0)
        self.lay.setSpacing(2)
        self.hide()

    def add_file(self, path: str) -> TrackBase:
        low = path.lower()
        if low.endswith(".bam"):
            track: TrackBase = BamTrack(self.doc, self.canvas, path)
        elif low.endswith((".vcf", ".vcf.gz", ".vcf.bgz")):
            track = VcfTrack(self.doc, self.canvas, path)
        else:
            raise ValueError(f"{path}: tracks can be .bam, .vcf or .vcf.gz files (CRAM and BCF are not supported yet)")
        track.closeRequested.connect(self.remove)
        self.tracks.append(track)
        self.lay.addWidget(track, 1 if isinstance(track, BamTrack) else 0)
        self.show()
        return track

    def remove(self, track: TrackBase):
        self.tracks.remove(track)
        track.setParent(None)
        track.deleteLater()
        if isinstance(track, BamTrack):
            track.bam.close()
        if not self.tracks:
            self.hide()


def is_track_file(path: str) -> bool:
    return path.lower().endswith((".bam", ".vcf", ".vcf.gz", ".vcf.bgz"))
