"""BAM read/coverage tracks and VCF variant tracks, drawn under the base view
and kept in step with it (like Artemis's BamView and VCF panels)."""

from __future__ import annotations

import os

from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QAction, QActionGroup, QColor, QFont, QPainter, QPen, QPolygonF
from PySide6.QtWidgets import (
    QCheckBox, QComboBox, QDialog, QDialogButtonBox, QFormLayout, QHBoxLayout, QHeaderView, QInputDialog,
    QLabel, QListWidget, QListWidgetItem, QMenu, QSizePolicy, QSpinBox, QTableWidget, QTableWidgetItem, QToolButton,
    QVBoxLayout, QWidget,
)

from ..bam import BamFile, pileup, variant_columns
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

    def clicked(self, x: float, y: float, modifiers) -> None: ...

    def context_menu(self, menu: QMenu, x: float, y: float) -> None:
        menu.addAction("Remove track", lambda: self.closeRequested.emit(self))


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

    def mousePressEvent(self, e):
        if e.button() == Qt.LeftButton:
            self.track.clicked(e.position().x(), e.position().y(), e.modifiers())

    def contextMenuEvent(self, e):
        m = QMenu(self)
        self.track.context_menu(m, e.position().x(), e.position().y())
        if not m.isEmpty():
            m.exec(e.globalPos())


READ_GROUP_COLOURS = [QColor(c) for c in ("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#666666")]


class BamTrack(TrackBase):
    """Artemis's BamView: coverage plus reads, stacked or split by strand.

    Reads are drawn when the view spans at most ``max_read_span`` bases and
    coverage up to ``max_coverage_span``. Click a read to select it (Shift
    adds); its name, position, strand, MAPQ and CIGAR go to the selection
    line. Right-click for Artemis's BAM menu.
    """

    max_read_span = 30_000
    max_coverage_span = 500_000
    cov_h = 36
    VIEWS = {"stack": "Stack", "strand": "Strand Stack", "paired": "Paired Stack", "coverage": "Coverage"}
    COLOUR_BY = {"strand": "Strand", "mapq": "Mapping Quality", "read_group": "Read Group", "pair_orientation": "Paired-end Orientation", "none": "None"}

    def __init__(self, doc: Document, canvas, path: str, parent=None):
        self.bam = BamFile(path)
        super().__init__(doc, canvas, f"BAM: {os.path.basename(path)}", self.bam.references, parent)
        self.path = path
        self.setMinimumHeight(170)
        # Artemis BamView options
        self.view = "stack"
        self.colour_by = "strand"
        self.show_snps = True  # Show > SNP marks
        self.mark_insertions = True  # Show > Mark Insertions
        self.show_orientation = False  # Show > Orientation (arrow heads)
        self.show_variant_columns = True  # red column where many reads differ from the reference
        self.variant_fraction = 0.2
        self.coverage_threshold = 0  # Read Coverage Threshold: shade coverage below this depth
        # Filter Reads
        self.min_mapq = 0
        self.hide_duplicates = True
        self.hide_secondary = True
        self.hide_qc_fail = True
        self.proper_pairs_only = False
        self.hidden_read_groups: set[str] = set()
        self.selected_reads: list = []
        self._cache_key = None
        self._all_reads: list = []
        self._reads: list = []
        self._rows: list[int] = []
        self._cov: list[float] = []
        self._cov_key = None
        self._layout: list[tuple] = []
        self._columns: list[tuple] = []
        self._columns_key = None
        doc.selectionChanged.connect(self.area.update)

    # backwards-compatible name
    @property
    def show_mismatches(self) -> bool:
        return self.show_snps

    @show_mismatches.setter
    def show_mismatches(self, v: bool) -> None:
        self.show_snps = v

    def _ref_changed(self):
        self._cache_key = self._cov_key = self._columns_key = None
        self.selected_reads = []
        super()._ref_changed()

    def options_changed(self):
        self._cache_key = self._columns_key = None
        self.area.update()

    # ---- data -------------------------------------------------------------
    def passes_filter(self, r) -> bool:
        if r.mapq < self.min_mapq:
            return False
        if self.hide_secondary and r.is_secondary:
            return False
        if self.hide_duplicates and r.is_duplicate:
            return False
        if self.hide_qc_fail and r.is_qc_fail:
            return False
        if self.proper_pairs_only and r.is_paired and not r.is_proper_pair:
            return False
        if self.hidden_read_groups and r.read_group in self.hidden_read_groups:
            return False
        return True

    def _ensure_reads(self, start: int, end: int):
        if self._cache_key and self._cache_key[0] == self.reference and self._cache_key[1] <= start and end <= self._cache_key[2]:
            return
        span = end - start + 1
        a, b = max(1, start - span), end + span
        self._all_reads = list(self.bam.fetch(self.reference, a, b))
        reads = [r for r in self._all_reads if self.passes_filter(r)]
        if self.view == "strand":
            reads.sort(key=lambda r: (r.is_reverse, r.start))
        elif self.view == "paired":
            # mates side by side on one row, joined by a line
            reads.sort(key=lambda r: (min(r.start, r.mate_start or r.start), r.name))
        rows = self._pack(reads)
        self._reads, self._rows = reads, rows
        self._cache_key = (self.reference, a, b)
        self._columns_key = None

    def _pack(self, reads) -> list[int]:
        """Greedy row packing, like BamView's stack view; the strand view
        packs forward reads above reverse ones, the paired view keeps mates
        on one row."""
        rows: list[int] = []
        if self.view == "paired":
            row_ends: list[int] = []
            placed: dict[str, int] = {}
            for r in reads:
                if r.name in placed:
                    row = placed.pop(r.name)
                    row_ends[row] = max(row_ends[row], r.end)
                    rows.append(row)
                    continue
                lo = r.start
                hi = max(r.end, r.mate_start + (r.end - r.start)) if r.is_paired and r.mate_start and r.mate_ref_id == r.ref_id else r.end
                for i, last in enumerate(row_ends):
                    if lo > last + 2:
                        row_ends[i] = hi
                        rows.append(i)
                        break
                else:
                    row_ends.append(hi)
                    rows.append(len(row_ends) - 1)
                if r.is_paired and r.mate_start >= r.start:
                    placed[r.name] = rows[-1]
            return rows
        groups = [[r for r in reads if not r.is_reverse], [r for r in reads if r.is_reverse]] if self.view == "strand" else [reads]
        offset = 0
        by_id: dict[int, int] = {}
        for group in groups:
            row_ends: list[int] = []
            for r in group:
                for i, last in enumerate(row_ends):
                    if r.start > last + 2:
                        row_ends[i] = r.end
                        by_id[id(r)] = offset + i
                        break
                else:
                    row_ends.append(r.end)
                    by_id[id(r)] = offset + len(row_ends) - 1
            offset += len(row_ends) + (1 if self.view == "strand" else 0)
        self._strand_split = offset if self.view == "strand" else None
        return [by_id[id(r)] for r in reads]

    def _ensure_coverage(self, start: int, end: int, bins: int):
        key = (self.reference, start, end, bins, self.hide_duplicates)
        if key != self._cov_key:
            self._cov = self.bam.coverage(self.reference, start, end, bins, skip_duplicates=self.hide_duplicates)
            self._cov_key = key

    def variant_columns(self, start: int, end: int) -> list[tuple[int, str, str, int, float]]:
        """Positions in ``start..end`` where at least ``variant_fraction`` of
        the shown reads differ from the reference (candidate SNPs)."""
        seq = str(self.doc.sequence) if self.doc.sequence is not None else ""
        if not seq:
            return []
        key = (self.reference, start, end, self.variant_fraction, self._cache_key)
        if key != self._columns_key:
            self._ensure_reads(start, end)
            counts = pileup(self._reads, seq, start, end)
            self._columns = variant_columns(counts, seq, self.variant_fraction)
            self._columns_key = key
        return self._columns

    # ---- painting -------------------------------------------------------------
    def _colour(self, r) -> QColor:
        cb = self.colour_by
        if cb == "none":
            return QColor("#4d4d4d")
        if cb == "mapq":
            # light for low MAPQ, dark for MAPQ >= 60
            t = min(60, r.mapq) / 60
            return QColor(int(200 - 170 * t), int(200 - 140 * t), int(220 - 40 * t))
        if cb == "read_group":
            groups = self.bam.read_groups or []
            rg = r.read_group
            i = groups.index(rg) if rg in groups else (hash(rg) if rg else 0)
            return READ_GROUP_COLOURS[i % len(READ_GROUP_COLOURS)]
        if cb == "pair_orientation" and r.is_paired and r.mate_start:
            if r.is_reverse == r.mate_is_reverse:
                return QColor("#33a02c")  # same strand: inversion?
            left = r.start <= r.mate_start
            if left == r.is_reverse:
                return QColor("#ff7f00")  # pointing away: outward
            return QColor("#4575b4")
        if r.mapq == 0:
            return QColor("#bbbbbb")
        # forward blue, reverse purple: red is kept for SNP marks, as in Artemis
        return QColor("#7b5ea7") if r.is_reverse else QColor("#2b5fa8")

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
        ppb = 1 / c.bpp
        sel = self.doc.selection_bounds()
        if sel and sel[1] >= start and sel[0] <= end:
            x0, x1 = c.x_of(sel[0]), c.x_of(sel[1] + 1)
            p.fillRect(QRectF(x0, 0, max(1.0, x1 - x0), h), QColor(255, 140, 140, 90))
        bins = max(1, min(w, span))
        self._ensure_coverage(start, end, bins)
        cov_h = h - 4 if self.view == "coverage" else self.cov_h
        mx = max(self._cov) if self._cov else 0
        p.fillRect(QRectF(0, 0, w, cov_h), QColor(247, 247, 247, 200))
        if mx > 0:
            bw = w / bins
            for i, v in enumerate(self._cov):
                bh = v / mx * (cov_h - 10)
                colour = QColor("#e34a33") if self.coverage_threshold and v < self.coverage_threshold else QColor("#7f7f7f")
                p.fillRect(QRectF(i * bw, cov_h - bh, max(1.0, bw), bh), colour)
            if self.coverage_threshold and self.coverage_threshold <= mx:
                y = cov_h - self.coverage_threshold / mx * (cov_h - 10)
                p.setPen(QPen(QColor("#e34a33"), 1, Qt.DashLine))
                p.drawLine(0, int(y), w, int(y))
        p.setPen(QColor("black"))
        thr = f", below {self.coverage_threshold} in red" if self.coverage_threshold else ""
        p.drawText(3, 10, f"coverage (max {mx:.0f}{thr})")
        if self.view == "coverage":
            return
        if span > self.max_read_span:
            p.setPen(QColor("#666"))
            p.drawText(QRectF(0, self.cov_h, w, h - self.cov_h), Qt.AlignCenter, f"Zoom in to {self.max_read_span // 1000} kb or less to see reads")
            return
        self._ensure_reads(start, end)
        seq = str(self.doc.sequence) if self.doc.sequence is not None else ""
        text_mode = ppb >= 7
        row_h = 11 if text_mode else (9 if ppb >= 3 else 4)
        top = self.cov_h + 4
        # candidate SNP columns (many reads differ from the reference)
        if self.show_variant_columns and seq and ppb >= 0.5:
            for pos, _ref, _alt, _depth, frac in self.variant_columns(max(1, start), min(end, len(seq))):
                x = c.x_of(pos)
                alpha = int((25 + 50 * min(1.0, frac)) if text_mode else (40 + 90 * min(1.0, frac)))
                p.fillRect(QRectF(x, top - 3, max(2.0, ppb), h - top + 3), QColor(255, 0, 0, alpha))
        selected = {id(r) for r in self.selected_reads}
        sel_names = {r.name for r in self.selected_reads}
        if text_mode:
            f = QFont("Monospace")
            f.setStyleHint(QFont.TypeWriter)
            f.setPointSize(8)
            p.setFont(f)
        for r, row in zip(self._reads, self._rows):
            y = top + row * (row_h + 1)
            if y > h:
                continue
            if r.end < start or r.start > end:
                continue
            colour = self._colour(r)
            blocks = r.blocks()
            for i, (a, b) in enumerate(blocks):
                x0, x1 = c.x_of(a), c.x_of(b + 1)
                if text_mode:
                    p.fillRect(QRectF(x0, y, max(1.0, x1 - x0), row_h), QColor(colour.red(), colour.green(), colour.blue(), 35))
                else:
                    p.fillRect(QRectF(x0, y, max(1.0, x1 - x0), row_h), colour)
                if i:
                    px = c.x_of(blocks[i - 1][1] + 1)
                    p.setPen(QPen(QColor("#999"), 1))
                    p.drawLine(int(px), int(y + row_h / 2), int(x0), int(y + row_h / 2))
            if self.show_orientation and ppb >= 0.3:
                tip = c.x_of(r.end + 1) if not r.is_reverse else c.x_of(r.start)
                d = -4 if not r.is_reverse else 4
                p.setBrush(colour.darker(130))
                p.setPen(Qt.NoPen)
                p.drawPolygon(QPolygonF([QPointF(tip, y + row_h / 2), QPointF(tip + d, y), QPointF(tip + d, y + row_h)]))
                p.setBrush(Qt.NoBrush)
            self._layout.append((y, row_h, r))
            if seq and (text_mode or (self.show_snps and ppb >= 1)):
                for pos, base in r.aligned_pairs():
                    if not (start <= pos <= end) or pos > len(seq):
                        continue
                    refb = seq[pos - 1].upper()
                    if base == "=":
                        base = refb
                    mismatch = base != refb and base != "N"
                    x = c.x_of(pos)
                    if text_mode:
                        if mismatch and self.show_snps:
                            p.fillRect(QRectF(x, y, ppb, row_h), QColor("#ffe066"))
                            p.setPen(QColor("#e31a1c"))
                            ff = p.font()
                            ff.setBold(True)
                            p.setFont(ff)
                            p.drawText(QRectF(x, y - 2, ppb, row_h + 3), Qt.AlignCenter, base)
                            ff.setBold(False)
                            p.setFont(ff)
                        else:
                            p.setPen(colour)
                            p.drawText(QRectF(x, y - 2, ppb, row_h + 3), Qt.AlignCenter, base)
                    elif mismatch:
                        p.fillRect(QRectF(x, y, max(1.0, ppb), row_h), QColor("#e31a1c"))
                for a, b in r.deletions():
                    if b >= start and a <= end:
                        x0, x1 = c.x_of(a), c.x_of(b + 1)
                        p.setPen(QPen(QColor("black"), 1))
                        p.drawLine(int(x0), int(y + row_h / 2), int(x1), int(y + row_h / 2))
            if self.mark_insertions:
                for after, bases in r.insertions():
                    if start - 1 <= after <= end:
                        p.fillRect(QRectF(c.x_of(after + 1) - 1, y - 1, 2, row_h + 2), QColor("#9933cc"))
            if id(r) in selected or (r.name in sel_names and r.is_paired):
                p.setBrush(Qt.NoBrush)
                pen = QPen(QColor("black"), 2 if id(r) in selected else 1, Qt.SolidLine if id(r) in selected else Qt.DashLine)
                p.setPen(pen)
                p.drawRect(QRectF(c.x_of(r.start) - 1, y - 1, c.x_of(r.end + 1) - c.x_of(r.start) + 2, row_h + 2))
        if self.view == "paired":
            # join mates drawn on the same row
            p.setPen(QPen(QColor("#888"), 1))
            spans: dict[tuple[str, int], list] = {}
            for y, rh, r in self._layout:
                spans.setdefault((r.name, y), []).append(r)
            for (name, y), rs in spans.items():
                if len(rs) == 2:
                    a, b = sorted(rs, key=lambda r: r.start)
                    if b.start > a.end:
                        p.drawLine(int(c.x_of(a.end + 1)), int(y + rh / 2), int(c.x_of(b.start)), int(y + rh / 2))
        p.setPen(QColor("black"))
        p.setFont(QFont())
        hidden = len(self._all_reads) - len(self._reads)
        note = f"{len(self._reads):,} reads" + (f" ({hidden:,} filtered out)" if hidden else "")
        p.drawText(QRectF(0, 0, w - 4, 12), Qt.AlignRight, note)

    # ---- mouse ------------------------------------------------------------------
    def _read_at(self, x: float, y: float):
        base = self.canvas.base_at(x)
        tol = max(0, int(self.canvas.bpp))
        for ry, rh, r in self._layout:
            if ry <= y <= ry + rh and r.start - tol <= base <= r.end + tol:
                return r
        return None

    def read_info(self, r) -> str:
        strand = "reverse" if r.is_reverse else "forward"
        bits = [f"Read {r.name}", f"{r.start:,}..{r.end:,}", f"{strand} strand", f"MAPQ {r.mapq}", f"CIGAR {r.cigar_string}", f"flag {r.flag}"]
        if r.read_group:
            bits.append(f"RG {r.read_group}")
        if r.is_paired:
            bits.append(f"mate {r.mate_start:,} insert {abs(r.tlen):,}" if r.mate_start else "mate unmapped")
        nm = r.tag("NM")
        if nm is not None:
            bits.append(f"NM {nm}")
        return "  ".join(bits)

    def tooltip_at(self, x, y):
        if y < self.cov_h and self._cov:
            i = int(x / max(1, self.area.width()) * len(self._cov))
            if 0 <= i < len(self._cov):
                return f"depth ~{self._cov[i]:.1f} at base {self.canvas.base_at(x):,}"
        r = self._read_at(x, y)
        if r is None:
            base = self.canvas.base_at(x)
            for pos, ref, alt, depth, frac in self._columns:
                if pos == base:
                    return f"base {pos:,}: {ref} > {alt} in {frac * 100:.0f}% of {depth} reads"
            return ""
        base = self.canvas.base_at(x)
        extra = ""
        for pos, b in r.aligned_pairs():
            if pos == base:
                q = r.base_quality(pos)
                ref = self.doc.sequence.sub(pos, pos).upper() if self.doc.sequence is not None and pos <= self.doc.length else "?"
                extra = f"\nbase {pos:,}: read {b} reference {ref}" + (f" (quality {q})" if q is not None else "")
                break
        return self.read_info(r).replace("  ", "\n", 1) + extra

    def clicked(self, x, y, modifiers):
        r = self._read_at(x, y)
        if r is None:
            if self.selected_reads and not (modifiers & Qt.ShiftModifier):
                self.selected_reads = []
                self.doc.set_selection_note("")
                self.area.update()
            return
        if modifiers & Qt.ShiftModifier:
            if any(s is r for s in self.selected_reads):
                self.selected_reads = [s for s in self.selected_reads if s is not r]
            else:
                self.selected_reads.append(r)
        else:
            self.selected_reads = [r]
        self.select_reads(self.selected_reads)

    def select_reads(self, reads) -> None:
        """Select reads: their bases become the selection (as in BamView) and
        the first read's details go to the selection line."""
        self.selected_reads = list(reads)
        if not reads:
            self.doc.set_selection_note("")
            self.area.update()
            return
        lo, hi = min(r.start for r in reads), max(r.end for r in reads)
        self.doc.select_range(lo, hi, -1 if all(r.is_reverse for r in reads) else 1)
        note = self.read_info(reads[0]) if len(reads) == 1 else f"{len(reads)} reads selected ({reads[0].name}, ...)"
        self.doc.set_selection_note(note)
        self.area.update()

    def double_clicked(self, x, y):
        r = self._read_at(x, y)
        if r is not None:
            self.select_reads([r])
            self.doc.goto(r.start, r.end)

    # ---- right-click menu (Artemis BamView) --------------------------------------
    def context_menu(self, m: QMenu, x: float, y: float) -> None:
        win = self.window()
        if hasattr(win, "add_track_dialog"):
            m.addAction("Add BAM / VCF…", win.add_track_dialog)
        r = self._read_at(x, y)
        if r is not None:
            m.addAction(f"Select read {r.name}", lambda: self.select_reads([r]))
            if r.is_paired and r.mate_start:
                m.addAction("Go to mate", lambda: self.goto_mate(r))
        if self.selected_reads:
            m.addAction("Copy selected read names", self.copy_read_names)
        m.addSeparator()
        views = m.addMenu("Views")
        g = QActionGroup(views)
        for key, label in self.VIEWS.items():
            a = QAction(label, views, checkable=True, checked=self.view == key)
            a.triggered.connect(lambda _=False, k=key: self.set_view(k))
            g.addAction(a)
            views.addAction(a)
        colour = m.addMenu("Colour By")
        g = QActionGroup(colour)
        for key, label in self.COLOUR_BY.items():
            a = QAction(label, colour, checkable=True, checked=self.colour_by == key)
            a.triggered.connect(lambda _=False, k=key: (setattr(self, "colour_by", k), self.area.update()))
            g.addAction(a)
            colour.addAction(a)
        show = m.addMenu("Show")
        for attr, label in (("show_orientation", "Orientation"), ("show_snps", "SNP marks"), ("mark_insertions", "Mark Insertions"),
                            ("show_variant_columns", "SNP columns (reads that differ from the reference)")):
            a = QAction(label, show, checkable=True, checked=getattr(self, attr))
            a.toggled.connect(lambda on, at=attr: (setattr(self, at, on), self.area.update()))
            show.addAction(a)
        analyse = m.addMenu("Analyse")
        analyse.addAction("List SNP columns in view…", self.list_variant_columns)
        analyse.addAction("SNP column threshold…", self.ask_variant_fraction)
        m.addSeparator()
        m.addAction("Read Groups…", self.read_groups_dialog)
        m.addAction("Filter Reads…", self.filter_dialog)
        m.addAction("Read Coverage Threshold…", self.ask_coverage_threshold)
        m.addAction("List Reads…", self.list_reads)
        m.addSeparator()
        m.addAction("Remove track", lambda: self.closeRequested.emit(self))

    def set_view(self, view: str) -> None:
        self.view = view
        self.options_changed()

    def goto_mate(self, r) -> None:
        if r.mate_start:
            self.doc.goto(r.mate_start, r.mate_start + max(0, r.end - r.start))
            self._ensure_reads(int(self.canvas.start), self.canvas.end)
            mates = [m for m in self._reads if m.name == r.name and m is not r]
            if mates:
                self.select_reads(mates[:1])

    def copy_read_names(self) -> None:
        from PySide6.QtWidgets import QApplication

        QApplication.clipboard().setText("\n".join(r.name for r in self.selected_reads))

    def ask_coverage_threshold(self) -> None:
        v, ok = QInputDialog.getInt(self, "Read Coverage Threshold", "Mark coverage below this depth in red (0 = off):",
                                    self.coverage_threshold, 0, 1_000_000)
        if ok:
            self.coverage_threshold = v
            self.area.update()

    def ask_variant_fraction(self) -> None:
        v, ok = QInputDialog.getDouble(self, "SNP columns", "Mark columns where at least this % of reads differ:",
                                       self.variant_fraction * 100, 1, 100, 0)
        if ok:
            self.variant_fraction = v / 100
            self._columns_key = None
            self.area.update()

    def read_groups_dialog(self) -> QDialog | None:
        groups = self.bam.read_groups
        dlg = QDialog(self)
        dlg.setWindowTitle("Read Groups")
        lay = QVBoxLayout(dlg)
        if not groups:
            lay.addWidget(QLabel("This BAM file has no read groups (@RG lines)."))
        lst = QListWidget()
        for g in groups:
            it = QListWidgetItem(g)
            it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
            it.setCheckState(Qt.Unchecked if g in self.hidden_read_groups else Qt.Checked)
            lst.addItem(it)
        lay.addWidget(lst)
        box = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        lay.addWidget(box)

        def ok():
            self.hidden_read_groups = {lst.item(i).text() for i in range(lst.count()) if lst.item(i).checkState() != Qt.Checked}
            self.options_changed()
            dlg.accept()

        box.accepted.connect(ok)
        box.rejected.connect(dlg.reject)
        dlg.list = lst
        dlg.show()
        return dlg

    def filter_dialog(self) -> QDialog:
        dlg = QDialog(self)
        dlg.setWindowTitle("Filter Reads")
        form = QFormLayout(dlg)
        mapq = QSpinBox()
        mapq.setRange(0, 255)
        mapq.setValue(self.min_mapq)
        boxes = {}
        form.addRow("Minimum mapping quality:", mapq)
        for attr, label in (("hide_duplicates", "Hide duplicate reads"), ("hide_secondary", "Hide secondary / supplementary alignments"),
                            ("hide_qc_fail", "Hide reads failing QC"), ("proper_pairs_only", "Show only properly paired reads")):
            cb = QCheckBox(label, checked=getattr(self, attr))
            boxes[attr] = cb
            form.addRow(cb)
        box = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        form.addRow(box)

        def ok():
            self.min_mapq = mapq.value()
            for attr, cb in boxes.items():
                setattr(self, attr, cb.isChecked())
            self.options_changed()
            dlg.accept()

        box.accepted.connect(ok)
        box.rejected.connect(dlg.reject)
        dlg.mapq, dlg.boxes, dlg.ok = mapq, boxes, ok
        dlg.show()
        return dlg

    def _table_dialog(self, title: str, cols, rows, on_pick) -> QDialog:
        dlg = QDialog(self)
        dlg.setWindowTitle(title)
        t = QTableWidget(len(rows), len(cols), dlg)
        t.setHorizontalHeaderLabels(cols)
        for i, row in enumerate(rows):
            for j, v in enumerate(row):
                it = QTableWidgetItem(str(v))
                it.setFlags(it.flags() & ~Qt.ItemIsEditable)
                t.setItem(i, j, it)
        t.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        t.horizontalHeader().setStretchLastSection(True)
        t.setSelectionBehavior(QTableWidget.SelectRows)
        t.cellClicked.connect(lambda r, _c: on_pick(r))
        lay = QVBoxLayout(dlg)
        lay.addWidget(QLabel(f"{len(rows):,} rows. Click a row to select it."))
        lay.addWidget(t)
        dlg.table = t
        dlg.resize(820, 420)
        dlg.show()
        return dlg

    def list_reads(self) -> QDialog:
        """List Reads: the reads in view, click one to select it."""
        c = self.canvas
        start, end = int(c.start), c.end
        self._ensure_reads(start, end)
        reads = [r for r in self._reads if r.end >= start and r.start <= end][:5000]
        rows = [(r.name, r.start, r.end, "-" if r.is_reverse else "+", r.mapq, r.cigar_string, r.read_group or "", r.flag) for r in reads]
        return self._table_dialog(f"Reads in {start:,}..{end:,}", ("Name", "Start", "End", "Strand", "MAPQ", "CIGAR", "Read group", "Flag"),
                                  rows, lambda i: self.select_reads([reads[i]]))

    def list_variant_columns(self) -> QDialog:
        c = self.canvas
        start, end = max(1, int(c.start)), min(self.doc.length, c.end)
        cols = self.variant_columns(start, end) if end - start <= self.max_read_span else []
        rows = [(pos, ref, alt, depth, f"{frac * 100:.0f}%") for pos, ref, alt, depth, frac in cols]

        def pick(i):
            pos = cols[i][0]
            self.doc.select_range(pos, pos)
            self.doc.goto(pos, pos)

        return self._table_dialog(f"SNP columns in {start:,}..{end:,} (≥{self.variant_fraction * 100:.0f}% of reads differ)",
                                  ("Position", "Reference", "Read base", "Depth", "Reads differing"), rows, pick)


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
