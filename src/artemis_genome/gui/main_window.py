"""The Artemis main window: overview + base view + plots + feature list."""

from __future__ import annotations

import os

from PySide6.QtCore import Qt
from PySide6.QtGui import QAction, QActionGroup, QKeySequence
from PySide6.QtWidgets import (
    QApplication, QFileDialog, QInputDialog, QLabel, QMainWindow, QMessageBox, QProgressDialog, QSplitter,
    QVBoxLayout, QWidget,
)

from .. import __version__
from ..codon import available_codes
from ..entry import Entry, EntryGroup
from ..feature import Feature
from ..io import ParseError, load, read, write
from ..location import Location
from .dialogs import FeatureEditor, Navigator, OrfDialog
from .document import Document
from .feature_display import FeatureDisplay
from .feature_list import FeatureList
from .blast_dialog import BlastDialog, BlastWorker, HitsDialog, add_hits_entry
from .plots import PLOTS, PlotWidget
from .tracks import TrackPanel, is_track_file

TRACK_FILTER = "Reads and variants (*.bam *.vcf *.vcf.gz *.vcf.bgz);;All files (*)"
OPEN_FILTER = "Sequence and feature files (*.embl *.gbk *.gb *.genbank *.gff *.gff3 *.fa *.fasta *.fna *.seq *.tab *.gz);;All files (*)"
SAVE_FILTER = "EMBL (*.embl);;GenBank (*.gbk);;GFF3 (*.gff3);;FASTA (*.fasta)"


class MainWindow(QMainWindow):
    def __init__(self, group: EntryGroup | None = None):
        super().__init__()
        self.doc: Document | None = None
        self.confirm_close = True  # ask before closing with unsaved changes
        self.resize(1300, 850)
        self._editors: list[FeatureEditor] = []
        self._navigator: Navigator | None = None
        self.setCentralWidget(QLabel("Open a sequence file with File ▸ Open (Ctrl+O)", alignment=Qt.AlignCenter))
        self._build_menus()
        if group is not None:
            self.set_group(group)
        else:
            self._update_title()

    # ---- setup ------------------------------------------------------------
    def set_group(self, group: EntryGroup) -> None:
        self.doc = Document(group, self)
        d = self.doc
        self.overview = FeatureDisplay(d)
        self.overview.canvas.lane_h = 14
        self.detail = FeatureDisplay(d)
        self.plot = PlotWidget(d, self.overview.canvas, "gc")
        self.plot.setVisible(True)
        self.features = FeatureList(d)
        top = QWidget()
        tl = QVBoxLayout(top)
        tl.setContentsMargins(0, 0, 0, 0)
        tl.setSpacing(2)
        tl.addWidget(self.plot)
        tl.addWidget(self.overview, 1)
        self.tracks = TrackPanel(d, self.detail.canvas)
        split = QSplitter(Qt.Vertical)
        split.addWidget(top)
        split.addWidget(self.detail)
        split.addWidget(self.tracks)
        split.addWidget(self.features)
        split.setSizes([300, 220, 0, 250])
        self.splitter = split
        self.setCentralWidget(split)
        for disp in (self.overview, self.detail):
            disp.canvas.editRequested.connect(self.edit_feature)
        self.features.editRequested.connect(self.edit_feature)
        d.gotoRequested.connect(self._goto)
        d.selectionChanged.connect(self._status)
        d.featuresChanged.connect(self._update_title)
        self.overview.canvas.show_all()
        self.detail.canvas.set_view(1, 1 / 9)
        self._sync_table_menu()
        self._update_title()
        self._status()

    def _build_menus(self):
        mb = self.menuBar()
        m = mb.addMenu("&File")
        self._act(m, "&Open…", self.open_dialog, QKeySequence.Open)
        self._act(m, "&Read an entry (add features)…", self.read_entry_dialog, "Ctrl+R")
        self._act(m, "Add &BAM / VCF track…", self.add_track_dialog, "Ctrl+T")
        self._act(m, "Read BLAST tabular results…", self.read_blast_dialog)
        m.addSeparator()
        self._act(m, "&Save default entry", self.save, QKeySequence.Save)
        self._act(m, "Save entry &as…", self.save_as, QKeySequence.SaveAs)
        m.addSeparator()
        self._act(m, "Write selected bases as FASTA…", self.write_selected_bases)
        self._act(m, "Write selected features' amino acids as FASTA…", self.write_selected_proteins)
        m.addSeparator()
        self._act(m, "&Quit", self.close, QKeySequence.Quit)

        m = mb.addMenu("&Edit")
        self._act(m, "&Edit selected feature…", lambda: self.doc and self.doc.selected and self.edit_feature(self.doc.selected[0]), "Ctrl+E")
        self._act(m, "&Delete selected features", self.delete_selected, QKeySequence.Delete)
        self._act(m, "Reverse and complement selected features", self.flip_selected)
        m.addSeparator()
        self._act(m, "Insert bases at selection…", self.insert_bases)

        m = mb.addMenu("&Create")
        self._act(m, "&New feature from selected bases…", self.new_feature, "Ctrl+K")
        self._act(m, "Mark &open reading frames…", self.mark_orfs)

        m = mb.addMenu("&View")
        self._act(m, "Zoom overview to whole sequence", lambda: self.doc and self.overview.canvas.show_all())
        self._act(m, "Zoom base view to bases", lambda: self.doc and self.detail.canvas.set_view(self.detail.canvas.start, 1 / 9))
        m.addSeparator()
        self.a_stops = self._act(m, "Show stop codons", self._toggle("show_stop_codons"), checkable=True, checked=True)
        self.a_starts = self._act(m, "Show start codons", self._toggle("show_start_codons"), checkable=True)
        self.a_labels = self._act(m, "Show feature labels", self._toggle("show_labels"), checkable=True, checked=True)
        self.table_menu = m.addMenu("Genetic code")
        self._table_group = QActionGroup(self)
        for tid, name in available_codes().items():
            a = QAction(f"{tid}. {name}", self, checkable=True)
            a.setData(tid)
            a.triggered.connect(lambda _=False, t=tid: self.doc and self.doc.set_translation_table(t))
            self._table_group.addAction(a)
            self.table_menu.addAction(a)

        m = mb.addMenu("&Run")
        self._act(m, "&BLAST…", self.run_blast, "Ctrl+B")

        m = mb.addMenu("&Graph")
        g = QActionGroup(self)
        for kind, (title, _, _) in PLOTS.items():
            a = self._act(m, title, lambda _=False, k=kind: self.doc and (self.plot.setVisible(True), self.plot.set_kind(k)), checkable=True, checked=kind == "gc")
            g.addAction(a)
        m.addSeparator()
        self._act(m, "Set window size…", self.set_window)
        self._act(m, "Hide graph", lambda: self.doc and self.plot.setVisible(not self.plot.isVisible()))

        m = mb.addMenu("&Goto")
        self._act(m, "&Navigator…", self.navigator, "Ctrl+G")
        self._act(m, "Start of selection", lambda: self._goto_sel(True), "Ctrl+Left")
        self._act(m, "End of selection", lambda: self._goto_sel(False), "Ctrl+Right")
        self._act(m, "Start of sequence", lambda: self.doc and self.doc.goto(1), "Ctrl+Home")
        self._act(m, "End of sequence", lambda: self.doc and self.doc.goto(self.doc.length), "Ctrl+End")

        m = mb.addMenu("&Help")
        self._act(m, "About", self.about)

    def _act(self, menu, text, slot, shortcut=None, checkable=False, checked=False):
        a = QAction(text, self, checkable=checkable)
        if checkable:
            a.setChecked(checked)
        if shortcut:
            a.setShortcut(QKeySequence(shortcut))
        a.triggered.connect(slot)
        menu.addAction(a)
        return a

    def _toggle(self, attr):
        def f(on):
            if self.doc:
                setattr(self.doc, attr, on)
                self.doc.optionsChanged.emit()
        return f

    def _sync_table_menu(self):
        for a in self._table_group.actions():
            a.setChecked(a.data() == self.doc.translation_table)

    def _update_title(self):
        if self.doc is None:
            self.setWindowTitle(f"Artemis {__version__}")
            return
        star = "*" if self.doc.modified else ""
        e = self.doc.group.default_entry
        path = os.path.basename(e.path) if e and e.path else ""
        self.setWindowTitle(f"{star}{self.doc.title} ({path}) - Artemis {__version__}")

    def _status(self):
        d = self.doc
        if d is None:
            return
        msg = f"{d.length:,} bases, {len(d.group.features):,} features, genetic code {d.translation_table}"
        if d.selected:
            f = d.selected[0]
            msg = f"Selected: {f.key} {f.label} {f.location}  ({f.length:,} bp)" + (f" + {len(d.selected) - 1} more" if len(d.selected) > 1 else "")
            if f.key == "CDS" and d.sequence is not None:
                try:
                    msg += f"  {len(f.translate()):,} aa"
                except (IndexError, ValueError):
                    pass
        elif d.selected_range:
            a, b = d.selected_range
            gc = d.sequence.gc_content(a, b) * 100
            msg = f"Selected bases {a:,}..{b:,} ({b - a + 1:,} bp, GC {gc:.1f}%)"
        self.statusBar().showMessage(msg)

    def _goto(self, start, end):
        self.detail.canvas.centre_on(start, end)
        oc = self.overview.canvas
        if start < oc.start or end > oc.end:
            oc.centre_on(start, end)

    def _goto_sel(self, start):
        if self.doc and (b := self.doc.selection_bounds()):
            pos = b[0] if start else b[1]
            self.doc.goto(pos)

    # ---- file actions ---------------------------------------------------------
    def open_path(self, path: str, *extra: str) -> None:
        tracks = [p for p in extra if is_track_file(p)]
        extra = tuple(p for p in extra if not is_track_file(p))
        try:
            entry = load(path)
            group = EntryGroup([entry])
            for p in extra:
                for e in read(p):
                    if e.sequence is not None and len(e.sequence) != entry.length:
                        e.sequence = None
                    group.add(e)
        except (OSError, ParseError, ValueError) as e:
            QMessageBox.critical(self, "Could not open file", f"{path}\n\n{e}")
            return
        if entry.sequence is None:
            QMessageBox.warning(self, "No sequence", f"{path} contains features but no sequence. Open a sequence file first, then use File ▸ Read an entry.")
        self.set_group(group)
        for t in tracks:
            self.add_track(t)

    def add_track(self, path: str) -> bool:
        if self.doc is None:
            return False
        try:
            self.tracks.add_file(path)
        except (OSError, ValueError) as e:
            QMessageBox.critical(self, "Could not add track", f"{path}\n\n{e}")
            return False
        sizes = self.splitter.sizes()
        if sizes[2] < 150:
            sizes[2] = max(200, sum(sizes) // 3)
            self.splitter.setSizes(sizes)
        return True

    def add_track_dialog(self):
        if self.doc is None:
            return self.open_dialog()
        paths, _ = QFileDialog.getOpenFileNames(self, "Add BAM / VCF track", "", TRACK_FILTER)
        for p in paths:
            self.add_track(p)

    def read_blast_dialog(self):
        from ..blast import BlastError, hits_to_features, parse_tabular

        if self.doc is None:
            return
        path, _ = QFileDialog.getOpenFileName(self, "Read BLAST tabular results (-outfmt 6 / -m 8)", "", "BLAST tabular (*.blast *.tsv *.m8 *.tab *.txt);;All files (*)")
        if not path:
            return
        try:
            hits = parse_tabular(path)
        except (OSError, BlastError, ValueError) as e:
            QMessageBox.critical(self, "Could not read BLAST results", str(e))
            return
        name = self.doc.title
        side = "subject" if any(h.subject == name for h in hits) and not any(h.query == name for h in hits) else "query"
        hits = [h for h in hits if max(h.qstart, h.qend) <= self.doc.length] if side == "query" else hits
        entry = Entry(os.path.basename(path), format="embl")
        for f in hits_to_features(hits, side=side, program="blast"):
            entry.add(f)
        self.doc.group.add(entry)
        self.doc.featuresChanged.emit()
        self.statusBar().showMessage(f"Read {len(entry.features):,} BLAST hits as features (genome taken as the {side})")

    def run_blast(self):
        if self.doc is None or self.doc.sequence is None:
            return
        dlg = BlastDialog(self.doc, self)
        if dlg.exec() != BlastDialog.Accepted:
            return
        job, info = dlg.prepared
        progress = QProgressDialog(f"Running {info['program']}…", "Cancel", 0, 0, self)
        progress.setWindowTitle("BLAST")
        progress.setMinimumDuration(0)
        worker = BlastWorker(job, self)
        self._blast_worker = worker

        def done(hits):
            progress.close()
            entry = add_hits_entry(self.doc, hits, info)
            self.statusBar().showMessage(f"{info['program']}: {len(hits):,} hits")
            HitsDialog(self.doc, entry, hits, self).show()

        def failed(msg):
            progress.close()
            if not progress.wasCanceled():
                QMessageBox.critical(self, "BLAST failed", msg)

        worker.done.connect(done)
        worker.failed.connect(failed)
        progress.canceled.connect(job.cancel)
        job.start()
        worker.start()

    def open_dialog(self):
        path, _ = QFileDialog.getOpenFileName(self, "Open sequence file", "", OPEN_FILTER)
        if path:
            if is_track_file(path):
                QMessageBox.information(self, "Open", "Open the genome sequence first, then add BAM/VCF files with File ▸ Add BAM / VCF track.")
                return
            self.open_path(path)

    def read_entry_dialog(self):
        if self.doc is None:
            return self.open_dialog()
        path, _ = QFileDialog.getOpenFileName(self, "Read an entry", "", OPEN_FILTER)
        if not path:
            return
        try:
            for e in read(path):
                if e.sequence is not None and len(e.sequence) != self.doc.length:
                    e.sequence = None
                self.doc.group.add(e)
        except (OSError, ParseError, ValueError) as e:
            QMessageBox.critical(self, "Could not read entry", str(e))
            return
        self.doc.featuresChanged.emit()

    def save(self):
        if self.doc is None:
            return
        e = self.doc.group.default_entry
        if not e.path or e.path.endswith(".gz") or e.format in ("fasta", "raw"):
            return self.save_as()
        try:
            self.doc.save_entry(e)
        except (OSError, ValueError) as err:
            QMessageBox.critical(self, "Save failed", str(err))
        self._update_title()

    def save_as(self):
        if self.doc is None:
            return
        e = self.doc.group.default_entry
        path, flt = QFileDialog.getSaveFileName(self, "Save entry as", e.path or e.name, SAVE_FILTER)
        if not path:
            return
        try:
            self.doc.save_entry(e, path)
        except (OSError, ValueError) as err:
            QMessageBox.critical(self, "Save failed", str(err))
        self._update_title()

    def write_selected_bases(self):
        d = self.doc
        if d is None or not (b := d.selection_bounds()):
            return
        path, _ = QFileDialog.getSaveFileName(self, "Write bases", "selection.fasta", "FASTA (*.fasta *.fa)")
        if not path:
            return
        if d.selected:
            entries = [Entry(f.label, [], f.bases()) for f in d.selected]
        else:
            entries = [Entry(f"{d.title}:{b[0]}-{b[1]}", [], d.sequence.sub(*b))]
        write(entries, path, "fasta")

    def write_selected_proteins(self):
        d = self.doc
        if d is None or not d.selected:
            return
        path, _ = QFileDialog.getSaveFileName(self, "Write amino acids", "proteins.fasta", "FASTA (*.fasta *.fa)")
        if not path:
            return
        with open(path, "w") as fh:
            for f in d.selected:
                prot = f.translate()
                fh.write(f">{f.label}\n" + "\n".join(prot[i : i + 60] for i in range(0, len(prot), 60)) + "\n")

    # ---- editing actions --------------------------------------------------------
    def edit_feature(self, feature: Feature):
        ed = FeatureEditor(self.doc, feature, self)
        ed.finished.connect(lambda _: self._editors.remove(ed) if ed in self._editors else None)
        self._editors.append(ed)
        ed.show()

    def delete_selected(self):
        if self.doc and self.doc.selected:
            n = len(self.doc.selected)
            if QMessageBox.question(self, "Delete", f"Delete {n} selected feature(s)?") == QMessageBox.Yes:
                self.doc.delete_features(list(self.doc.selected))

    def flip_selected(self):
        if self.doc and self.doc.selected:
            for f in self.doc.selected:
                f.location = f.location.complemented()
                self.doc.feature_edited(f)

    def new_feature(self):
        d = self.doc
        if d is None:
            return
        if not d.selection_bounds():
            QMessageBox.information(self, "New feature", "Drag across the DNA lines to select bases first.")
            return
        f = d.new_feature_from_selection("misc_feature")
        self.edit_feature(f)

    def insert_bases(self):
        d = self.doc
        if d is None or not (b := d.selection_bounds()):
            QMessageBox.information(self, "Insert bases", "Select a base first; bases are inserted before it.")
            return
        text, ok = QInputDialog.getText(self, "Insert bases", f"Bases to insert before position {b[0]:,}:")
        if ok and text.strip():
            if set(text.lower().strip()) - set("acgtnrykmswbdhv \n"):
                QMessageBox.warning(self, "Insert bases", "Only IUPAC nucleotide letters are allowed.")
                return
            d.insert_bases(b[0], text)

    def mark_orfs(self):
        d = self.doc
        if d is None or d.sequence is None:
            return
        dlg = OrfDialog(self)
        if dlg.exec() != OrfDialog.Accepted:
            return
        entry = Entry("ORFs", format="embl")
        for i, orf in enumerate(d.sequence.orfs(dlg.min_len.value(), d.translation_table), 1):
            entry.add(Feature("CDS", Location.simple(orf.start, orf.end, orf.strand), [("note", f"ORF {orf.frame}"), ("label", f"ORF{i}"), ("colour", "7")]))
        d.group.add(entry)
        d.featuresChanged.emit()
        self.statusBar().showMessage(f"Marked {len(entry.features):,} open reading frames in a new entry 'ORFs'")

    # ---- misc ------------------------------------------------------------
    def set_window(self):
        if self.doc is None:
            return
        v, ok = QInputDialog.getInt(self, "Window size", "Window size (bases):", self.plot.window, 3, 100000)
        if ok:
            self.plot.set_window(v)

    def navigator(self):
        if self.doc is None:
            return
        if self._navigator is None or self._navigator.doc is not self.doc:
            self._navigator = Navigator(self.doc, self)
        self._navigator.show()
        self._navigator.raise_()

    def about(self):
        QMessageBox.about(self, "About Artemis", f"<b>artemis-genome {__version__}</b><p>A Python/Qt reimplementation of Artemis, the genome browser and annotation tool from Julian Parkhill's group at the Wellcome Sanger Institute.</p><p>GPL-3.0-or-later.</p>")

    def closeEvent(self, e):
        if self.confirm_close and self.doc and self.doc.modified:
            r = QMessageBox.question(self, "Unsaved changes", "There are unsaved changes. Quit anyway?")
            if r != QMessageBox.Yes:
                e.ignore()
                return
        e.accept()


def run(paths: list[str] | None = None) -> int:
    app = QApplication.instance() or QApplication([])
    app.setApplicationName("Artemis")
    w = MainWindow()
    if paths:
        w.open_path(paths[0], *paths[1:])
    w.show()
    return app.exec()
