"""The Artemis main window: overview + base view + plots + feature list."""

from __future__ import annotations

import os
import sys

from PySide6.QtCore import Qt
from PySide6.QtCore import QUrl
from PySide6.QtGui import QAction, QActionGroup, QDesktopServices, QFont, QKeySequence
from PySide6.QtWidgets import (
    QApplication, QCheckBox, QFileDialog, QHBoxLayout, QInputDialog, QLabel, QMainWindow, QMenu, QMessageBox, QProgressDialog, QSplitter,
    QVBoxLayout, QWidget,
)

from .. import __version__
from ..codon import available_codes
from ..entry import Entry, EntryGroup
from ..feature import Feature
from ..io import ParseError, load, read, write
from ..location import Location
from .dialogs import FeatureEditor, GotoFeaturePositionDialog, Navigator, OrfDialog, SequenceViewer, TextViewer
from .document import Document
from .feature_display import FeatureDisplay
from .feature_list import FeatureList
from .blast_dialog import BlastDialog, BlastWorker, HitsDialog, add_hits_entry
from .plots import PLOTS, FeaturePlotDialog, GraphPanel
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
        self.graphs = GraphPanel(d, self.overview.canvas)
        self.plot = self.graphs.plots["gc"]
        for kind, a in self._graph_actions.items():
            self.graphs.show_plot(kind, a.isChecked())
        self.features = FeatureList(d)
        top = QWidget()
        tl = QVBoxLayout(top)
        tl.setContentsMargins(0, 0, 0, 0)
        tl.setSpacing(2)
        # Artemis's entry bar (one checkbox per entry) and selection line.
        self.entry_bar = QWidget()
        self._entry_layout = QHBoxLayout(self.entry_bar)
        self._entry_layout.setContentsMargins(4, 0, 4, 0)
        self._entry_boxes: dict[int, QCheckBox] = {}
        self._entry_layout.addStretch(1)
        self.selection_info = QLabel()
        self.selection_info.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self.selection_info.setStyleSheet("QLabel { background: #ffffd0; padding: 2px 4px; }")
        tl.addWidget(self.entry_bar)
        tl.addWidget(self.selection_info)
        tl.addWidget(self.graphs)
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
        d.featuresChanged.connect(self._sync_entry_bar)
        d.featuresChanged.connect(self._status)
        self._sync_entry_bar()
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
        self._act(m, "Open AC&T comparison…", self.open_act)
        self._act(m, "Read BLAST tabular results…", self.read_blast_dialog)
        m.addSeparator()
        self._act(m, "&Save default entry", self.save, QKeySequence.Save)
        self._act(m, "Save default entry &as…", self.save_as, QKeySequence.SaveAs)
        self.save_entry_menu = m.addMenu("Save an Entry As")
        self.save_entry_menu.aboutToShow.connect(self._fill_save_entry_menu)
        self._act(m, "Save all entries", self.save_all)
        m.addSeparator()
        w = m.addMenu("&Write")
        self._act(w, "Bases of selection (FASTA)…", lambda: self.write_selection("bases"))
        self._act(w, "Amino acids of selection (FASTA)…", lambda: self.write_selection("aa"))
        self._act(w, "Upstream bases of selection…", lambda: self.write_flank(upstream=True))
        self._act(w, "Downstream bases of selection…", lambda: self.write_flank(upstream=False))
        m.addSeparator()
        self._act(m, "&Quit", self.close, QKeySequence.Quit)

        m = mb.addMenu("&Edit")
        self.a_undo = self._act(m, "&Undo", self.undo, QKeySequence.Undo)
        self.a_redo = self._act(m, "&Redo", self.redo, QKeySequence.Redo)
        m.aboutToShow.connect(self._sync_undo)
        m.addSeparator()
        self._act(m, "&Copy bases of selection", lambda: self.copy_selection("bases"), QKeySequence.Copy)
        self._act(m, "Copy &amino acids of selection", lambda: self.copy_selection("aa"), "Ctrl+Shift+C")
        m.addSeparator()
        self._act(m, "&Edit selected feature…", lambda: self.doc and self.doc.selected and self.edit_feature(self.doc.selected[0]), "Ctrl+E")
        self._act(m, "&Delete selected features", self.delete_selected, QKeySequence.Delete)
        self._act(m, "Reverse and complement selected features", self.flip_selected)
        self.copy_to_menu = m.addMenu("Copy selected features to")
        self.copy_to_menu.aboutToShow.connect(lambda: self._fill_entry_menu(self.copy_to_menu, False))
        self.move_to_menu = m.addMenu("Move selected features to")
        self.move_to_menu.aboutToShow.connect(lambda: self._fill_entry_menu(self.move_to_menu, True))
        m.addSeparator()
        self._act(m, "Subsequence (and Features)", self.subsequence_window)
        self._act(m, "Insert bases at selection…", self.insert_bases)

        m = mb.addMenu("&Create")
        self._act(m, "&New feature from selected bases…", self.new_feature, "Ctrl+K")
        self._act(m, "New &entry", self.new_entry)
        self._act(m, "Mark &open reading frames…", self.mark_orfs)

        m = mb.addMenu("&View")
        self._act(m, "&Bases of selection…", lambda: self.view_selection("bases"), "Ctrl+Shift+B")
        self._act(m, "&Amino acids of selection…", lambda: self.view_selection("aa"), "Ctrl+Shift+A")
        self._act(m, "&Selection (EMBL format)…", self.view_selection_embl, "Ctrl+Shift+E")
        self._act(m, "&Feature plots…", self.feature_plots)
        self._act(m, "&Circular plot (DNAPlotter)…", self.circular_plot)
        m.addSeparator()
        self._act(m, "Zoom to selection", self.zoom_to_selection)
        self._act(m, "Zoom overview to whole sequence", lambda: self.doc and self.overview.canvas.show_all())
        self._act(m, "Zoom base view to bases", lambda: self.doc and self.detail.canvas.set_view(self.detail.canvas.start, 1 / 9))
        m.addSeparator()
        self.a_stops = self._act(m, "Show stop codons", self._toggle("show_stop_codons"), checkable=True, checked=True)
        self.a_starts = self._act(m, "Show start codons", self._toggle("show_start_codons"), checkable=True)
        self.a_labels = self._act(m, "Show feature labels", self._toggle("show_labels"), checkable=True, checked=True)
        self.a_source = self._act(m, "Show source features", self._toggle("show_source_features"), checkable=True)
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
        web = m.addMenu("NCBI BLAST in web browser")
        for prog, what in (("blastn", "bases of selection vs nucleotides"), ("blastx", "bases of selection vs proteins"),
                           ("tblastx", "translated bases vs translated nucleotides"), ("blastp", "amino acids of selection vs proteins")):
            self._act(web, f"{prog} ({what})", lambda _=False, p=prog: self.web_blast(p))

        m = mb.addMenu("&Graph")
        self._graph_actions = {}
        for kind, (title, _, _) in PLOTS.items():
            self._graph_actions[kind] = self._act(m, title, lambda on, k=kind: self.doc and self.graphs.show_plot(k, on), checkable=True, checked=kind == "gc")
        m.aboutToShow.connect(self._sync_graph_menu)
        m.addSeparator()
        self._act(m, "Set the window size of the GC graph…", self.set_window)

        m = mb.addMenu("&Goto")
        self._act(m, "&Navigator…", self.navigator, "Ctrl+G")
        self._act(m, "Start of selection", lambda: self._goto_sel(True), "Ctrl+Left")
        self._act(m, "End of selection", lambda: self._goto_sel(False), "Ctrl+Right")
        self._act(m, "Feature start", lambda: self._goto_feature_end(True))
        self._act(m, "Feature end", lambda: self._goto_feature_end(False))
        self._act(m, "Start of sequence", lambda: self.doc and self.doc.goto(1), "Ctrl+Home")
        self._act(m, "End of sequence", lambda: self.doc and self.doc.goto(self.doc.length), "Ctrl+End")
        m.addSeparator()
        self._act(m, "Feature base…", lambda: self.goto_feature_position(False))
        self._act(m, "Feature amino acid…", lambda: self.goto_feature_position(True))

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

    def _sync_entry_bar(self):
        d = self.doc
        if d is None:
            return
        for e in d.group.entries:
            if id(e) in self._entry_boxes:
                continue
            name = e.name if getattr(e, "name", None) else (os.path.basename(e.path) if e.path else "entry")
            cb = QCheckBox(name)
            cb.setChecked(id(e) not in d.hidden_entries)
            cb.setToolTip("Show or hide this entry's features")
            cb.toggled.connect(lambda on, e=e: self.doc.set_entry_visible(e, on))
            cb.setContextMenuPolicy(Qt.CustomContextMenu)
            cb.customContextMenuRequested.connect(lambda pt, e=e, cb=cb: self._entry_menu(e, cb.mapToGlobal(pt)))
            self._entry_layout.insertWidget(self._entry_layout.count() - 1, cb)
            self._entry_boxes[id(e)] = cb
        default = d.group.default_entry
        for e in d.group.entries:
            cb = self._entry_boxes.get(id(e))
            if cb is not None:
                f = cb.font()
                f.setBold(e is default)
                cb.setFont(f)
                cb.setToolTip("Show or hide this entry's features" + (" (default entry: new features go here)" if e is default else "")
                              + ". Right-click for more.")

    def _status(self):
        d = self.doc
        if d is None:
            return
        self.selection_info.setText(d.selection_text())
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
            ctx = d.codon_context(a, b, d.selected_strand)
            if ctx:
                msg += "  " + "; ".join(ctx)
        if getattr(d, "selection_note", ""):
            msg = f"{d.selection_note}   |   {msg}"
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
        self.doc.record_undo()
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
        self.doc.record_undo()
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

    def _need_selection(self) -> bool:
        if self.doc is None or not self.doc.selection_bounds():
            QMessageBox.information(self, "Nothing selected", "Select features (click) or bases (drag along the DNA lines) first.")
            return False
        return True

    def view_selection(self, kind: str = "bases"):
        if not self._need_selection():
            return
        dlg = SequenceViewer(self.doc, kind, self)
        dlg.setAttribute(Qt.WA_DeleteOnClose)
        dlg.show()

    def copy_selection(self, kind: str = "bases") -> str:
        if not self._need_selection():
            return ""
        recs = self.doc.selection_records(kind)
        # one sequence: copy bare sequence; several: FASTA
        text = recs[0][1] if len(recs) == 1 else self.doc.to_fasta(recs)
        QApplication.clipboard().setText(text)
        self.statusBar().showMessage(f"Copied {sum(len(s) for _, s in recs):,} {'aa' if kind == 'aa' else 'bases'} to the clipboard", 5000)
        return text

    def write_selection(self, kind: str = "bases", path: str | None = None, flank: tuple[int, int] = (0, 0)) -> str | None:
        if not self._need_selection():
            return None
        recs = self.doc.selection_records(kind, flank=flank)
        if path is None:
            default = "selection_aa.fasta" if kind == "aa" else "selection.fasta"
            path, _ = QFileDialog.getSaveFileName(self, "Write FASTA", default, "FASTA (*.fasta *.fa *.faa *.fna);;All files (*)")
            if not path:
                return None
        with open(path, "w") as fh:
            fh.write(self.doc.to_fasta(recs))
        self.statusBar().showMessage(f"Wrote {len(recs)} sequence(s) to {path}", 5000)
        return path

    def write_flank(self, upstream: bool):
        if not self._need_selection():
            return
        n, ok = QInputDialog.getInt(self, "Upstream bases" if upstream else "Downstream bases", "Number of bases:", 200, 1, 1_000_000)
        if ok:
            self.write_selection("bases", flank=(n, 0) if upstream else (0, n))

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
        d.record_undo()
        d.featuresChanged.emit()
        self.statusBar().showMessage(f"Marked {len(entry.features):,} open reading frames in a new entry 'ORFs'")

    # ---- undo -------------------------------------------------------------------
    def _close_editors(self):
        for ed in list(self._editors):
            ed.close()

    def undo(self):
        self._close_editors()
        if self.doc and not self.doc.undo():
            self.statusBar().showMessage("Nothing to undo", 4000)
        self._sync_entry_bar_full()

    def redo(self):
        self._close_editors()
        if self.doc and not self.doc.redo():
            self.statusBar().showMessage("Nothing to redo", 4000)
        self._sync_entry_bar_full()

    def _sync_undo(self):
        self.a_undo.setEnabled(bool(self.doc and self.doc.can_undo))
        self.a_redo.setEnabled(bool(self.doc and self.doc.can_redo))

    def _sync_entry_bar_full(self):
        """Rebuild the entry bar (undo can add or remove entries)."""
        if self.doc is None:
            return
        for key, cb in list(self._entry_boxes.items()):
            if not any(id(e) == key for e in self.doc.group.entries):
                cb.setParent(None)
                del self._entry_boxes[key]
        self._sync_entry_bar()
        self._update_title()

    # ---- entries ------------------------------------------------------------
    def _entry_name(self, e: Entry) -> str:
        return e.name or (os.path.basename(e.path) if e.path else "no name")

    def _entry_menu(self, entry: Entry, pos):
        m = QMenu(self)
        m.addAction("Set as default entry", lambda: self.set_default_entry(entry))
        m.addAction("Save entry as…", lambda: self.save_entry_as(entry))
        m.exec(pos)

    def set_default_entry(self, entry: Entry):
        self.doc.group.default_entry = entry
        self._sync_entry_bar()

    def new_entry(self):
        if self.doc is None:
            return None
        e = self.doc.new_entry()
        self.statusBar().showMessage("Created a new empty entry 'no name'. Right-click it in the entry bar to make it the default.", 8000)
        return e

    def _fill_entry_menu(self, menu: QMenu, move: bool):
        menu.clear()
        if self.doc is None:
            return
        for i, e in enumerate(self.doc.group.entries, 1):
            menu.addAction(f"{i}. {self._entry_name(e)}", lambda e=e: self.copy_features_to(e, move))

    def copy_features_to(self, entry: Entry, move: bool = False):
        d = self.doc
        if d is None or not d.selected:
            QMessageBox.information(self, "No features selected", "Select one or more features first.")
            return
        n = len(d.selected)
        d.copy_features_to(list(d.selected), entry, move)
        self.statusBar().showMessage(f"{'Moved' if move else 'Copied'} {n} feature(s) to {self._entry_name(entry)}", 6000)

    def _fill_save_entry_menu(self):
        m = self.save_entry_menu
        m.clear()
        if self.doc is None:
            return
        for i, e in enumerate(self.doc.group.entries, 1):
            m.addAction(f"{i}. {self._entry_name(e)}…", lambda e=e: self.save_entry_as(e))

    def save_entry_as(self, entry: Entry, path: str | None = None, fmt: str | None = None) -> str | None:
        if path is None:
            path, _ = QFileDialog.getSaveFileName(self, f"Save entry {self._entry_name(entry)} as", entry.path or self._entry_name(entry), SAVE_FILTER)
            if not path:
                return None
        try:
            out = self.doc.save_entry(entry, path, fmt)
        except (OSError, ValueError) as err:
            QMessageBox.critical(self, "Save failed", str(err))
            return None
        if entry.name in ("", "no name"):
            entry.name = os.path.basename(path)
            self._entry_boxes[id(entry)].setText(entry.name)
        self._update_title()
        return out

    def save_all(self):
        if self.doc is None:
            return
        for e in self.doc.group.entries:
            if e.path and not e.path.endswith(".gz") and e.format not in ("fasta", "raw"):
                self.doc.save_entry(e)
            elif e.features or e is self.doc.group.default_entry:
                self.save_entry_as(e)
        self._update_title()

    def subsequence_window(self):
        d = self.doc
        if d is None or not (b := d.selection_bounds()):
            QMessageBox.information(self, "Subsequence", "Select a range of bases first (drag along the DNA lines, or use the Navigator).")
            return None
        group = d.subsequence_group(*b)
        w = MainWindow(group)
        w.confirm_close = self.confirm_close
        w.resize(self.size())
        w.setWindowTitle(f"{w.windowTitle()}  [bases {b[0]:,}..{b[1]:,} of {d.title}]")
        w.show()
        self._children = getattr(self, "_children", []) + [w]
        return w

    # ---- view / goto -----------------------------------------------------------
    def view_selection_embl(self):
        if not self._need_selection():
            return None
        dlg = TextViewer("Selection (EMBL format)", self.doc.selection_embl(), self)
        dlg.setAttribute(Qt.WA_DeleteOnClose)
        dlg.show()
        return dlg

    def feature_plots(self):
        d = self.doc
        cds = [f for f in (d.selected if d else []) if f.key in ("CDS", "cds?")]
        if not cds:
            QMessageBox.information(self, "Feature plots", "Select a CDS feature first.")
            return None
        dlg = FeaturePlotDialog(cds[0], self)
        dlg.setAttribute(Qt.WA_DeleteOnClose)
        dlg.show()
        return dlg

    def open_act(self):
        from .act import open_act_dialog

        return open_act_dialog(self)

    def circular_plot(self):
        from .circular import CircularPlotWindow

        if self.doc is None:
            return None
        w = CircularPlotWindow(self.doc, self)
        w.show()
        return w

    def zoom_to_selection(self):
        if self.doc and self.doc.selection_bounds():
            self.detail.canvas.zoom_to_selection()

    def _goto_feature_end(self, start: bool):
        d = self.doc
        if not d or not d.selected:
            return
        f = d.selected[0]
        # Artemis: the start is the first base in reading direction
        forward = f.strand >= 0
        pos = (f.start if forward else f.end) if start else (f.end if forward else f.start)
        d.goto(pos)

    def goto_feature_position(self, amino_acid: bool):
        d = self.doc
        if not d or not d.selected:
            QMessageBox.information(self, "Goto", "Select a feature first.")
            return None
        dlg = GotoFeaturePositionDialog(d, d.selected[0], amino_acid, self)
        dlg.open()
        return dlg

    def _sync_graph_menu(self):
        if self.doc is None:
            return
        for kind, a in self._graph_actions.items():
            a.setChecked(not self.graphs.plots[kind].isHidden())

    def web_blast(self, program: str) -> str | None:
        from ..blast import ncbi_blast_url

        if not self._need_selection():
            return None
        recs = self.doc.selection_records("aa" if program == "blastp" else "bases")
        seq = recs[0][1].rstrip("*") if len(recs) == 1 else self.doc.to_fasta(recs)
        QApplication.clipboard().setText(seq)
        url = ncbi_blast_url(program, seq if len(seq) <= 6000 else "")
        QDesktopServices.openUrl(QUrl(url))
        note = "" if len(seq) <= 6000 else " The sequence is too long for a link: paste it into the query box."
        self.statusBar().showMessage(f"Opened NCBI {program}; the query is also on the clipboard.{note}", 10000)
        return url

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


def app_icon():
    from importlib.resources import files

    from PySide6.QtGui import QIcon

    res = files("artemis_genome") / "resources"
    icon = QIcon(str(res / "artemis.svg"))
    if icon.isNull():
        icon = QIcon(str(res / "artemis-256.png"))
    return icon


class ArtemisApplication(QApplication):
    """Handles macOS "open file" events (double-clicking an .embl/.gbk/... file
    or dropping one on the Dock icon)."""

    def __init__(self, argv):
        super().__init__(argv)
        self.windows: list[MainWindow] = []
        self.pending: list[str] = []

    def event(self, e):
        from PySide6.QtCore import QEvent

        if e.type() == QEvent.FileOpen:
            path = e.file()
            if path:
                self.open_file(path)
            return True
        return super().event(e)

    def open_file(self, path: str) -> None:
        if not self.windows:
            self.pending.append(path)
            return
        w = self.windows[-1]
        if w.doc is None:
            w.open_path(path)
        elif is_track_file(path):
            w.add_track(path)
        else:
            new = MainWindow()
            new.setWindowIcon(self.windowIcon())
            self.windows.append(new)
            new.open_path(path)
            new.show()


def run(paths: list[str] | None = None, mode: str = "artemis") -> int:
    """Start the app. ``mode`` 'act' opens ACT with ``seq comp seq ...``;
    'dnaplotter' opens the circular plot of the first file."""
    app = QApplication.instance()
    if app is None:
        app = ArtemisApplication(sys.argv[:1])
    app.setApplicationName("Artemis")
    app.setApplicationDisplayName("Artemis")
    app.setOrganizationName("artemis-genome")
    app.setApplicationVersion(__version__)
    app.setWindowIcon(app_icon())
    if mode == "act":
        from .act import build_act, open_act_dialog

        aw = build_act(paths) if paths else open_act_dialog(None)
        if aw is None:
            return 0
        aw.show()
        return app.exec()
    w = MainWindow()
    if isinstance(app, ArtemisApplication):
        app.windows.append(w)
        app.processEvents()  # receive a FileOpen event sent at launch (macOS)
        paths = list(paths or []) + app.pending
        app.pending.clear()
    if paths:
        w.open_path(paths[0], *paths[1:])
    if mode == "dnaplotter" and w.doc is not None:
        cw = w.circular_plot()
        cw.setParent(None)
        cw.show()
        w._plot_window = cw
        return app.exec()
    w.show()
    if os.environ.get("ARTEMIS_SMOKE_TEST"):  # used by CI to check frozen builds start
        from PySide6.QtCore import QTimer

        def report():
            d = w.doc
            print(f"ARTEMIS OK {__version__} " + (f"{d.title} {d.length} bp {len(d.group.features)} features" if d else "no file"), flush=True)
            app.quit()

        QTimer.singleShot(300, report)
    return app.exec()
