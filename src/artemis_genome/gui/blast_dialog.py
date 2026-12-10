"""Run BLAST from the app (Artemis's "Run" menu) and show the hits."""

from __future__ import annotations

from PySide6.QtCore import QThread, Qt, Signal
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QButtonGroup, QCheckBox, QComboBox, QDialog, QDialogButtonBox, QDoubleSpinBox, QFileDialog, QFormLayout,
    QHBoxLayout, QHeaderView, QLabel, QLineEdit, QMessageBox, QPlainTextEdit, QProgressDialog, QPushButton,
    QRadioButton, QSpinBox, QSplitter, QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget,
)

from ..blast import (
    PROGRAMS, REMOTE_DATABASES, BlastError, BlastHit, BlastJob, available_programs, hits_to_features,
)
from ..entry import Entry
from ..location import Segment
from .document import Document

PROGRAMS_FOR = {
    "features": ("blastn", "blastx", "tblastx", "blastp"),
    "bases": ("blastn", "blastx", "tblastx"),
    "paste": ("blastn", "tblastn", "tblastx"),
}


class BlastDialog(QDialog):
    """Collects the settings and builds the query; ``job()`` returns a ready BlastJob."""

    def __init__(self, doc: Document, parent=None):
        super().__init__(parent)
        self.doc = doc
        self.setWindowTitle("Run BLAST")
        self.resize(560, 480)
        self.found = available_programs()
        self.src_features = QRadioButton(f"Selected features ({len(doc.selected)})")
        self.src_bases = QRadioButton("Selected bases")
        self.src_paste = QRadioButton("Search this genome with a query sequence (FASTA or plain):")
        group = QButtonGroup(self)
        for b in (self.src_features, self.src_bases, self.src_paste):
            group.addButton(b)
            b.toggled.connect(self._source_changed)
        self.paste = QPlainTextEdit()
        self.paste.setPlaceholderText(">my_query\nMKV... or ACGT...")
        self.program = QComboBox()
        self.db = QLineEdit()
        self.db.setPlaceholderText("path to a BLAST database (makeblastdb), e.g. /data/blastdb/swissprot")
        browse = QPushButton("Browse…")
        browse.clicked.connect(self._browse)
        self.remote = QCheckBox("Search NCBI's servers (-remote)")
        self.remote_db = QComboBox()
        self.remote_db.addItems(REMOTE_DATABASES)
        self.remote_db.setEditable(True)
        self.remote.toggled.connect(self._remote_toggled)
        self.evalue = QDoubleSpinBox()
        self.evalue.setDecimals(10)
        self.evalue.setRange(1e-10, 1000)
        self.evalue.setValue(1e-5)
        self.max_hits = QSpinBox()
        self.max_hits.setRange(1, 5000)
        self.max_hits.setValue(50)
        self.status = QLabel()
        self.status.setWordWrap(True)
        dbrow = QHBoxLayout()
        dbrow.addWidget(self.db, 1)
        dbrow.addWidget(browse)
        self.db_widget = QWidget()
        self.db_widget.setLayout(dbrow)
        dbrow.setContentsMargins(0, 0, 0, 0)
        form = QFormLayout()
        form.addRow("Program:", self.program)
        form.addRow("Database:", self.db_widget)
        form.addRow("", self.remote)
        form.addRow("NCBI database:", self.remote_db)
        form.addRow("E-value cutoff:", self.evalue)
        form.addRow("Max target sequences:", self.max_hits)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.button(QDialogButtonBox.Ok).setText("Run")
        bb.accepted.connect(self._accept)
        bb.rejected.connect(self.reject)
        lay = QVBoxLayout(self)
        lay.addWidget(QLabel("<b>Query</b>"))
        for wdg in (self.src_features, self.src_bases, self.src_paste, self.paste):
            lay.addWidget(wdg)
        lay.addLayout(form)
        lay.addWidget(self.status)
        lay.addWidget(bb)
        if doc.selected:
            self.src_features.setChecked(True)
        elif doc.selected_range:
            self.src_bases.setChecked(True)
        else:
            self.src_paste.setChecked(True)
        self.src_features.setEnabled(bool(doc.selected))
        self.src_bases.setEnabled(bool(doc.selected_range))
        self._remote_toggled(False)
        missing = [p for p, path in self.found.items() if path is None]
        if len(missing) == len(PROGRAMS):
            self.status.setText("<span style='color:#b00'>BLAST+ was not found on PATH. Install it with "
                                "<code>conda install -c bioconda blast</code> or set BLAST_PATH.</span>")

    @property
    def source(self) -> str:
        return "features" if self.src_features.isChecked() else "bases" if self.src_bases.isChecked() else "paste"

    def _source_changed(self):
        cur = self.program.currentText()
        self.program.clear()
        for p in PROGRAMS_FOR[self.source]:
            self.program.addItem(p if self.found.get(p) else f"{p} (not installed)", p)
        idx = self.program.findData(cur)
        self.program.setCurrentIndex(max(0, idx))
        self.paste.setEnabled(self.source == "paste")
        paste = self.source == "paste"
        self.remote.setEnabled(not paste)
        if paste:
            self.remote.setChecked(False)
        self.db_widget.setEnabled(not paste and not self.remote.isChecked())

    def _remote_toggled(self, on):
        self.remote_db.setEnabled(on)
        self.db_widget.setEnabled(not on and self.source != "paste")

    def _browse(self):
        path, _ = QFileDialog.getOpenFileName(self, "Choose any file of the BLAST database", "", "BLAST db (*.nin *.pin *.nal *.pal *.ndb *.pdb *.nsq *.psq);;All files (*)")
        if path:
            for ext in (".nin", ".pin", ".nal", ".pal", ".ndb", ".pdb", ".nsq", ".psq", ".nhr", ".phr", ".not", ".pot"):
                if path.endswith(ext):
                    path = path[: -len(ext)]
                    break
            self.db.setText(path)

    def _accept(self):
        try:
            self.prepared = self.prepare()
        except (BlastError, ValueError) as e:
            QMessageBox.warning(self, "BLAST", str(e))
            return
        self.accept()

    def prepare(self) -> tuple[BlastJob, dict]:
        """Build the BlastJob and the info needed to map hits back."""
        d = self.doc
        program = self.program.currentData()
        code = d.translation_table
        segments: dict[str, list[Segment]] = {}
        records = []
        side = "query"
        aa = False
        if self.source == "features":
            for i, f in enumerate(d.selected, 1):
                qid = f"q{i}"
                if program == "blastp":
                    records.append((qid, f.label, f.translate()))
                    aa = True
                else:
                    records.append((qid, f.label, f.bases()))
                segments[qid] = list(f.location.segments)
        elif self.source == "bases":
            a, b = d.selected_range
            records.append(("region", f"{a}..{b}", d.sequence.sub(a, b)))
            segments["region"] = [Segment(a, b, 1)]
        else:
            text = self.paste.toPlainText().strip()
            if not text:
                raise ValueError("Paste a query sequence first.")
            if not text.startswith(">"):
                text = ">query\n" + text
            side = "subject"
            query_fasta = text + "\n"
        if self.source != "paste":
            if not records:
                raise ValueError("Nothing selected to use as the query.")
            query_fasta = "".join(f">{qid} {desc}\n{seq}\n" for qid, desc, seq in records)
        kwargs = dict(evalue=self.evalue.value(), max_target_seqs=self.max_hits.value(), genetic_code=code)
        if self.source == "paste":
            job = BlastJob(program, query_fasta, subject_fasta=f">{d.title}\n{d.sequence}\n", genetic_code=code, evalue=self.evalue.value())
        elif self.remote.isChecked():
            job = BlastJob(program, query_fasta, db=self.remote_db.currentText(), remote=True, **kwargs)
        else:
            if not self.db.text().strip():
                raise ValueError("Choose a local BLAST database, or tick 'Search NCBI's servers'.")
            job = BlastJob(program, query_fasta, db=self.db.text().strip(), **kwargs)
        names = {qid: desc for qid, desc, _ in records}
        return job, {"side": side, "segments": segments, "aa": aa, "program": program, "names": names}


class BlastWorker(QThread):
    done = Signal(object)
    failed = Signal(str)

    def __init__(self, job: BlastJob, parent=None):
        super().__init__(parent)
        self.job = job

    def run(self):
        try:
            self.done.emit(self.job.wait())
        except Exception as e:  # noqa: BLE001 - report anything to the user
            self.failed.emit(str(e))


def add_hits_entry(doc: Document, hits: list[BlastHit], info: dict) -> Entry:
    key = "BLASTCDS" if info["program"] in ("blastp", "blastx", "tblastn", "tblastx") else "BLASTN_HIT"
    feats = hits_to_features(hits, side=info["side"], segments=info["segments"], key=key, program=info["program"], aa_coords=info["aa"])
    names = info.get("names", {})
    for f, h in zip(feats, hits):
        q = h.query if info["side"] == "query" else h.subject
        if q in names:
            f.qualifiers.add("query", names[q])
    entry = Entry(f"BLAST {info['program']}", format="embl")
    for f in feats:
        entry.add(f)
    entry.hit_features = feats  # in hit order, for the results table
    doc.group.add(entry)
    doc.record_undo()
    doc.featuresChanged.emit()
    return entry


class HitsDialog(QDialog):
    """Table of hits; double-click a row to go to it."""

    def __init__(self, doc: Document, entry: Entry, hits: list[BlastHit], parent=None):
        super().__init__(parent)
        self.doc, self.entry = doc, entry
        self.setWindowTitle(f"{entry.name}: {len(hits)} hits")
        self.resize(900, 420)
        cols = ("Query", "Subject", "% id", "Length", "E-value", "Score", "Query range", "Subject range", "Genome location")
        t = QTableWidget(len(hits), len(cols), self)
        t.setHorizontalHeaderLabels(cols)
        self._feats = getattr(entry, "hit_features", entry.features)
        for r, h in enumerate(hits):
            vals = (h.query, h.title if h.title and h.title != "N/A" else h.subject, f"{h.pident:.1f}", h.length, f"{h.evalue:g}",
                    f"{h.bitscore:g}", f"{h.qstart}..{h.qend}", f"{h.sstart}..{h.send}", str(self._feats[r].location) if r < len(self._feats) else "")
            for c, v in enumerate(vals):
                item = QTableWidgetItem(str(v))
                item.setFlags(item.flags() & ~Qt.ItemIsEditable)
                t.setItem(r, c, item)
        t.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        t.horizontalHeader().setStretchLastSection(True)
        t.cellDoubleClicked.connect(self._goto)
        t.setSelectionBehavior(QTableWidget.SelectRows)
        self.hits = hits
        self.alignment = QPlainTextEdit()
        self.alignment.setReadOnly(True)
        mono = QFont("Courier")
        mono.setStyleHint(QFont.Monospace)
        self.alignment.setFont(mono)
        self.alignment.setPlaceholderText("Click a hit to see its alignment")
        t.currentCellChanged.connect(lambda r, *_: self.show_alignment(r))
        lay = QVBoxLayout(self)
        lay.addWidget(QLabel("Click a hit to see the alignment, double-click to show it on the genome. Hits were added as "
                             f"features in the entry '<b>{entry.name}</b>' (File ▸ Save an entry as… to keep them)."))
        split = QSplitter(Qt.Vertical)
        split.addWidget(t)
        split.addWidget(self.alignment)
        split.setSizes([220, 200])
        lay.addWidget(split)
        self.table = t
        self.resize(950, 600)

    def show_alignment(self, row: int) -> str:
        from ..blast import alignment_text

        text = alignment_text(self.hits[row]) if 0 <= row < len(self.hits) else ""
        self.alignment.setPlainText(text)
        return text

    def _goto(self, row, _col):
        if row < len(self._feats):
            self.doc.select([self._feats[row]], goto=True)
