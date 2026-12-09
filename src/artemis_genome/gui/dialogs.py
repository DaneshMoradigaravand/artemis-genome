"""Feature editor, navigator and small dialogs."""

from __future__ import annotations

from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QCheckBox, QComboBox, QDialog, QDialogButtonBox, QFormLayout, QHBoxLayout, QLabel, QLineEdit,
    QMessageBox, QPlainTextEdit, QPushButton, QRadioButton, QSpinBox, QVBoxLayout,
)

from ..feature import Feature
from ..io._insdc import ParseError, parse_feature_block
from ..location import LocationError
from .document import Document

COMMON_KEYS = [
    "CDS", "gene", "mRNA", "exon", "intron", "misc_feature", "repeat_region", "rRNA", "tRNA",
    "ncRNA", "promoter", "terminator", "RBS", "regulatory", "mobile_element", "rep_origin",
    "source", "polypeptide", "five_prime_UTR", "three_prime_UTR", "misc_RNA", "variation",
]


def _unwrap(feature: Feature) -> list[str]:
    from ..io._insdc import UNQUOTED

    out = []
    for name, value in feature.qualifiers:
        if value is None:
            out.append(f"/{name}")
        elif name in UNQUOTED:
            out.append(f"/{name}={value}")
        else:
            out.append(f'/{name}="' + value.replace('"', '""') + '"')
    return out


class FeatureEditor(QDialog):
    """Edit key, location and qualifiers of a feature, like Artemis's editor."""

    def __init__(self, doc: Document, feature: Feature, parent=None):
        super().__init__(parent)
        self.doc, self.feature = doc, feature
        self.setWindowTitle(f"Artemis feature edit: {feature.label}")
        self.resize(720, 520)
        mono = QFont("Monospace")
        mono.setStyleHint(QFont.TypeWriter)
        self.key = QComboBox(self)
        self.key.setEditable(True)
        self.key.addItems(sorted(set(COMMON_KEYS) | {feature.key}))
        self.key.setCurrentText(feature.key)
        self.location = QLineEdit(feature.location.to_string(), self)
        self.location.setFont(mono)
        self.quals = QPlainTextEdit(self)
        self.quals.setFont(mono)
        self.quals.setPlainText("\n".join(_unwrap(feature)))
        self.info = QLabel(self)
        self.info.setWordWrap(True)
        self._update_info()
        form = QFormLayout()
        form.addRow("Key:", self.key)
        form.addRow("Location:", self.location)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Apply | QDialogButtonBox.Cancel, self)
        bb.accepted.connect(self._ok)
        bb.rejected.connect(self.reject)
        bb.button(QDialogButtonBox.Apply).clicked.connect(self.apply)
        tr = QPushButton("Add /translation", self)
        tr.setToolTip("Recompute the conceptual translation and store it as /translation")
        tr.clicked.connect(self._add_translation)
        bottom = QHBoxLayout()
        bottom.addWidget(tr)
        bottom.addStretch(1)
        bottom.addWidget(bb)
        lay = QVBoxLayout(self)
        lay.addLayout(form)
        lay.addWidget(QLabel("Qualifiers (one per line, EMBL style):"))
        lay.addWidget(self.quals, 1)
        lay.addWidget(self.info)
        lay.addLayout(bottom)

    def _update_info(self):
        f = self.feature
        txt = f"{f.length:,} bases"
        if f.key == "CDS" and self.doc.sequence is not None:
            try:
                prot = f.translate()
                internal = prot.count("*")
                txt += f", {len(prot):,} aa" + (f", {internal} internal stop codon(s)!" if internal else "")
            except (IndexError, ValueError):
                pass
        self.info.setText(txt)

    def _parsed(self) -> Feature:
        lines = [self.location.text().strip()] + [ln for ln in self.quals.toPlainText().splitlines() if ln.strip()]
        f = parse_feature_block(self.key.currentText().strip() or "misc_feature", lines)
        if self.doc.length and (f.location.start < 1 or f.location.end > self.doc.length):
            raise LocationError(f"location is outside the sequence (1..{self.doc.length})")
        return f

    def apply(self) -> bool:
        try:
            new = self._parsed()
        except (ParseError, LocationError, ValueError) as e:
            QMessageBox.warning(self, "Invalid feature", str(e))
            return False
        self.feature.key = new.key
        self.feature.location = new.location
        self.feature.qualifiers = new.qualifiers
        self.doc.feature_edited(self.feature)
        self._update_info()
        return True

    def _ok(self):
        if self.apply():
            self.accept()

    def _add_translation(self):
        if not self.apply():
            return
        self.feature.qualifiers.set("translation", self.feature.translate())
        self.quals.setPlainText("\n".join(_unwrap(self.feature)))
        self.doc.feature_edited(self.feature)


class Navigator(QDialog):
    """Goto base / feature name / base pattern / amino acid string."""

    def __init__(self, doc: Document, parent=None):
        super().__init__(parent)
        self.doc = doc
        self.setWindowTitle("Artemis Navigator")
        self.mode_base = QRadioButton("Goto base:")
        self.mode_name = QRadioButton("Goto feature with name or qualifier text:")
        self.mode_pattern = QRadioButton("Find base pattern:")
        self.mode_aa = QRadioButton("Find amino acid string (six frames):")
        self.mode_base.setChecked(True)
        self.base = QSpinBox()
        self.base.setRange(1, max(1, doc.length))
        self.text = QLineEdit()
        self.text.setPlaceholderText("name, pattern or peptide")
        self.both = QCheckBox("Search both strands", checked=True)
        self.status = QLabel()
        go = QPushButton("Goto")
        go.setDefault(True)
        go.clicked.connect(self.go)
        close = QPushButton("Close")
        close.clicked.connect(self.close)
        lay = QVBoxLayout(self)
        row = QHBoxLayout()
        row.addWidget(self.mode_base)
        row.addWidget(self.base)
        lay.addLayout(row)
        for w in (self.mode_name, self.mode_pattern, self.mode_aa, self.text, self.both, self.status):
            lay.addWidget(w)
        row = QHBoxLayout()
        row.addStretch(1)
        row.addWidget(go)
        row.addWidget(close)
        lay.addLayout(row)
        self._last = 0
        self._name_hits: list = []
        self.text.textChanged.connect(lambda: setattr(self, "_last", 0))
        self.text.textEdited.connect(lambda: self.mode_base.isChecked() and self.mode_name.setChecked(True))

    def go(self):
        d = self.doc
        if self.mode_base.isChecked():
            b = self.base.value()
            d.select_range(b, b)
            d.goto(b, b)
            return
        t = self.text.text().strip()
        if not t:
            return
        if self.mode_name.isChecked():
            hits = d.find_features(t)
            if not hits:
                self.status.setText("No matching feature")
                return
            f = hits[self._last % len(hits)]
            self._last += 1
            d.select([f], goto=True)
            self.status.setText(f"{f.key} {f.label} ({(self._last - 1) % len(hits) + 1} of {len(hits)})")
        elif self.mode_pattern.isChecked():
            hit = d.search_bases(t, self._last, self.both.isChecked())
            if hit is None:
                self.status.setText("Pattern not found")
                return
            s, e, strand = hit
            self._last = s
            d.select_range(s, e)
            d.goto(s, e)
            self.status.setText(f"Found at {s:,}..{e:,} on the {'forward' if strand > 0 else 'reverse'} strand")
        else:
            hit = self._find_aa(t.upper())
            if hit is None:
                self.status.setText("Peptide not found in any frame")
                return
            s, e, label = hit
            self._last = s
            d.select_range(s, e)
            d.goto(s, e)
            self.status.setText(f"Found at {s:,}..{e:,} in frame {label}")

    def _find_aa(self, pep: str):
        from ..sequence import FRAMES

        seq = self.doc.sequence
        n = len(seq)
        best = None
        for fr in FRAMES:
            prot = seq.frame_translation(fr, self.doc.translation_table)
            i = prot.find(pep)
            while i >= 0:
                if fr.strand > 0:
                    s = fr.offset + 3 * i + 1
                    e = s + 3 * len(pep) - 1
                else:
                    e = n - (fr.offset + 3 * i)
                    s = e - 3 * len(pep) + 1
                if s > self._last:
                    if best is None or s < best[0]:
                        best = (s, e, fr.label)
                    break
                i = prot.find(pep, i + 1)
        if best is None and self._last:
            self._last = 0
            return self._find_aa(pep)
        return best


class OrfDialog(QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Mark open reading frames")
        self.min_len = QSpinBox()
        self.min_len.setRange(30, 100000)
        self.min_len.setValue(300)
        self.min_len.setSuffix(" bases")
        form = QFormLayout(self)
        form.addRow("Minimum ORF length:", self.min_len)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        form.addRow(bb)
