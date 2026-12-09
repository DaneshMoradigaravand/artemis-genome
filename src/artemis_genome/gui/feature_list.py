"""The feature list below the displays, with a filter box."""

from __future__ import annotations

from PySide6.QtCore import QAbstractTableModel, QModelIndex, QSortFilterProxyModel, Qt, Signal
from PySide6.QtGui import QColor
from PySide6.QtWidgets import QAbstractItemView, QHeaderView, QLineEdit, QTableView, QVBoxLayout, QWidget

from .document import Document

COLUMNS = ("Key", "Name", "Start", "End", "Strand", "Length", "Entry", "Product / note")


class FeatureTableModel(QAbstractTableModel):
    def __init__(self, doc: Document, parent=None):
        super().__init__(parent)
        self.doc = doc
        self.features = doc.group.features
        doc.featuresChanged.connect(self.refresh)

    def refresh(self):
        self.beginResetModel()
        self.features = self.doc.group.features
        self.endResetModel()

    def rowCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(self.features)

    def columnCount(self, parent=QModelIndex()):
        return len(COLUMNS)

    def headerData(self, section, orientation, role=Qt.DisplayRole):
        if role == Qt.DisplayRole and orientation == Qt.Horizontal:
            return COLUMNS[section]
        return None

    def data(self, index, role=Qt.DisplayRole):
        f = self.features[index.row()]
        col = index.column()
        if role == Qt.DecorationRole and col == 0:
            return QColor(*f.colour)
        if role == Qt.UserRole:
            return f
        if role not in (Qt.DisplayRole, Qt.EditRole):
            return None
        if col == 0:
            return f.key
        if col == 1:
            return f.label
        if col == 2:
            return f.start
        if col == 3:
            return f.end
        if col == 4:
            return {1: "+", -1: "-"}.get(f.strand, "mixed")
        if col == 5:
            return f.length
        if col == 6:
            return f.entry.name if f.entry else ""
        if col == 7:
            return f.qualifiers.get("product") or f.qualifiers.get("note") or ""
        return None


class FilterProxy(QSortFilterProxyModel):
    def filterAcceptsRow(self, row, parent):
        text = self.filterRegularExpression().pattern().lower()
        if not text:
            return True
        f = self.sourceModel().features[row]
        if text in f.key.lower() or text in f.label.lower():
            return True
        return any(v is not None and text in v.lower() for _, v in f.qualifiers)


class FeatureList(QWidget):
    editRequested = Signal(object)

    def __init__(self, doc: Document, parent=None):
        super().__init__(parent)
        self.doc = doc
        self.model = FeatureTableModel(doc, self)
        self.proxy = FilterProxy(self)
        self.proxy.setSourceModel(self.model)
        self.proxy.setSortRole(Qt.EditRole)
        self.filter = QLineEdit(self)
        self.filter.setPlaceholderText("Filter features by key, name or any qualifier text…")
        self.filter.textChanged.connect(self.proxy.setFilterFixedString)
        self.table = QTableView(self)
        self.table.setModel(self.proxy)
        self.table.setSortingEnabled(True)
        self.table.sortByColumn(2, Qt.AscendingOrder)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.verticalHeader().hide()
        self.table.verticalHeader().setDefaultSectionSize(20)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.doubleClicked.connect(self._double_clicked)
        self.table.selectionModel().selectionChanged.connect(self._table_selection)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.filter)
        lay.addWidget(self.table)
        self._syncing = False
        doc.selectionChanged.connect(self._doc_selection)

    def _table_selection(self, *_):
        if self._syncing:
            return
        rows = {self.proxy.mapToSource(i).row() for i in self.table.selectionModel().selectedRows()}
        feats = [self.model.features[r] for r in sorted(rows)]
        self._syncing = True
        self.doc.select(feats, goto=True)
        self._syncing = False

    def _doc_selection(self):
        if self._syncing:
            return
        self._syncing = True
        sm = self.table.selectionModel()
        sm.clearSelection()
        ids = {id(f) for f in self.doc.selected}
        first = None
        for r, f in enumerate(self.model.features):
            if id(f) in ids:
                idx = self.proxy.mapFromSource(self.model.index(r, 0))
                if idx.isValid():
                    sm.select(idx, sm.SelectionFlag.Select | sm.SelectionFlag.Rows)
                    first = first or idx
        if first is not None:
            self.table.scrollTo(first)
        self._syncing = False

    def _double_clicked(self, index):
        f = self.model.features[self.proxy.mapToSource(index).row()]
        self.editRequested.emit(f)
