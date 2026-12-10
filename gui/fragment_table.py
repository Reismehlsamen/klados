"""The table of fragments in the digest window: one lane of the gel, fragment by fragment."""

from __future__ import annotations

from typing import Any

from PySide6.QtCore import (
    QAbstractTableModel,
    QLocale,
    QModelIndex,
    QObject,
    Qt,
)

from core.analysis import Digest, Fragment
from gui.cut_text import fragment_end_text


class FragmentTableModel(QAbstractTableModel):
    """The fragments of one digest, longest first, as they lie on the gel from the top."""

    COLUMN_LENGTH, COLUMN_FROM, COLUMN_TO, COLUMN_LEFT, COLUMN_RIGHT = range(5)

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._digest: Digest | None = None
        self._order: list[int] = []  # row -> index into the fragments of the digest
        self._headers = [
            self.tr("Length"),
            self.tr("From"),
            self.tr("To"),
            self.tr("Left end"),
            self.tr("Right end"),
        ]

    def set_digest(self, digest: Digest | None) -> None:
        self.beginResetModel()
        self._digest = digest
        fragments = digest.fragments if digest else ()
        self._order = sorted(range(len(fragments)), key=lambda i: (-fragments[i].length, i))
        self.endResetModel()

    def fragment_index(self, row: int) -> int:
        """Which fragment of the digest a row shows."""
        return self._order[row]

    def fragment(self, row: int) -> Fragment:
        assert self._digest is not None
        return self._digest.fragments[self._order[row]]

    def row_of(self, fragment_index: int) -> int | None:
        return self._order.index(fragment_index) if fragment_index in self._order else None

    def rowCount(self, parent: QModelIndex = QModelIndex()) -> int:  # noqa: B008
        return 0 if parent.isValid() else len(self._order)

    def columnCount(self, parent: QModelIndex = QModelIndex()) -> int:  # noqa: B008
        return 0 if parent.isValid() else len(self._headers)

    def headerData(self, section: int, orientation: Qt.Orientation, role: int = 0) -> Any:
        if orientation == Qt.Orientation.Horizontal and role == Qt.ItemDataRole.TextAlignmentRole:
            # A header sits over its column the way the column's cells do.
            return self.data(self.index(0, section), role)
        if orientation == Qt.Orientation.Horizontal and role == Qt.ItemDataRole.DisplayRole:
            return self._headers[section]
        return None

    def data(self, index: QModelIndex, role: int = Qt.ItemDataRole.DisplayRole) -> Any:
        if not index.isValid():
            return None
        fragment = self.fragment(index.row())
        column = index.column()
        if role == Qt.ItemDataRole.DisplayRole:
            if column == self.COLUMN_LENGTH:
                length = QLocale().toString(fragment.length)
                return self.tr("{0} (circular)").format(length) if fragment.is_circular else length
            if column == self.COLUMN_FROM:
                return QLocale().toString(fragment.start + 1)
            if column == self.COLUMN_TO:
                return QLocale().toString(fragment.end)
            if fragment.is_circular:
                return self.tr("not cut")
            if column == self.COLUMN_LEFT:
                return fragment_end_text(fragment.left, fragment.left_overhang)
            if column == self.COLUMN_RIGHT:
                return fragment_end_text(fragment.right, fragment.right_overhang)
        if role == Qt.ItemDataRole.TextAlignmentRole and column <= self.COLUMN_TO:
            return Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter
        return None
