"""The ORF tab of panel C: one row per ORF of the record shown, under the ORF settings."""

from __future__ import annotations

from typing import Any

from PySide6.QtCore import QAbstractTableModel, QLocale, QModelIndex, QObject, Qt

from core.analysis.orf import Orf


class OrfTableModel(QAbstractTableModel):
    COLUMN_FRAME, COLUMN_START, COLUMN_END, COLUMN_LENGTH, COLUMN_STRAND = range(5)

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._orfs: tuple[Orf, ...] = ()
        self._headers = [
            self.tr("Frame"),
            self.tr("Start"),
            self.tr("End"),
            self.tr("Length (aa)"),
            self.tr("Strand"),
        ]

    def set_orfs(self, orfs: tuple[Orf, ...]) -> None:
        self.beginResetModel()
        self._orfs = tuple(orfs)
        self.endResetModel()

    def orf(self, row: int) -> Orf:
        return self._orfs[row]

    def rowCount(self, parent: QModelIndex = QModelIndex()) -> int:  # noqa: B008
        return 0 if parent.isValid() else len(self._orfs)

    def columnCount(self, parent: QModelIndex = QModelIndex()) -> int:  # noqa: B008
        return 0 if parent.isValid() else len(self._headers)

    def headerData(self, section: int, orientation: Qt.Orientation, role: int = 0) -> Any:
        if orientation != Qt.Orientation.Horizontal:
            return None
        if role == Qt.ItemDataRole.TextAlignmentRole and section != self.COLUMN_STRAND:
            # A header of numbers sits right, over its column.
            return Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter
        if role == Qt.ItemDataRole.DisplayRole:
            return self._headers[section]
        return None

    def data(self, index: QModelIndex, role: int = Qt.ItemDataRole.DisplayRole) -> Any:
        if not index.isValid():
            return None
        orf = self._orfs[index.row()]
        column = index.column()
        if role == Qt.ItemDataRole.TextAlignmentRole and column != self.COLUMN_STRAND:
            return Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter
        if role != Qt.ItemDataRole.DisplayRole:
            return None
        # Start and end as read along the top strand; across the origin start > end.
        segments = orf.location.segments if orf.frame > 0 else orf.location.segments[::-1]
        if column == self.COLUMN_FRAME:
            return f"{orf.frame:+d}"
        if column == self.COLUMN_START:
            return QLocale().toString(segments[0].start + 1)
        if column == self.COLUMN_END:
            return QLocale().toString(segments[-1].end)
        if column == self.COLUMN_LENGTH:
            return QLocale().toString(orf.codons)
        return "+" if orf.frame > 0 else "-"
