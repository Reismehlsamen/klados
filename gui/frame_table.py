"""The reading-frame tab of panel C: one row per CDS of the record shown whose reading
frame is broken (``core/analysis/frames.py``); empty as long as every CDS reads through."""

from __future__ import annotations

from typing import Any

from PySide6.QtCore import QAbstractTableModel, QModelIndex, QObject, Qt

from core.analysis.frames import FrameProblem
from gui.i18n import message_text


class FrameTableModel(QAbstractTableModel):
    COLUMN_FEATURE, COLUMN_LOCATION, COLUMN_PROBLEM = range(3)

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._problems: tuple[FrameProblem, ...] = ()
        self._headers = [self.tr("Feature"), self.tr("Location"), self.tr("Problem")]

    def set_problems(self, problems: tuple[FrameProblem, ...]) -> None:
        self.beginResetModel()
        self._problems = tuple(problems)
        self.endResetModel()

    def problem(self, row: int) -> FrameProblem:
        return self._problems[row]

    def rowCount(self, parent: QModelIndex = QModelIndex()) -> int:  # noqa: B008
        return 0 if parent.isValid() else len(self._problems)

    def columnCount(self, parent: QModelIndex = QModelIndex()) -> int:  # noqa: B008
        return 0 if parent.isValid() else len(self._headers)

    def headerData(self, section: int, orientation: Qt.Orientation, role: int = 0) -> Any:
        if orientation != Qt.Orientation.Horizontal or role != Qt.ItemDataRole.DisplayRole:
            return None
        return self._headers[section]

    def data(self, index: QModelIndex, role: int = Qt.ItemDataRole.DisplayRole) -> Any:
        if not index.isValid() or role != Qt.ItemDataRole.DisplayRole:
            return None
        problem = self._problems[index.row()]
        if index.column() == self.COLUMN_FEATURE:
            return problem.feature.label
        if index.column() == self.COLUMN_LOCATION:
            return problem.location.to_insdc()
        return message_text(problem.message)
