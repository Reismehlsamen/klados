"""The table of enzymes in the main window: which enzymes cut, how often and where."""

from __future__ import annotations

from typing import Any

from PySide6.QtCore import (
    QAbstractTableModel,
    QLocale,
    QModelIndex,
    QObject,
    Qt,
)

from core.analysis import CutSite, Enzyme
from gui.cut_text import enzyme_ends


class EnzymeTableModel(QAbstractTableModel):
    COLUMN_NAME, COLUMN_CUTS, COLUMN_POSITIONS, COLUMN_SITE, COLUMN_ENDS = range(5)

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._rows: list[tuple[Enzyme, list[CutSite]]] = []
        self._length = 0
        self._headers = [
            self.tr("Enzyme"),
            self.tr("Cuts"),
            self.tr("Cut after"),
            self.tr("Site"),
            self.tr("Ends"),
        ]

    def set_enzymes(
        self, listed: list[tuple[Enzyme, int]], cuts: list[CutSite], length: int
    ) -> None:
        """Show the enzymes with their cuts; ``length`` is that of the sequence."""
        by_enzyme: dict[Enzyme, list[CutSite]] = {enzyme: [] for enzyme, _ in listed}
        for cut in cuts:
            if cut.enzyme in by_enzyme:
                by_enzyme[cut.enzyme].append(cut)
        self.beginResetModel()
        self._rows = [(enzyme, by_enzyme[enzyme]) for enzyme, _ in listed]
        self._length = length
        self.endResetModel()

    def enzyme(self, row: int) -> Enzyme:
        return self._rows[row][0]

    def cuts(self, row: int) -> list[CutSite]:
        return self._rows[row][1]

    def row_of(self, enzyme_name: str) -> int | None:
        for row, (enzyme, _) in enumerate(self._rows):
            if enzyme.name == enzyme_name:
                return row
        return None

    def rowCount(self, parent: QModelIndex = QModelIndex()) -> int:  # noqa: B008
        return 0 if parent.isValid() else len(self._rows)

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
        enzyme, cuts = self._rows[index.row()]
        column = index.column()
        if role == Qt.ItemDataRole.DisplayRole:
            if column == self.COLUMN_NAME:
                return enzyme.name
            if column == self.COLUMN_CUTS:
                blocked = sum(cut.is_blocked for cut in cuts)
                count = QLocale().toString(len(cuts) - blocked)
                if blocked:
                    return self.tr("{0} (+{1} blocked)").format(count, QLocale().toString(blocked))
                return count
            if column == self.COLUMN_POSITIONS:
                positions = sorted({cut.top or self._length for cut in cuts})
                return ", ".join(QLocale().toString(p) for p in positions)
            if column == self.COLUMN_SITE:
                return enzyme.notation
            if column == self.COLUMN_ENDS:
                return enzyme_ends(enzyme, cuts)
        if role == Qt.ItemDataRole.ToolTipRole:
            suppliers = len(enzyme.suppliers)
            text = [f"{enzyme.name}  {enzyme.notation}"]
            if enzyme.organism:
                text.append(enzyme.organism)
            text.append(
                self.tr("Suppliers: {0}").format(suppliers)
                if suppliers
                else self.tr("Not commercially available")
            )
            reasons = sorted({cut.methylation.reason for cut in cuts if cut.methylation.reason})
            text.extend(reasons)
            return "\n".join(text)
        if role == Qt.ItemDataRole.TextAlignmentRole and column in (
            self.COLUMN_CUTS,
            self.COLUMN_POSITIONS,
        ):
            return Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter
        return None
