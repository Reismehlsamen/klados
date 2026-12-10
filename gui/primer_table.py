"""The table of primers in the main window: the primer list, with where each binds."""

from __future__ import annotations

from typing import Any

from PySide6.QtCore import QAbstractTableModel, QLocale, QModelIndex, QObject, Qt

from core.model import Primer, Strand
from gui.primer_style import PrimerSite, tm_text


class PrimerTableModel(QAbstractTableModel):
    """One row per primer shown; ``primer_index`` is its place in the primer list."""

    COLUMN_NAME, COLUMN_SITES, COLUMN_TM, COLUMN_LENGTH, COLUMN_SEQUENCE = range(5)

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._rows: list[tuple[int, Primer, float | None, list[PrimerSite]]] = []
        self._headers = [
            self.tr("Primer"),
            self.tr("Binds"),
            self.tr("Tm"),
            self.tr("Length"),
            self.tr("Sequence (5'→3')"),
        ]

    def set_primers(self, rows: list[tuple[int, Primer, float | None, list[PrimerSite]]]) -> None:
        """Show primers: their index in the list, the primer, its Tm and its sites."""
        self.beginResetModel()
        self._rows = list(rows)
        self.endResetModel()

    def primer_index(self, row: int) -> int:
        return self._rows[row][0]

    def primer(self, row: int) -> Primer:
        return self._rows[row][1]

    def sites(self, row: int) -> list[PrimerSite]:
        return self._rows[row][3]

    def row_of(self, primer_index: int) -> int | None:
        for row, entry in enumerate(self._rows):
            if entry[0] == primer_index:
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
        _, primer, tm, sites = self._rows[index.row()]
        column = index.column()
        if role == Qt.ItemDataRole.DisplayRole:
            if column == self.COLUMN_NAME:
                return primer.name
            if column == self.COLUMN_SITES:
                return self._sites_text(sites)
            if column == self.COLUMN_TM:
                # With a 5' tail: the annealed part (first cycles), then the whole primer.
                if sites and sites[0].site.tail:
                    return f"{tm_text(sites[0].tm)} / {tm_text(tm)}"
                return tm_text(tm)
            if column == self.COLUMN_LENGTH:
                return QLocale().toString(len(primer))
            if column == self.COLUMN_SEQUENCE:
                return primer.sequence
        if role == Qt.ItemDataRole.ToolTipRole:
            lines = [primer.name]
            if primer.description:
                lines.append(primer.description)
            lines.append(primer.sequence)
            if not sites:
                lines.append(self.tr("Does not bind this sequence"))
            elif sites[0].site.tail:
                lines.append(
                    self.tr(
                        "Tm of the annealed part ({0} nt, first cycles) / of the whole "
                        "primer (later cycles)"
                    ).format(len(sites[0].site.annealed))
                )
            return "\n".join(lines)
        if role == Qt.ItemDataRole.TextAlignmentRole and column in (
            self.COLUMN_TM,
            self.COLUMN_LENGTH,
        ):
            return Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter
        return None

    def _sites_text(self, sites: list[PrimerSite]) -> str:
        """Where the 3' ends lie, with an arrow for the direction: ``→ 105, ← 1256``."""
        if not sites:
            return "\u2013"
        parts = []
        for mark in sites[:4]:
            arrow = "→" if mark.site.strand is Strand.FORWARD else "←"
            position = mark.site.three_prime_end
            note = ""
            if mark.site.mismatches:
                note = "*"
            parts.append(f"{arrow} {QLocale().toString(position)}{note}")
        if len(sites) > 4:
            parts.append(self.tr("+{0} more").format(QLocale().toString(len(sites) - 4)))
        return ", ".join(parts)
