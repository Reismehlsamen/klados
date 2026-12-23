"""The history tab of panel C: the steps that made the record shown, oldest first
(``core/model/history.py``).

A step marking the sequence as changed outside Klados (``changed_outside``) is drawn
in the warning colours, and a notice above the table says which steps describe an earlier
sequence: such a history is kept, but read as the history of this molecule it misleads.
The summaries stay as the file stores them, in English; kind, headers and notice are
translated.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

from PySide6.QtCore import QAbstractTableModel, QDateTime, QLocale, QModelIndex, QObject, Qt
from PySide6.QtGui import QColor, QGuiApplication, QPalette
from PySide6.QtWidgets import QHeaderView, QLabel, QTableView, QWidget

from core.model.history import (
    OPERATION_ADD_FEATURE,
    OPERATION_ANNOTATE,
    OPERATION_ASSEMBLE,
    OPERATION_DELETE,
    OPERATION_EDIT_FEATURE,
    OPERATION_IMPORT,
    OPERATION_INSERT,
    OPERATION_OPTIMISE,
    OPERATION_PCR,
    OPERATION_RECOMBINE,
    OPERATION_REMOVE_FEATURE,
    OPERATION_REPLACE,
    HistoryEntry,
    changed_outside,
)
from gui import theme
from gui.appinfo import APP_NAME
from gui.panel import EmptyHint, Panel
from gui.spacing import SPACE_S, SPACE_XS
from gui.table_style import style_table


class HistoryTableModel(QAbstractTableModel):
    COLUMN_NUMBER, COLUMN_TIME, COLUMN_STEP, COLUMN_DETAILS = range(4)

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._entries: tuple[HistoryEntry, ...] = ()
        self._headers = [self.tr("#"), self.tr("Time"), self.tr("Step"), self.tr("Details")]
        self._steps = {
            OPERATION_IMPORT: self.tr("Import"),
            OPERATION_ANNOTATE: self.tr("Annotation"),
            OPERATION_ASSEMBLE: self.tr("Assembly"),
            OPERATION_PCR: self.tr("PCR"),
            OPERATION_OPTIMISE: self.tr("Codon optimisation"),
            OPERATION_RECOMBINE: self.tr("Recombination"),
            OPERATION_INSERT: self.tr("Insertion"),
            OPERATION_DELETE: self.tr("Deletion"),
            OPERATION_REPLACE: self.tr("Replacement"),
            OPERATION_ADD_FEATURE: self.tr("New feature"),
            OPERATION_EDIT_FEATURE: self.tr("Feature edited"),
            OPERATION_REMOVE_FEATURE: self.tr("Feature removed"),
        }
        self._changed_outside = self.tr("Changed outside {0}").format(APP_NAME)

    def set_entries(self, entries: Sequence[HistoryEntry]) -> None:
        self.beginResetModel()
        self._entries = tuple(entries)
        self.endResetModel()

    def rowCount(self, parent: QModelIndex = QModelIndex()) -> int:  # noqa: B008
        return 0 if parent.isValid() else len(self._entries)

    def columnCount(self, parent: QModelIndex = QModelIndex()) -> int:  # noqa: B008
        return 0 if parent.isValid() else len(self._headers)

    def headerData(self, section: int, orientation: Qt.Orientation, role: int = 0) -> Any:
        if orientation != Qt.Orientation.Horizontal:
            return None
        if role == Qt.ItemDataRole.TextAlignmentRole and section == self.COLUMN_NUMBER:
            return Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter
        if role == Qt.ItemDataRole.DisplayRole:
            return self._headers[section]
        return None

    def data(self, index: QModelIndex, role: int = Qt.ItemDataRole.DisplayRole) -> Any:
        if not index.isValid():
            return None
        entry = self._entries[index.row()]
        column = index.column()
        outside = changed_outside(entry)
        if role in (Qt.ItemDataRole.BackgroundRole, Qt.ItemDataRole.ForegroundRole):
            if not outside:
                return None
            # Read at paint time, so the colours follow a switch between light and dark.
            t = theme.current_tokens(QGuiApplication.palette())
            return QColor(t.warn_bg if role == Qt.ItemDataRole.BackgroundRole else t.warn_text)
        if role == Qt.ItemDataRole.TextAlignmentRole and column == self.COLUMN_NUMBER:
            return Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter
        if role == Qt.ItemDataRole.ToolTipRole and column == self.COLUMN_DETAILS:
            return "\n".join((entry.summary, *entry.inputs))
        if role != Qt.ItemDataRole.DisplayRole:
            return None
        if column == self.COLUMN_NUMBER:
            return QLocale().toString(index.row() + 1)
        if column == self.COLUMN_TIME:
            assert entry.timestamp is not None
            when = QDateTime.fromSecsSinceEpoch(int(entry.timestamp.timestamp()))
            return QLocale().toString(when, QLocale.FormatType.ShortFormat)
        if column == self.COLUMN_STEP:
            if outside:
                return self._changed_outside
            return self._steps.get(entry.operation, entry.operation)
        return entry.summary


class HistoryPanel(Panel):
    """The table, under a notice while the history does not fit the sequence."""

    def __init__(self, parent: QWidget | None = None) -> None:
        self.model = HistoryTableModel()
        view = QTableView()
        view.setModel(self.model)
        style_table(view)
        # C is narrow: the details take what is left and are cut short, the tooltip has all.
        view.horizontalHeader().setSectionResizeMode(
            HistoryTableModel.COLUMN_DETAILS, QHeaderView.ResizeMode.Stretch
        )
        super().__init__("", view, parent)
        self.title_label.setText(self.tr("History"))
        self.model.setParent(self)
        EmptyHint(view, self.tr("No steps recorded for this record."))
        self.notice = QLabel()
        self.notice.setWordWrap(True)
        self.notice.setContentsMargins(SPACE_S, SPACE_XS, SPACE_S, SPACE_XS)
        self.notice.setAutoFillBackground(True)
        self.notice.hide()
        self.layout().insertWidget(1, self.notice)  # between title row and table
        self._paint_notice()
        theme.signals.changed.connect(self._paint_notice)

    def show_history(self, entries: Sequence[HistoryEntry]) -> None:
        self.model.set_entries(entries)
        self.set_info(QLocale().toString(len(entries)))
        # How many steps came before the latest change outside; with none, nothing misleads.
        before = [count for count, entry in enumerate(entries) if changed_outside(entry)]
        shown = bool(before) and before[-1] > 0
        self.notice.setVisible(shown)
        if shown:
            self.notice.setText(
                self.tr(
                    "Another program changed the sequence after step {0}. Up to that "
                    "step, the history describes an earlier sequence, not this one."
                ).format(QLocale().toString(before[-1]))
            )

    def _paint_notice(self) -> None:
        t = theme.current_tokens(QGuiApplication.palette())
        palette = self.notice.palette()
        palette.setColor(QPalette.ColorRole.Window, QColor(t.warn_bg))
        palette.setColor(QPalette.ColorRole.WindowText, QColor(t.warn_text))
        self.notice.setPalette(palette)
