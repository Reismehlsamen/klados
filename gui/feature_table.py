"""Table model listing the features of a record."""

from __future__ import annotations

from collections.abc import Sequence

from PySide6.QtCore import QAbstractTableModel, QModelIndex, QObject, QPersistentModelIndex, Qt
from PySide6.QtGui import QColor, QGuiApplication, QPainter, QPalette
from PySide6.QtWidgets import QStyle, QStyledItemDelegate, QStyleOptionViewItem

from core.model import Feature, Strand
from gui.feature_style import Theme, class_label, class_of, is_displayed

_Index = QModelIndex | QPersistentModelIndex


class FeatureTableModel(QAbstractTableModel):
    COLUMN_TYPE = 0
    COLUMN_NAME = 1
    COLUMN_LOCATION = 2
    COLUMN_STRAND = 3
    COLUMN_LENGTH = 4
    COLUMN_COUNT = 5

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._features: tuple[Feature, ...] = ()

    def set_features(self, features: Sequence[Feature]) -> None:
        self.beginResetModel()
        self._features = tuple(features)
        self.endResetModel()

    def feature(self, row: int) -> Feature:
        return self._features[row]

    def rowCount(self, parent: _Index = QModelIndex()) -> int:  # noqa: B008
        return 0 if parent.isValid() else len(self._features)

    def columnCount(self, parent: _Index = QModelIndex()) -> int:  # noqa: B008
        return 0 if parent.isValid() else self.COLUMN_COUNT

    def data(self, index: _Index, role: int = Qt.ItemDataRole.DisplayRole):
        if not index.isValid():
            return None
        feature = self._features[index.row()]
        column = index.column()

        if role == Qt.ItemDataRole.DisplayRole:
            if column == self.COLUMN_TYPE:
                return feature.type
            if column == self.COLUMN_NAME:
                return feature.label
            if column == self.COLUMN_LOCATION:
                return feature.location.to_insdc()
            if column == self.COLUMN_STRAND:
                return _strand_symbol(feature.location.strand)
            if column == self.COLUMN_LENGTH:
                return feature.location.length
        elif role == Qt.ItemDataRole.DecorationRole:
            # The colour the feature has on the map. Features not drawn there get none,
            # but keep the space, so that the types stay aligned.
            if column == self.COLUMN_TYPE:
                if not is_displayed(feature):
                    return QColor(Qt.GlobalColor.transparent)
                theme = Theme.from_palette(QGuiApplication.palette())
                return theme.fill(class_of(feature))
        elif role == Qt.ItemDataRole.ToolTipRole:
            if column == self.COLUMN_TYPE:
                if not is_displayed(feature):
                    return self.tr("{0}: shown in this table only").format(feature.type)
                return f"{feature.type}: {class_label(class_of(feature))}"
            if column in (self.COLUMN_NAME, self.COLUMN_LOCATION):
                return f"{feature.label}\n{feature.location.to_insdc()}"
        elif role == Qt.ItemDataRole.TextAlignmentRole:
            if column == self.COLUMN_LENGTH:
                return int(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
            if column == self.COLUMN_STRAND:
                return int(Qt.AlignmentFlag.AlignCenter)
        return None

    def headerData(
        self,
        section: int,
        orientation: Qt.Orientation,
        role: int = Qt.ItemDataRole.DisplayRole,
    ):
        if orientation == Qt.Orientation.Horizontal and role == Qt.ItemDataRole.TextAlignmentRole:
            # A header sits over its column the way the column's cells do.
            return self.data(self.index(0, section), role)
        if role != Qt.ItemDataRole.DisplayRole or orientation != Qt.Orientation.Horizontal:
            return None
        return {
            self.COLUMN_TYPE: self.tr("Type"),
            self.COLUMN_NAME: self.tr("Name"),
            self.COLUMN_LOCATION: self.tr("Location"),
            self.COLUMN_STRAND: self.tr("Strand"),
            self.COLUMN_LENGTH: self.tr("Length"),
        }.get(section)


class FeatureRowDelegate(QStyledItemDelegate):
    """Draws a selected row as one band across all columns.

    Some styles, among them the Windows 11 style, round off every selected cell on its
    own, which breaks a selected row into separate pills. Hover and focus marks are left
    out for the same reason: they would mark a single cell, not the feature.
    """

    def paint(self, painter: QPainter, option: QStyleOptionViewItem, index: _Index) -> None:
        state = QStyle.StateFlag
        own = QStyleOptionViewItem(option)
        selected = bool(own.state & state.State_Selected)
        own.state &= ~(state.State_Selected | state.State_HasFocus | state.State_MouseOver)
        if selected:
            group = (
                QPalette.ColorGroup.Active
                if own.state & state.State_Active
                else QPalette.ColorGroup.Inactive
            )
            painter.fillRect(own.rect, own.palette.color(group, QPalette.ColorRole.Highlight))
            text = own.palette.color(group, QPalette.ColorRole.HighlightedText)
            own.palette.setColor(QPalette.ColorRole.Text, text)
        super().paint(painter, own, index)


def _strand_symbol(strand: Strand | None) -> str:
    if strand is Strand.FORWARD:
        return "+"
    if strand is Strand.REVERSE:
        return "-"
    return "+/-"
