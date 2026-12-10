"""The bar for searching the sequence or the names of features."""

from __future__ import annotations

from PySide6.QtCore import QLineF, Qt, Signal
from PySide6.QtGui import QKeyEvent, QPainter, QPaintEvent
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QSpinBox,
    QToolButton,
    QWidget,
)

from gui.icons import icon
from gui.panel import TOOL_ICON_SIZE, border_colour, secondary
from gui.spacing import SPACE_S

SEQUENCE_MODE = "sequence"
FEATURE_MODE = "features"


class FindBar(QWidget):
    """Collects what to search for. The search itself is done by the main window.

    It searches either the sequence or the names of the features. The mode is chosen
    explicitly, never guessed from the text: many names are valid sequences too (cat,
    CAG, attB).
    """

    find_next = Signal()
    find_previous = Signal()
    closed = Signal()

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.mode_combo = QComboBox()
        self.mode_combo.addItem(self.tr("Sequence"), SEQUENCE_MODE)
        self.mode_combo.addItem(self.tr("Feature names"), FEATURE_MODE)
        self.mode_combo.setToolTip(self.tr("Search the sequence or the names of the features"))
        self.mode_combo.currentIndexChanged.connect(self._mode_changed)
        self.pattern_edit = QLineEdit()
        self.pattern_edit.setClearButtonEnabled(True)
        self.pattern_edit.addAction(icon("find"), QLineEdit.ActionPosition.LeadingPosition)
        self.pattern_edit.returnPressed.connect(self.find_next)

        self.mismatch_spin = QSpinBox()
        self.mismatch_spin.setRange(0, 5)
        self.both_strands_check = QCheckBox(self.tr("Both strands"))
        self.both_strands_check.setChecked(True)

        self.previous_button = self._button("previous", self.tr("Previous match"))
        self.previous_button.clicked.connect(self.find_previous)
        self.next_button = self._button("next", self.tr("Next match"))
        self.next_button.clicked.connect(self.find_next)
        self.status_label = secondary(QLabel())
        self.status_label.setMinimumWidth(self.fontMetrics().horizontalAdvance("0000 of 0000"))
        close_button = self._button("close", self.tr("Close"))
        close_button.clicked.connect(self.close_bar)

        layout = QHBoxLayout(self)
        layout.setContentsMargins(SPACE_S, SPACE_S, SPACE_S, SPACE_S)
        layout.setSpacing(SPACE_S)
        layout.addWidget(self.mode_combo)
        layout.addWidget(self.pattern_edit, stretch=1)
        layout.addWidget(self.previous_button)
        layout.addWidget(self.next_button)
        layout.addWidget(self.status_label)
        layout.addSpacing(SPACE_S)
        self.mismatch_label = QLabel(self.tr("Mismatches"))
        layout.addWidget(self.mismatch_label)
        layout.addWidget(self.mismatch_spin)
        layout.addWidget(self.both_strands_check)
        layout.addSpacing(SPACE_S)
        layout.addWidget(close_button)
        self._mode_changed()

    def _button(self, icon_name: str, tooltip: str) -> QToolButton:
        button = QToolButton()
        button.setIcon(icon(icon_name))
        button.setIconSize(TOOL_ICON_SIZE)
        button.setAutoRaise(True)
        button.setToolTip(tooltip)
        return button

    @property
    def mode(self) -> str:
        """``SEQUENCE_MODE`` or ``FEATURE_MODE``."""
        return self.mode_combo.currentData()

    def set_mode(self, mode: str) -> None:
        self.mode_combo.setCurrentIndex(max(self.mode_combo.findData(mode), 0))

    def _mode_changed(self) -> None:
        sequence = self.mode == SEQUENCE_MODE
        # Hidden, not just disabled: names need the room more than these.
        for widget in (self.mismatch_label, self.mismatch_spin, self.both_strands_check):
            widget.setHidden(not sequence)
        self.pattern_edit.setPlaceholderText(
            self.tr("Sequence to find; IUPAC codes such as N or R")
            if sequence
            else self.tr("Part of a feature name, gene or product")
        )
        self.set_status("")

    @property
    def pattern(self) -> str:
        return self.pattern_edit.text()

    @property
    def max_mismatches(self) -> int:
        return self.mismatch_spin.value()

    @property
    def both_strands(self) -> bool:
        return self.both_strands_check.isChecked()

    def open_bar(self) -> None:
        self.show()
        self.pattern_edit.setFocus()
        self.pattern_edit.selectAll()

    def close_bar(self) -> None:
        self.hide()
        self.closed.emit()

    def set_status(self, text: str) -> None:
        self.status_label.setText(text)

    def paintEvent(self, event: QPaintEvent) -> None:
        # A line separates the bar from the sequence above it.
        painter = QPainter(self)
        painter.setPen(border_colour(self.palette()))
        painter.drawLine(QLineF(0, 0.5, self.width(), 0.5))
        painter.end()

    def keyPressEvent(self, event: QKeyEvent) -> None:
        if event.key() == Qt.Key.Key_Escape:
            self.close_bar()
        else:
            super().keyPressEvent(event)
