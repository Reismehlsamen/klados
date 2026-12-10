"""Framed areas with a title row, which hold the views of the main window.

A panel keeps the controls that belong to a view next to it: the map panel has the
buttons for the map, the sequence panel those for the sequence. The frame is painted
from the palette, without style sheets, so it looks the same under every Qt style and
follows light and dark mode.

Panels are quiet surfaces: a rounded area on the base colour with a faint outline, the
title row on the same surface without a dividing line. What separates panels is the
window colour between them, not lines.
"""

from __future__ import annotations

from collections.abc import Sequence
from itertools import pairwise

from PySide6.QtCore import QEvent, QObject, QRectF, QSize, Qt, Signal
from PySide6.QtGui import QAction, QColor, QFont, QPainter, QPaintEvent, QPalette, QPen
from PySide6.QtWidgets import (
    QAbstractItemView,
    QButtonGroup,
    QFrame,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QSizePolicy,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from gui.spacing import SPACE_M, SPACE_S, SPACE_XS
from gui.theme import current_tokens

TOOL_ICON_SIZE = QSize(16, 16)
_RADIUS = 8.0


def mix(first: QColor, second: QColor, amount: float) -> QColor:
    """``first`` moved ``amount`` (0 to 1) of the way towards ``second``."""
    return QColor.fromRgbF(
        first.redF() + (second.redF() - first.redF()) * amount,
        first.greenF() + (second.greenF() - first.greenF()) * amount,
        first.blueF() + (second.blueF() - first.blueF()) * amount,
    )


def border_colour(palette: QPalette) -> QColor:
    """A quiet line colour that works on light and dark backgrounds."""
    return mix(
        palette.color(QPalette.ColorRole.Base), palette.color(QPalette.ColorRole.WindowText), 0.18
    )


def secondary(label: QLabel) -> QLabel:
    """Show a label in the quieter colour used for secondary information."""
    label.setForegroundRole(QPalette.ColorRole.PlaceholderText)
    return label


def tool_button(
    action: QAction, *, text: bool = False, parent: QWidget | None = None
) -> QToolButton:
    """A flat button for an action; icon only unless ``text`` is set."""
    button = QToolButton(parent)
    button.setDefaultAction(action)
    button.setAutoRaise(True)
    button.setIconSize(TOOL_ICON_SIZE)
    button.setToolButtonStyle(
        Qt.ToolButtonStyle.ToolButtonTextBesideIcon
        if text
        else Qt.ToolButtonStyle.ToolButtonIconOnly
    )
    return button


class Panel(QWidget):
    """A view with a title row above it; the title row can hold buttons."""

    info_changed = Signal(str)

    def __init__(self, title: str, body: QWidget, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.body = body
        if isinstance(body, QFrame):
            body.setFrameShape(QFrame.Shape.NoFrame)

        self.title_label = QLabel(title)
        title_font = QFont(self.title_label.font())
        title_font.setWeight(QFont.Weight.DemiBold)
        self.title_label.setFont(title_font)
        self.info_label = secondary(QLabel())

        self.header = QWidget()
        self.header.setMinimumHeight(38)
        # The buttons sit on a widget of their own, so that panel C can show them under
        # its tabs when it shows this panel (``gui/tool_panel.py``).
        self.tools = QWidget()
        self._tools = QHBoxLayout(self.tools)
        self._tools.setContentsMargins(0, 0, 0, 0)
        self._tools.setSpacing(2)
        header_layout = QHBoxLayout(self.header)
        header_layout.setContentsMargins(SPACE_M, SPACE_XS, SPACE_S, SPACE_XS)
        header_layout.setSpacing(SPACE_S)
        header_layout.addWidget(self.title_label)
        header_layout.addWidget(self.info_label)
        header_layout.addStretch(1)
        header_layout.addWidget(self.tools)
        self._framed = True

        layout = QVBoxLayout(self)
        # Wide enough that the square corners of the body stay inside the rounded frame.
        layout.setContentsMargins(3, 0, 3, 3)
        layout.setSpacing(0)
        layout.addWidget(self.header)
        layout.addWidget(body, stretch=1)

    def title(self) -> str:
        return self.title_label.text()

    def set_info(self, text: str) -> None:
        """Secondary text next to the title, for example how many items there are."""
        self.info_label.setText(text)
        self.info_changed.emit(text)

    def set_framed(self, framed: bool) -> None:
        """Without a frame and title row, for a table inside panel C, which has both."""
        self._framed = framed
        self.header.setVisible(framed)
        margin = 3 if framed else 0
        self.layout().setContentsMargins(margin, 0, margin, margin)
        self.update()

    def add_tool(self, widget: QWidget) -> QWidget:
        self._tools.addWidget(widget)
        return widget

    def add_tool_separator(self) -> None:
        line = QFrame()
        line.setFrameShape(QFrame.Shape.VLine)
        line.setFixedWidth(9)
        line.setForegroundRole(QPalette.ColorRole.Mid)
        self._tools.addWidget(line)

    def paintEvent(self, event: QPaintEvent) -> None:
        if not self._framed:
            return
        palette = self.palette()
        base = palette.color(QPalette.ColorRole.Base)
        border = QColor(current_tokens(palette).line)
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        frame = QRectF(self.rect()).adjusted(0.5, 0.5, -0.5, -0.5)
        painter.setPen(QPen(border, 1))
        painter.setBrush(base)
        painter.drawRoundedRect(frame, _RADIUS, _RADIUS)
        painter.end()


class EmptyHint(QWidget):
    """What an empty table says instead of showing blank rows: a sentence and, where
    there is one, a button that fills it. It lies over the table's rows and shows only
    while the table has none; the button runs the action and follows its enabled state."""

    def __init__(self, view: QAbstractItemView, text: str, actions: Sequence[QAction] = ()) -> None:
        super().__init__(view.viewport())
        self._view = view
        self.label = secondary(QLabel(text))
        self.label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.label.setWordWrap(True)
        buttons = QHBoxLayout()
        buttons.addStretch(1)
        for action in actions:
            button = QPushButton(action.icon(), action.text().replace("&", ""))
            button.clicked.connect(action.trigger)
            button.setEnabled(action.isEnabled())
            action.enabledChanged.connect(button.setEnabled)
            buttons.addWidget(button)
        buttons.addStretch(1)
        layout = QVBoxLayout(self)
        layout.addStretch(1)
        layout.addWidget(self.label)
        layout.addLayout(buttons)
        layout.addStretch(1)
        view.viewport().installEventFilter(self)
        model = view.model()
        for signal in (model.rowsInserted, model.rowsRemoved, model.modelReset):
            signal.connect(self._update)
        self.setGeometry(view.viewport().rect())
        self._update()

    def set_text(self, text: str) -> None:
        self.label.setText(text)

    def eventFilter(self, watched: QObject, event: QEvent) -> bool:
        if event.type() == QEvent.Type.Resize:
            self.setGeometry(self._view.viewport().rect())
        return False

    def _update(self) -> None:
        self.setVisible(self._view.model().rowCount() == 0)


class ChipLabel(QLabel):
    """A line of facts, each in a quiet rounded chip. The text is set as one string with
    the facts joined by :data:`CHIP_SEPARATOR`; ``text()`` gives it back that way."""

    CHIP_SEPARATOR = "  ·  "
    _PADDING_X = 8
    _PADDING_Y = 2
    _GAP = 6

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setTextFormat(Qt.TextFormat.PlainText)

    def chips(self) -> list[str]:
        return [part for part in self.text().split(self.CHIP_SEPARATOR) if part]

    def sizeHint(self) -> QSize:
        metrics = self.fontMetrics()
        widths = [metrics.horizontalAdvance(chip) + 2 * self._PADDING_X for chip in self.chips()]
        width = sum(widths) + self._GAP * max(len(widths) - 1, 0)
        return QSize(width, metrics.height() + 2 * self._PADDING_Y + 2)

    def minimumSizeHint(self) -> QSize:
        return QSize(0, self.sizeHint().height())

    def paintEvent(self, event: QPaintEvent) -> None:
        palette = self.palette()
        # Relative to the ground it sits on: set backgroundRole Base on a white sheet,
        # or the chips vanish on the dark panel.
        base = palette.color(self.backgroundRole())
        ink = palette.color(QPalette.ColorRole.WindowText)
        fill = mix(base, ink, 0.1)
        metrics = self.fontMetrics()
        height = metrics.height() + 2 * self._PADDING_Y
        top = (self.height() - height) / 2
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        x = 0.0
        for chip in self.chips():
            width = metrics.horizontalAdvance(chip) + 2 * self._PADDING_X
            if x + width > self.width():
                break  # a chip is shown whole or not at all; the tooltip has the rest
            rect = QRectF(x, top, width, height)
            painter.setPen(Qt.PenStyle.NoPen)
            painter.setBrush(fill)
            painter.drawRoundedRect(rect, height / 2, height / 2)
            painter.setPen(ink)
            painter.drawText(rect, Qt.AlignmentFlag.AlignCenter, chip)
            x += width + self._GAP
        painter.end()


class Segments(QWidget):
    """A choice of a few, side by side and joined, each framed in the outline of a field,
    the chosen one tinted with the accent: the view switch of the document head, the
    strand of a feature. Text in the font of the controls (``gui/fonts.py``), as tall as
    a field beside it. ``buttons`` are checkable, one of them checked at a time."""

    chosen = Signal(int)  # the number of the segment clicked

    def __init__(self, texts: Sequence[str], parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
        self.group = QButtonGroup(self)
        self.buttons: list[QPushButton] = []
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        for number, text in enumerate(texts):
            button = _Segment(text, first=number == 0, last=number == len(texts) - 1)
            self.group.addButton(button, number)
            self.buttons.append(button)
            layout.addWidget(button)
        self.group.idClicked.connect(self.chosen)


class _Segment(QPushButton):
    _RADIUS = 4.0

    def __init__(self, text: str, *, first: bool, last: bool) -> None:
        super().__init__(text)
        self.setCheckable(True)
        # A click leaves the focus in the view, and Enter in a dialog stays its main button's.
        self.setFocusPolicy(Qt.FocusPolicy.TabFocus)
        self.setAutoDefault(False)
        self._first, self._last = first, last

    def sizeHint(self) -> QSize:
        width = self.fontMetrics().size(Qt.TextFlag.TextShowMnemonic, self.text()).width()
        width += 2 * SPACE_M
        return QSize(width, super().sizeHint().height())

    def paintEvent(self, event: QPaintEvent) -> None:
        t = current_tokens(self.palette())
        if not self.isEnabled():  # a switch out of use shows no choice
            fill, ink = t.panel, t.text_3
        elif self.isChecked():
            fill, ink = t.accent_tint, t.accent_ink
        else:
            fill, ink = (t.hover if self.underMouse() else t.panel), t.text
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        rect = QRectF(self.rect()).adjusted(0.5, 0.5, -0.5, -0.5)
        # Rounded only on the outside: inner sides run on past the clip, a line divides.
        shape = rect.adjusted(
            0 if self._first else -self._RADIUS, 0, 0 if self._last else self._RADIUS + 1, 0
        )
        painter.setClipRect(self.rect())
        painter.setPen(QColor(t.control_line))
        painter.setBrush(QColor(fill))
        painter.drawRoundedRect(shape, self._RADIUS, self._RADIUS)
        if not self._first:
            painter.drawLine(rect.topLeft(), rect.bottomLeft())
        if self.hasFocus():
            painter.setPen(QPen(QColor(t.focus), 2))
            painter.setBrush(Qt.BrushStyle.NoBrush)
            painter.drawRect(rect.adjusted(2, 2, -2, -2))
        painter.setPen(QColor(ink))
        painter.drawText(
            rect, Qt.AlignmentFlag.AlignCenter | Qt.TextFlag.TextShowMnemonic, self.text()
        )
        painter.end()


class StatusFields(QWidget):
    """Facts side by side in the status bar (the selection: where, how long, GC, ...),
    each a label of its own, a thin line between two."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._labels: list[QLabel] = []
        self._layout = QHBoxLayout(self)
        self._layout.setContentsMargins(0, 0, 0, 0)
        self._layout.setSpacing(2 * SPACE_M)

    def set_fields(self, texts: Sequence[str]) -> None:
        while len(self._labels) < len(texts):
            label = QLabel()
            label.setTextFormat(Qt.TextFormat.PlainText)
            self._labels.append(label)
            self._layout.addWidget(label)
        for number, label in enumerate(self._labels):
            label.setText(texts[number] if number < len(texts) else "")
            label.setVisible(number < len(texts))
        self.update()

    def fields(self) -> list[str]:
        return [label.text() for label in self._labels if not label.isHidden()]

    def paintEvent(self, event: QPaintEvent) -> None:
        shown = [label for label in self._labels if not label.isHidden()]
        painter = QPainter(self)
        painter.setPen(QColor(current_tokens(self.palette()).line_2))
        for left, right in pairwise(shown):
            x = (left.geometry().right() + right.geometry().left() + 1) // 2
            painter.drawLine(x, SPACE_XS, x, self.height() - SPACE_XS)
        painter.end()
