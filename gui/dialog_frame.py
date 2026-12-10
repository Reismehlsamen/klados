"""The frame every dialog shares.

A white header names the dialog, lists its facts (the region, the file) and, when there
is more than one, its steps; a "?" in the corner holds what used to be explanatory text.
The pages sit on the same white; the footer on the window colour says what happened and
carries the buttons, the primary one in the accent. Painted from the tokens, without
style sheets, so light and dark follow the palette.

A dialog in steps subclasses :class:`StepDialog` and adds pages with
:meth:`StepDialog.add_step`; a dialog of one page is a :class:`StepDialog` with one step
(no step row, no Back). The helpers at the end lay out the pages alike: section
headings instead of group boxes, forms with the labels in front, ranges as
"min to max, optimum".
"""

from __future__ import annotations

from html import escape

from PySide6.QtCore import QCoreApplication, QPoint, QRectF, QSize, Qt, Signal
from PySide6.QtGui import (
    QColor,
    QFont,
    QFontMetrics,
    QKeySequence,
    QPainter,
    QPainterPath,
    QPaintEvent,
    QPalette,
    QPen,
)
from PySide6.QtWidgets import (
    QAbstractButton,
    QAbstractSpinBox,
    QDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QStackedWidget,
    QToolButton,
    QToolTip,
    QVBoxLayout,
    QWidget,
)

from gui.fonts import FIGURE_FAMILY
from gui.icons import icon
from gui.panel import ChipLabel, secondary
from gui.spacing import SPACE_L, SPACE_M, SPACE_S, SPACE_XL, SPACE_XS
from gui.theme import current_tokens

_TITLE_PIXELS = 18
_CIRCLE = 22
_RADIUS = 6.0


class PrimaryButton(QPushButton):
    """The one button that moves the dialog on, filled with the accent."""

    def __init__(self, text: str = "", parent: QWidget | None = None) -> None:
        super().__init__(text, parent)
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        font = QFont(self.font())
        font.setWeight(QFont.Weight.DemiBold)
        self.setFont(font)

    def sizeHint(self) -> QSize:
        hint = super().sizeHint()
        width = self.fontMetrics().horizontalAdvance(self.text()) + 2 * SPACE_L
        return QSize(max(hint.width(), width, 96), max(hint.height(), 30))

    def paintEvent(self, event: QPaintEvent) -> None:
        t = current_tokens(self.palette())
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        rect = QRectF(self.rect()).adjusted(1.5, 1.5, -1.5, -1.5)
        if not self.isEnabled():
            fill, ink = QColor(t.line), QColor(t.text_3)
        elif self.isDown():
            fill, ink = QColor(t.accent_ink), QColor("#FFFFFF")
        elif self.underMouse():
            fill, ink = QColor(t.accent_hover), QColor("#FFFFFF")
        else:
            fill, ink = QColor(t.accent), QColor("#FFFFFF")
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(fill)
        painter.drawRoundedRect(rect, _RADIUS, _RADIUS)
        if self.hasFocus():
            painter.setPen(QPen(QColor(t.focus), 2))
            painter.setBrush(Qt.BrushStyle.NoBrush)
            painter.drawRoundedRect(rect.adjusted(-0.5, -0.5, 0.5, 0.5), _RADIUS + 1, _RADIUS + 1)
        painter.setPen(ink)
        painter.setFont(self.font())
        painter.drawText(rect, Qt.AlignmentFlag.AlignCenter, self.text().replace("&", ""))
        painter.end()


class HelpButton(QToolButton):
    """The "?" in the corner of a dialog: pointing at it or clicking it (also F1) shows
    the explanation of the page in front. Hidden while there is none."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setIcon(icon("help"))
        self.setIconSize(QSize(20, 20))
        self.setAutoRaise(True)
        self.setCursor(Qt.CursorShape.WhatsThisCursor)
        self.setShortcut(QKeySequence(QKeySequence.StandardKey.HelpContents))
        self.setAccessibleName(self.tr("Help"))
        self.clicked.connect(self.show_help)
        self._text = ""
        self.hide()

    def help_text(self) -> str:
        return self._text

    def set_help(self, text: str) -> None:
        self._text = text
        # Rich text, so that the tip wraps instead of running across the screen.
        self.setToolTip(f"<p>{_escape(text)}</p>" if text else "")
        self.setVisible(bool(text))

    def show_help(self) -> None:
        if self._text:
            QToolTip.showText(
                self.mapToGlobal(QPoint(0, self.height())), self.toolTip(), self, self.rect(), 30000
            )


def _escape(text: str) -> str:
    return escape(text).replace("\n\n", "</p><p>").replace("\n", "<br>")


class _StepButton(QAbstractButton):
    """One step of the row: a numbered circle and its name. Done steps show a tick and
    can be clicked to go back; the step in front is filled with the accent."""

    DONE, CURRENT, AHEAD = range(3)

    def __init__(self, number: int, text: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.number = number
        self.setText(text)
        self.state = self.AHEAD
        self.setAccessibleName(text)

    def set_state(self, state: int, reachable: bool) -> None:
        self.state = state
        self.setEnabled(reachable)
        self.setCursor(
            Qt.CursorShape.PointingHandCursor if reachable else Qt.CursorShape.ArrowCursor
        )
        self.setFocusPolicy(Qt.FocusPolicy.TabFocus if reachable else Qt.FocusPolicy.NoFocus)
        self.update()

    def _label_font(self) -> QFont:
        font = QFont(self.font())
        if self.state == self.CURRENT:
            font.setWeight(QFont.Weight.DemiBold)
        return font

    def sizeHint(self) -> QSize:
        width = _CIRCLE + SPACE_S + _bold_width(self, self.text()) + 2
        return QSize(width, _CIRCLE + 4)

    def paintEvent(self, event: QPaintEvent) -> None:
        t = current_tokens(self.palette())
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        top = (self.height() - _CIRCLE) / 2
        circle = QRectF(1, top, _CIRCLE - 2, _CIRCLE - 2)
        hovered = self.isEnabled() and self.underMouse() and self.state != self.CURRENT
        if self.state == self.CURRENT:
            painter.setPen(Qt.PenStyle.NoPen)
            painter.setBrush(QColor(t.accent))
            painter.drawEllipse(circle)
            ink = QColor("#FFFFFF")
        elif self.state == self.DONE:
            painter.setPen(QPen(QColor(t.accent), 1.5) if hovered else Qt.PenStyle.NoPen)
            painter.setBrush(QColor(t.accent_tint))
            painter.drawEllipse(circle)
            ink = QColor(t.accent_ink)
        else:
            painter.setPen(QPen(QColor(t.line_2), 1.5))
            painter.setBrush(Qt.BrushStyle.NoBrush)
            painter.drawEllipse(circle.adjusted(0.75, 0.75, -0.75, -0.75))
            ink = QColor(t.text_3)
        if self.state == self.DONE:
            tick = QPainterPath()
            c = circle.center()
            tick.moveTo(c.x() - 4.2, c.y() + 0.2)
            tick.lineTo(c.x() - 1.2, c.y() + 3.2)
            tick.lineTo(c.x() + 4.5, c.y() - 3.2)
            pen = QPen(ink, 1.8)
            pen.setCapStyle(Qt.PenCapStyle.RoundCap)
            pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
            painter.setPen(pen)
            painter.setBrush(Qt.BrushStyle.NoBrush)
            painter.drawPath(tick)
        else:
            number_font = QFont(self.font())
            number_font.setWeight(QFont.Weight.DemiBold)
            number_font.setPixelSize(12)
            painter.setFont(number_font)
            painter.setPen(ink)
            painter.drawText(circle, Qt.AlignmentFlag.AlignCenter, str(self.number))

        label = QRectF(_CIRCLE + SPACE_S, 0, self.width() - _CIRCLE - SPACE_S, self.height())
        painter.setFont(self._label_font())
        if self.state == self.AHEAD:
            painter.setPen(QColor(t.text_3))
        elif hovered:
            painter.setPen(QColor(t.accent_ink))
        else:
            painter.setPen(QColor(t.text))
        left = Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft
        painter.drawText(label, left, self.text())
        if self.hasFocus():
            painter.setPen(QPen(QColor(t.focus), 2))
            painter.setBrush(Qt.BrushStyle.NoBrush)
            painter.drawRoundedRect(QRectF(self.rect()).adjusted(1, 1, -1, -1), 4, 4)
        painter.end()

    def enterEvent(self, event) -> None:
        self.update()
        super().enterEvent(event)

    def leaveEvent(self, event) -> None:
        self.update()
        super().leaveEvent(event)


def _bold_width(widget: QWidget, text: str) -> int:
    font = QFont(widget.font())
    font.setWeight(QFont.Weight.DemiBold)
    return QFontMetrics(font).horizontalAdvance(text)


class _Connector(QWidget):
    """The short line between two steps; in the accent once the step before is done."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.done = False
        self.setFixedSize(28, _CIRCLE + 4)

    def paintEvent(self, event: QPaintEvent) -> None:
        t = current_tokens(self.palette())
        painter = QPainter(self)
        painter.setPen(QPen(QColor(t.accent if self.done else t.line_2), 1.5))
        y = self.height() / 2
        painter.drawLine(QPoint(SPACE_XS, round(y)), QPoint(self.width() - SPACE_XS, round(y)))
        painter.end()


class StepRail(QWidget):
    """The row of steps under the title. Clicking a done step goes back to it."""

    step_clicked = Signal(int)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.buttons: list[_StepButton] = []
        self._connectors: list[_Connector] = []
        self._layout = QHBoxLayout(self)
        self._layout.setContentsMargins(0, 0, 0, 0)
        self._layout.setSpacing(SPACE_XS)
        self._layout.addStretch(1)

    def add(self, text: str) -> None:
        if self.buttons:
            connector = _Connector(self)
            self._connectors.append(connector)
            self._layout.insertWidget(self._layout.count() - 1, connector)
        button = _StepButton(len(self.buttons) + 1, text, self)
        index = len(self.buttons)
        button.clicked.connect(lambda: self.step_clicked.emit(index))
        self.buttons.append(button)
        self._layout.insertWidget(self._layout.count() - 1, button)

    def set_current(self, current: int) -> None:
        for index, button in enumerate(self.buttons):
            if index < current:
                button.set_state(_StepButton.DONE, True)
            elif index == current:
                button.set_state(_StepButton.CURRENT, False)
            else:
                button.set_state(_StepButton.AHEAD, False)
        for index, connector in enumerate(self._connectors):
            connector.done = index < current
            connector.update()


class StepDialog(QDialog):
    """A dialog in steps, or of one page.

    ``add_step`` adds a page with its name in the step row, its help for the "?" and the
    text of the primary button while it is in front (``Next`` unless given; the last
    step's names what finishing does). Moving on asks :meth:`leave_step`, which may refuse
    after saying why with :meth:`set_message`; then :meth:`enter_step` runs for the new
    page. The primary button on the last step calls :meth:`finish`, which accepts.
    """

    step_changed = Signal(int)

    def __init__(self, title: str, parent: QWidget | None = None, *, facts: str = "") -> None:
        super().__init__(parent)
        self.setWindowTitle(title)
        self._titles: list[str] = []
        self._helps: list[str] = []
        self._next_texts: list[str] = []
        self._current = 0

        self.title_label = QLabel(title)
        title_font = QFont(FIGURE_FAMILY)
        title_font.setPixelSize(_TITLE_PIXELS)
        title_font.setWeight(QFont.Weight.DemiBold)
        self.title_label.setFont(title_font)
        self.facts_label = ChipLabel()
        self.facts_label.setBackgroundRole(QPalette.ColorRole.Base)
        self.facts_label.setText(facts)
        self.facts_label.setVisible(bool(facts))
        self.help_button = HelpButton()
        self.rail = StepRail()
        self.rail.step_clicked.connect(self.go_to)
        self.rail.hide()

        title_row = QHBoxLayout()
        title_row.setSpacing(SPACE_M)
        title_row.addWidget(self.title_label)
        title_row.addWidget(self.facts_label, alignment=Qt.AlignmentFlag.AlignVCenter)
        title_row.addStretch(1)
        title_row.addWidget(self.help_button, alignment=Qt.AlignmentFlag.AlignTop)

        self.pages = QStackedWidget()
        sheet = QWidget()
        sheet.setAutoFillBackground(True)
        sheet.setBackgroundRole(QPalette.ColorRole.Base)
        sheet_layout = QVBoxLayout(sheet)
        sheet_layout.setContentsMargins(SPACE_XL, SPACE_L, SPACE_XL, SPACE_L)
        sheet_layout.setSpacing(SPACE_L)
        sheet_layout.addLayout(title_row)
        sheet_layout.addWidget(self.rail)
        sheet_layout.addWidget(self.pages, stretch=1)

        self.message = secondary(QLabel())
        self.message.setWordWrap(True)
        self.message.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.cancel_button = QPushButton(self.tr("Cancel"))
        self.cancel_button.setAutoDefault(False)
        self.cancel_button.clicked.connect(self.reject)
        self.back_button = QPushButton(self.tr("Back"))
        self.back_button.setAutoDefault(False)
        self.back_button.clicked.connect(self.back)
        self.next_button = PrimaryButton(self.tr("Next"))
        self.next_button.setDefault(True)
        self.next_button.clicked.connect(self.next_step)

        footer = QWidget()
        self._footer = QHBoxLayout(footer)
        self._footer.setContentsMargins(SPACE_XL, SPACE_M, SPACE_XL, SPACE_M)
        self._footer.setSpacing(SPACE_S)
        self._footer.addWidget(self.message, stretch=1)
        self._footer.addSpacing(SPACE_L)
        self._footer.addWidget(self.cancel_button)
        self._footer.addSpacing(SPACE_M)
        self._footer.addWidget(self.back_button)
        self._footer.addWidget(self.next_button)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        layout.addWidget(sheet, stretch=1)
        layout.addWidget(footer)
        self._extra: list[tuple[QWidget, set[int] | None]] = []

    # ------------------------------------------------------------------ building

    def add_step(self, title: str, page: QWidget, *, help: str = "", next_text: str = "") -> int:
        index = len(self._titles)
        self._titles.append(title)
        self._helps.append(help)
        self._next_texts.append(next_text)
        self.pages.addWidget(page)
        self.rail.add(title)
        self.rail.setVisible(len(self._titles) > 1)
        self._show(self._current)
        return index

    def set_help(self, step: int, text: str) -> None:
        self._helps[step] = text
        if step == self._current:
            self.help_button.set_help(text)

    def set_next_text(self, step: int, text: str) -> None:
        self._next_texts[step] = text
        if step == self._current:
            self._show(step)

    def add_footer_button(self, button: QWidget, steps: set[int] | None = None) -> QWidget:
        """A secondary button left of Cancel, shown on ``steps`` (all if ``None``)."""
        if isinstance(button, QPushButton):
            button.setAutoDefault(False)
        self._footer.insertWidget(self._footer.indexOf(self.cancel_button), button)
        self._extra.append((button, steps))
        button.setVisible(steps is None or self._current in steps)
        return button

    def set_facts(self, text: str) -> None:
        self.facts_label.setText(text)
        self.facts_label.setVisible(bool(text))
        self.facts_label.updateGeometry()

    # ------------------------------------------------------------------ moving

    def current_step(self) -> int:
        return self._current

    def step_count(self) -> int:
        return len(self._titles)

    def is_last_step(self) -> bool:
        return self._current == len(self._titles) - 1

    def next_step(self) -> None:
        if self.is_last_step():
            self.finish()
            return
        if not self.leave_step(self._current):
            return
        self._show(self._current + 1)

    def back(self) -> None:
        if self._current > 0:
            self._show(self._current - 1)

    def go_to(self, step: int) -> None:
        """Back to a done step; forwards only one step, through :meth:`next_step`."""
        if step < self._current:
            self._show(step)
        elif step == self._current + 1:
            self.next_step()

    def _show(self, step: int) -> None:
        changed = step != self._current or self.pages.currentIndex() != step
        self._current = step
        self.pages.setCurrentIndex(step)
        self.rail.set_current(step)
        self.help_button.set_help(self._helps[step] if step < len(self._helps) else "")
        last = step == len(self._titles) - 1
        text = self._next_texts[step] if step < len(self._next_texts) else ""
        self.next_button.setText(text or (self.tr("Done") if last else self.tr("Next")))
        self.next_button.updateGeometry()
        self.back_button.setVisible(step > 0)
        for button, steps in self._extra:
            button.setVisible(steps is None or step in steps)
        if changed:
            self.set_message("")
            self.enter_step(step)
            self.step_changed.emit(step)

    # ------------------------------------------------------------------ hooks

    def leave_step(self, step: int) -> bool:
        """Whether the dialog may move on from ``step``; say why not with set_message."""
        return True

    def enter_step(self, step: int) -> None:
        """Runs after ``step`` came to the front."""

    def finish(self) -> None:
        self.accept()

    # ------------------------------------------------------------------ footer

    def set_message(self, text: str, *, warning: bool = False) -> None:
        """A line in the footer: what happened, or (``warning``) what keeps it from going on."""
        self.message.setText(text)
        t = current_tokens(self.palette())
        palette = self.message.palette()
        palette.setColor(
            self.message.foregroundRole(), QColor(t.warn_text if warning else t.text_3)
        )
        self.message.setPalette(palette)


# ---------------------------------------------------------------------- page helpers


def page(*widgets: QWidget) -> tuple[QWidget, QVBoxLayout]:
    """An empty page and its layout, without margins (the frame has them)."""
    widget = QWidget()
    layout = QVBoxLayout(widget)
    layout.setContentsMargins(0, 0, 0, 0)
    layout.setSpacing(SPACE_S)
    for child in widgets:
        layout.addWidget(child)
    return widget, layout


def section(text: str) -> QLabel:
    """The heading of a part of a page, in place of a group box."""
    label = QLabel(text)
    font = QFont(label.font())
    font.setWeight(QFont.Weight.DemiBold)
    label.setFont(font)
    label.setContentsMargins(0, SPACE_S, 0, 0)
    return label


def form_layout() -> QFormLayout:
    """A form with the labels in front, the fields at their own width."""
    form = QFormLayout()
    form.setContentsMargins(0, 0, 0, 0)
    form.setHorizontalSpacing(SPACE_L)
    form.setVerticalSpacing(SPACE_S)
    form.setLabelAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter)
    form.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.FieldsStayAtSizeHint)
    form.setRowWrapPolicy(QFormLayout.RowWrapPolicy.DontWrapRows)
    return form


def range_row(
    low: QAbstractSpinBox, high: QAbstractSpinBox, optimum: QAbstractSpinBox | None = None
) -> QWidget:
    """``low`` to ``high`` and, if given, ``Optimum`` after it, for one form row."""
    row = QWidget()
    layout = QHBoxLayout(row)
    layout.setContentsMargins(0, 0, 0, 0)
    layout.setSpacing(SPACE_S)
    layout.addWidget(low)
    layout.addWidget(QLabel("\u2013"))
    layout.addWidget(high)
    if optimum is not None:
        layout.addSpacing(SPACE_M)
        layout.addWidget(secondary(QLabel(QCoreApplication.translate("StepDialog", "Optimum"))))
        layout.addWidget(optimum)
    layout.addStretch(1)
    return row


def hint(text: str = "") -> QLabel:
    """A quiet line on a page, for a count or a state, not for explanations (those go
    behind the "?")."""
    label = secondary(QLabel(text))
    label.setWordWrap(True)
    return label
