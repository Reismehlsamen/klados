"""A row of buttons over the selection in the map or the sequence: the few things one does
with a stretch of bases, where the eye already is.

The buttons run the window's own menu actions, so they are enabled, disabled and named
the way the menus are. The bar lies over the view that last had the focus, above the
selection where there is room and below it otherwise, never on it; it steps aside while
the mouse button is down, so that it does not get in the way of a drag.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from typing import Protocol

import shiboken6
from PySide6.QtCore import (
    QEasingCurve,
    QEvent,
    QObject,
    QPoint,
    QPropertyAnimation,
    QRectF,
    QSize,
    Qt,
)
from PySide6.QtGui import QAction, QColor, QFont, QPainter, QPaintEvent, QPen
from PySide6.QtWidgets import (
    QAbstractScrollArea,
    QGraphicsOpacityEffect,
    QHBoxLayout,
    QToolButton,
    QWidget,
)

from gui.icons import icon
from gui.selection import Selection
from gui.spacing import SPACE_XS
from gui.theme import current_tokens

FADE_MS = 150
_WATCHED_EVENTS = frozenset(
    {
        QEvent.Type.FocusIn,
        QEvent.Type.MouseButtonPress,
        QEvent.Type.MouseButtonRelease,
        QEvent.Type.Resize,
        QEvent.Type.Show,
        QEvent.Type.Hide,
    }
)
_RADIUS = 6.0


class AnchoredView(Protocol):
    def selection_anchor(self, *, labels: bool = True) -> QRectF | None: ...


class _ActionButton(QToolButton):
    """A flat button that runs an action under a shorter name of its own: the menu says
    "Design PCR Primers...", the bar "Design Primers". Enabled and tooltip follow the
    action; the primary one, the first, stands out by weight alone, so that it reads the
    same in both themes."""

    def __init__(self, action: QAction, text: str, parent: QWidget, *, primary: bool) -> None:
        super().__init__(parent)
        self.action_ = action
        self.setText(text)
        if primary:
            font = self.font()
            font.setWeight(QFont.Weight.DemiBold)
            self.setFont(font)
        self.setAutoRaise(True)
        self.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextOnly)
        self.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.clicked.connect(action.trigger)
        action.changed.connect(self._follow)
        self._follow()

    def _follow(self) -> None:
        self.setEnabled(self.action_.isEnabled())
        self.setToolTip(self.action_.toolTip())


class SelectionBar(QWidget):
    def __init__(
        self,
        selection: Selection,
        buttons: Sequence[tuple[QAction, str]],
        more: Callable[[QPoint], None],
        more_text: str,
    ) -> None:
        super().__init__(None)
        self._selection = selection
        self._more = more
        # The views the bar can lie over, each with the scroll area it floats in.
        self._hosts: dict[QWidget, QAbstractScrollArea] = {}
        # Each widget the bar listens to, with the view it belongs to.
        self._watched: dict[QObject, QWidget] = {}
        self.view: QWidget | None = None
        self._pressed = False
        self._suppressed = False

        layout = QHBoxLayout(self)
        layout.setContentsMargins(SPACE_XS, SPACE_XS // 2, SPACE_XS, SPACE_XS // 2)
        layout.setSpacing(0)
        self._buttons = [
            _ActionButton(action, text, self, primary=index == 0)
            for index, (action, text) in enumerate(buttons)
        ]
        for button in self._buttons:
            layout.addWidget(button)
        self.more_button = QToolButton(self)
        self.more_button.setText(more_text)
        # The chevron says that a menu opens; it stands after the word.
        self.more_button.setIcon(icon("next"))
        self.more_button.setIconSize(QSize(12, 12))
        self.more_button.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.more_button.setLayoutDirection(Qt.LayoutDirection.RightToLeft)
        self.more_button.setAutoRaise(True)
        self.more_button.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.more_button.clicked.connect(self._show_more)
        layout.addWidget(self.more_button)
        self.setAttribute(Qt.WidgetAttribute.WA_StyledBackground, False)

        self._opacity = QGraphicsOpacityEffect(self)
        self._opacity.setOpacity(1.0)
        self.setGraphicsEffect(self._opacity)
        self._fade = QPropertyAnimation(self._opacity, b"opacity", self)
        self._fade.setDuration(FADE_MS)
        self._fade.setStartValue(0.0)
        self._fade.setEndValue(1.0)
        self._fade.setEasingCurve(QEasingCurve.Type.OutCubic)
        self.hide()
        selection.changed.connect(self.update_position)

    @property
    def actions_(self) -> list[QAction]:
        """The menu actions behind the buttons, in order."""
        return [button.action_ for button in self._buttons]

    def add_view(self, view: QWidget, host: QAbstractScrollArea) -> None:
        """Let the bar lie over ``view`` (which has ``selection_anchor()``), inside the
        scroll area ``host``; the first view added is where it starts."""
        self._hosts[view] = host
        watched = [view, host]
        if isinstance(view, QAbstractScrollArea):
            watched.append(view.viewport())
        for widget in watched:
            self._watched[widget] = view
            widget.installEventFilter(self)
        for bar in (host.horizontalScrollBar(), host.verticalScrollBar()):
            bar.valueChanged.connect(self.update_position)
        if self.view is None:
            self.follow(view)

    def follow(self, view: QWidget) -> None:
        """Lie over ``view`` from now on."""
        if view is self.view or view not in self._hosts:
            return
        self.view = view
        self.setParent(self._hosts[view])
        self.hide()
        self.update_position()

    def set_suppressed(self, suppressed: bool) -> None:
        """Keep out of the way while something else stands at the selection, such as
        the field for typed bases."""
        self._suppressed = suppressed
        self.update_position()

    def update_position(self) -> None:
        anchor = self._anchor()
        if anchor is None or self._pressed or self._suppressed:
            self.hide()
            return
        area = self._area()
        self.adjustSize()
        width, height = self.width(), self.height()
        gap = SPACE_XS
        x = anchor.center().x() - width / 2
        x = max(area.left() + gap, min(x, area.right() - width - gap))
        # Above the cut labels; with no room there, above the strands, on the labels,
        # rather than below, on the features and translation of the selection.
        strands = self._anchor(labels=False)
        if anchor.top() - gap - height >= area.top():
            y = anchor.top() - gap - height
        elif strands is not None and strands.top() - gap - height >= area.top():
            y = strands.top() - gap - height
        elif anchor.bottom() + gap + height <= area.bottom():
            y = anchor.bottom() + gap
        else:
            # The selection fills the view: the edge it leaves most room at.
            room_above = anchor.top() - area.top()
            room_below = area.bottom() - anchor.bottom()
            y = area.top() + gap if room_above > room_below else area.bottom() - height - gap
        self.move(round(x), round(y))
        if not self.isVisible():
            self.show()
            self.raise_()
            self._fade.stop()
            self._fade.start()

    def _anchor(self, *, labels: bool = True) -> QRectF | None:
        """The visible selection in the coordinates of the host, or ``None``."""
        if self.view is not None and not self.view.isVisible():
            # Its view was hidden (only the sequence shown, say): over one that is not.
            shown = [view for view in self._hosts if view.isVisible()]
            if shown:
                self.follow(shown[0])
        view = self.view
        location = self._selection.location
        if view is None or location is None or location.length == 0 or not view.isVisible():
            return None
        anchor = view.selection_anchor(labels=labels)  # type: ignore[attr-defined]
        host = self.parentWidget()
        if anchor is None or host is None:
            return None
        corner = view.mapTo(host, anchor.topLeft())
        visible = QRectF(corner, anchor.size()).intersected(self._area())
        return None if visible.isEmpty() else visible

    def _area(self) -> QRectF:
        """Where the view can be seen, in the coordinates of the host."""
        host = self.parentWidget()
        assert host is not None
        if isinstance(host, QAbstractScrollArea):
            return QRectF(host.viewport().geometry())
        return QRectF(host.rect())

    def _show_more(self) -> None:
        self._more(self.more_button.mapToGlobal(self.more_button.rect().bottomLeft()))

    # ------------------------------------------------------------------ events

    def eventFilter(self, watched: QObject, event: QEvent) -> bool:
        kind = event.type()
        if kind not in _WATCHED_EVENTS:
            return False
        view = self._watched.get(watched)
        if view is None or not shiboken6.isValid(view) or not shiboken6.isValid(self):
            return False
        if kind in (QEvent.Type.FocusIn, QEvent.Type.MouseButtonPress):
            self.follow(view)
        if kind == QEvent.Type.MouseButtonPress:
            self._pressed = True
            self.hide()
        elif kind == QEvent.Type.MouseButtonRelease:
            self._pressed = False
            self.update_position()
        elif kind in (QEvent.Type.Resize, QEvent.Type.Show, QEvent.Type.Hide) and (
            view is self.view
        ):
            self.update_position()
        return False

    def paintEvent(self, event: QPaintEvent) -> None:
        palette = self.palette()
        tokens = current_tokens(palette)
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.setPen(QPen(QColor(tokens.control_line), 1))
        painter.setBrush(QColor(tokens.panel))
        painter.drawRoundedRect(
            QRectF(self.rect()).adjusted(0.5, 0.5, -0.5, -0.5), _RADIUS, _RADIUS
        )
        painter.end()
