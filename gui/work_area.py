"""The work area of a file: map A and sequence B in a splitter, tools C on the right.

Below :data:`gui.shell_layout.WIDE_FROM` A stands over B, and C folds to the strip of its
tabs at the right edge: a click on a tab opens C over the views, a click on the tab
shown or Escape closes it again, from C, A or B. Over the views C casts a shadow and
takes the strip's place, which keeps its room so that the views do not move. Beside
the views a click on the tab shown folds C to the same strip, and the views take the room;
C starts folded. Tab and selection stay as they are.

A line runs along the left edge of C (or of the strip while C is folded) with a grip in
its middle that opens and folds C in either arrangement; over the views it lies on C's
edge, so that the views end at a line.
"""

from __future__ import annotations

from PySide6.QtCore import QEvent, QObject, QPoint, QRect, QRectF, QSize, Qt, Signal
from PySide6.QtGui import (
    QColor,
    QGuiApplication,
    QKeySequence,
    QPainter,
    QPainterPath,
    QPaintEvent,
    QPalette,
    QResizeEvent,
    QShortcut,
)
from PySide6.QtWidgets import QFrame, QHBoxLayout, QSplitter, QToolButton, QWidget

from gui.panel import Panel
from gui.shell_layout import WIDE_FROM, Arrangement, arrangement
from gui.spacing import SPACE_S
from gui.theme import current_tokens
from gui.tool_panel import ToolPanel

# How wide C is, beside the views and over them.
TOOLS_WIDTH = 560
SHADOW = 16  # how far C's shadow reaches over the views
SHADOW_DROP = 4  # and how much further down
GRIP_SIZE = QSize(14, 48)


class _Shadow(QWidget):
    """C's shadow over the views, painted behind C. Not a graphics effect on C: that
    would draw and blur all of C again on every repaint, each step of a scrolled table."""

    def __init__(self, parent: QWidget) -> None:
        super().__init__(parent)
        self.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)
        self.hide()

    def paintEvent(self, event: QPaintEvent) -> None:
        colour = QColor(current_tokens(self.palette()).shadow)  # light or dark, as now
        darkest = colour.alphaF()
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.setPen(Qt.PenStyle.NoPen)
        rect = QRectF(self.rect())
        for step in range(SHADOW):  # rings from the outer edge in, darker towards C
            ring = QPainterPath()
            ring.addRoundedRect(rect.adjusted(step, step, -step, -step), SHADOW, SHADOW)
            inner = rect.adjusted(step + 1, step + 1, -step - 1, -step - 1)
            if step < SHADOW - 1:
                ring.addRoundedRect(inner, SHADOW, SHADOW)  # odd-even fill: only the ring
            colour.setAlphaF(darkest * ((step + 1) / SHADOW) ** 2)
            painter.fillPath(ring, colour)
        painter.end()


class WorkArea(QWidget):
    tools_shown = Signal(bool)  # C open, beside the views or over them, or folded

    def __init__(self, map_panel: Panel, sequence_panel: Panel, tools: ToolPanel) -> None:
        super().__init__()
        self.tools = tools
        self.views = QSplitter(Qt.Orientation.Horizontal)
        self.views.addWidget(map_panel)
        self.views.addWidget(sequence_panel)
        self.split = QSplitter(Qt.Orientation.Horizontal)
        self.split.addWidget(self.views)
        # The gaps between the panels are the splitter handles, as wide as the margin.
        for splitter in (self.views, self.split):
            splitter.setHandleWidth(8)
            splitter.setChildrenCollapsible(False)
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(SPACE_S)
        layout.addWidget(self.split, stretch=1)
        layout.addWidget(tools.strip)
        tools.strip_clicked.connect(self._on_strip_clicked)
        tools.tab_bar.tabBarClicked.connect(self._on_tab_clicked)
        self.tools_folded = True  # beside the views too: C as the strip alone, at first
        # Only while C is open over the views: otherwise Esc stays with A and B (clear the
        # selection). A field that wants Esc itself takes it first (ShortcutOverride).
        self._escape = QShortcut(QKeySequence(Qt.Key.Key_Escape), self, self.close_tools)
        self._escape.setContext(Qt.ShortcutContext.WidgetWithChildrenShortcut)
        self._escape.setEnabled(False)
        self.shadow = _Shadow(self)
        self.line = QFrame(self)
        self.line.setFrameShape(QFrame.Shape.VLine)
        self.line.setFrameShadow(QFrame.Shadow.Plain)
        self.line.setForegroundRole(QPalette.ColorRole.Mid)
        # Beside the views the line lies on the splitter handle, which stays draggable.
        self.line.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)
        self.grip = QToolButton(self)
        self.grip.setFixedSize(GRIP_SIZE)
        self.grip.clicked.connect(self._toggle_tools)
        for widget in (tools, tools.strip):  # the line follows wherever they go
            widget.installEventFilter(self)
        self.tools_shown.connect(lambda _shown: self._place_grip())
        self.arrangement: Arrangement | None = None
        self._arrange(arrangement(WIDE_FROM))

    def minimumSizeHint(self) -> QSize:
        # As narrow as A over B with the strip: the window can always shrink to the
        # laptop arrangement, and the wide one only starts where A, B and C fit.
        panels = [self.views.widget(i).minimumSizeHint().width() for i in range(2)]
        width = max(panels) + SPACE_S + self.tools.strip.sizeHint().width()
        return QSize(width, super().minimumSizeHint().height())

    def resizeEvent(self, event: QResizeEvent) -> None:
        super().resizeEvent(event)
        arranged = arrangement(self.window().width())
        if arranged.side_by_side and self.width() < self._side_by_side_width():
            arranged = arrangement(WIDE_FROM - 1)  # say, the file tree takes the room
        self._arrange(arranged)
        self._place_tools()
        self._place_grip()

    def eventFilter(self, watched: QObject, event: QEvent) -> bool:
        if event.type() in (
            QEvent.Type.Move,
            QEvent.Type.Resize,
            QEvent.Type.Show,
            QEvent.Type.Hide,
        ):
            self._place_grip()
        return super().eventFilter(watched, event)

    def _side_by_side_width(self) -> int:
        panels = (self.views.widget(0), self.views.widget(1), self.tools)
        return sum(p.minimumSizeHint().width() for p in panels) + 2 * self.split.handleWidth()

    def open_tools(self) -> None:
        """Open C over the views, or beside them again after it was folded."""
        self.tools_folded = False  # also beside the views, should the window widen
        if self.arrangement.tools_overlay:
            self._place_tools()
            self.tools.strip.hide()
            self.tools.show()
            self.tools.raise_()
            self.shadow.show()
            self.shadow.stackUnder(self.tools)
            self.tools.setFocus()
            self._escape.setEnabled(True)
        else:
            self._show_beside()
        self.tools_shown.emit(True)

    def close_tools(self) -> None:
        """Fold C to the strip at the right edge."""
        self.tools_folded = True
        if self.arrangement.tools_overlay:
            self.tools.hide()
            self.tools.strip.show()
            self.shadow.hide()
            self._escape.setEnabled(False)
        else:
            self._show_beside()
        self.tools_shown.emit(False)

    def _show_beside(self) -> None:
        self.tools.setVisible(not self.tools_folded)
        self.tools.strip.setVisible(self.tools_folded)
        if not self.tools_folded:
            self.split.setSizes([max(self.width() - TOOLS_WIDTH, 1), TOOLS_WIDTH])

    def _arrange(self, arranged: Arrangement) -> None:
        if arranged == self.arrangement:
            return
        self.arrangement = arranged
        policy = self.tools.strip.sizePolicy()
        policy.setRetainSizeWhenHidden(arranged.tools_overlay)
        self.tools.strip.setSizePolicy(policy)
        self.views.setOrientation(
            Qt.Orientation.Horizontal if arranged.side_by_side else Qt.Orientation.Vertical
        )
        # A over B: the circle needs its half of the height.
        self.views.setStretchFactor(0, 2 if arranged.side_by_side else 1)
        self.views.setStretchFactor(1, 3 if arranged.side_by_side else 1)
        half = self.height() // 2  # this resize's height: the views get all of it
        self.views.setSizes([2000, 3000] if arranged.side_by_side else [half, half])
        self._escape.setEnabled(False)
        self.shadow.hide()
        if arranged.tools_overlay:
            self.tools.setParent(self)  # out of the splitter, over the views
            self.tools.hide()
            self.tools.strip.show()
        else:
            self.split.addWidget(self.tools)
            self.split.setStretchFactor(0, 1)
            self.split.setStretchFactor(1, 0)
            self._show_beside()
        self.tools_shown.emit(not self.tools.isHidden())

    def _place_tools(self) -> None:
        if not self.arrangement.tools_overlay:
            return
        right = self.width()  # over the strip, which hides while C is open
        width = min(TOOLS_WIDTH, right)
        self.tools.setGeometry(QRect(right - width, 0, width, self.height()))
        self.shadow.setGeometry(
            self.tools.geometry().adjusted(
                -SHADOW, -SHADOW + SHADOW_DROP, SHADOW, SHADOW + SHADOW_DROP
            )
        )

    def _place_grip(self) -> None:
        folded = self.tools.isHidden()
        beside = self.tools.strip if folded else self.tools
        x = beside.mapTo(self, QPoint(0, 0)).x()
        if folded or not self.arrangement.tools_overlay:
            x -= SPACE_S // 2  # the middle of the gap; over the views C has none
        self.line.setGeometry(x - 1, 0, 3, self.height())
        self.grip.move(x - self.grip.width() // 2, (self.height() - self.grip.height()) // 2)
        self.grip.setArrowType(Qt.ArrowType.LeftArrow if folded else Qt.ArrowType.RightArrow)
        text = self.tr("Show tables") if folded else self.tr("Hide tables")
        self.grip.setToolTip(text)
        self.grip.setAccessibleName(text)
        self.line.raise_()
        self.grip.raise_()

    def _toggle_tools(self) -> None:
        if self.tools.isHidden():
            self.open_tools()
        else:
            self.close_tools()

    def _on_tab_clicked(self, index: int) -> None:
        if _left_click() and index == self.tools.tab_bar.currentIndex():
            self.close_tools()

    def _on_strip_clicked(self, index: int) -> None:
        if not _left_click():
            return
        if self.tools.isVisible() and index == self.tools.tab_bar.currentIndex():
            self.close_tools()
            return
        self.tools.tab_bar.setCurrentIndex(index)
        self.open_tools()


def _left_click() -> bool:
    # Qt reports a click on a tab for every button; only the left one folds C.
    return QGuiApplication.mouseButtons() == Qt.MouseButton.LeftButton
