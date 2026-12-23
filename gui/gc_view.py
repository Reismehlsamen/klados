"""The drawing of the GC curve: axis, grid, the line of the whole molecule's GC, the curve.

The geometry comes from ``gui/gc_layout.py``; this widget only puts the plot area under
the labels and paints what the layout gives it. Screen and print paint through the same
method, so the page shows what the screen does.

The whole molecule lies across the width: there is nothing to scroll or zoom, and the
layout never gives back more columns than the plot is wide, so 200 kb draws as fast as a
plasmid. The curve carries the reading, so it takes the ink; the line of the whole
molecule's GC is dashed in ``Theme.muted`` because it is read against, and the axis with
its grid says nothing on its own (``Theme.axis``).
"""

from __future__ import annotations

from PySide6.QtCore import QEvent, QPointF, QRectF, QSize, QSizeF, Qt, Signal
from PySide6.QtGui import (
    QFont,
    QFontMetricsF,
    QMouseEvent,
    QPainter,
    QPainterPath,
    QPaintEvent,
    QPen,
)
from PySide6.QtPrintSupport import QPrinter
from PySide6.QtWidgets import QSizePolicy, QWidget

from core.analysis.gc import GcProfile
from gui.export import print_drawing
from gui.feature_style import Theme
from gui.fonts import keep_system_font
from gui.gc_layout import CurveLayout, layout_curve
from gui.spacing import SPACE_S, SPACE_XS

#: The size of the printed curve, in the pixels its fonts are sized in.
PRINT_SIZE = QSizeF(1000, 360)
_PRINT_FONT_PIXELS = 11
_MIN_PLOT = QSizeF(80, 40)


def _percent(fraction: float) -> str:
    return f"{round(fraction * 100)} %"


class GcCurveView(QWidget):
    """Shows a GC profile and tells which window the pointer is on."""

    hovered = Signal(int)  # the index of the window, -1 off the curve
    picked = Signal(int)  # a window was clicked

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        keep_system_font(self)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        self.setMouseTracking(True)
        self.profile: GcProfile | None = None
        self.selected: tuple[int, int] | None = None  # bases selected in the source
        self._hovered = -1
        # The last layout, kept while profile and plot size hold: with a step of one base
        # on 200 kb it costs 26 ms, which every mouse move must not pay (tools/measure_gc.py).
        self._cached: tuple[GcProfile, float, float, CurveLayout] | None = None

    def sizeHint(self) -> QSize:
        return QSize(640, 260)

    def set_profile(self, profile: GcProfile | None) -> None:
        self.profile = profile
        self._hovered = -1
        self._cached = None
        self.update()

    def set_selected(self, selected: tuple[int, int] | None) -> None:
        """The stretch of bases the source has selected, drawn as a band behind the curve."""
        if selected != self.selected:
            self.selected = selected
            self.update()

    # --- the pointer ---------------------------------------------------------------------

    def layout_now(self) -> CurveLayout | None:
        """The layout for the plot area as it is; ``None`` while there is nothing to draw."""
        profile = self.profile
        if profile is None or not profile.fractions:
            return None
        plot = self._plot_area(QRectF(self.rect()), QFontMetricsF(self.font()))
        return self._layout_for(profile, plot)

    def _layout_for(self, profile: GcProfile, plot: QRectF) -> CurveLayout | None:
        """The layout for a plot area, computed once per profile and size."""
        if plot.width() < _MIN_PLOT.width() or plot.height() < _MIN_PLOT.height():
            return None
        cached = self._cached
        if cached is not None:
            held, width, height, layout = cached
            if held is profile and width == plot.width() and height == plot.height():
                return layout
        layout = layout_curve(profile, width=plot.width(), height=plot.height())
        self._cached = (profile, plot.width(), plot.height(), layout)
        return layout

    def window_at(self, point: QPointF) -> int:
        """The window under a point of the widget, -1 outside the plot area."""
        layout = self.layout_now()
        if layout is None:
            return -1
        plot = self._plot_area(QRectF(self.rect()), QFontMetricsF(self.font()))
        if not plot.adjusted(0, -SPACE_S, 0, SPACE_S).contains(point):
            return -1
        return layout.point_at_x(point.x() - plot.left())

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        index = self.window_at(event.position())
        if index != self._hovered:
            self._hovered = index
            self.hovered.emit(index)
            self.update()

    def leaveEvent(self, event: QEvent) -> None:
        super().leaveEvent(event)
        if self._hovered != -1:
            self._hovered = -1
            self.hovered.emit(-1)
            self.update()

    def mousePressEvent(self, event: QMouseEvent) -> None:
        if event.button() is not Qt.MouseButton.LeftButton:
            super().mousePressEvent(event)
            return
        index = self.window_at(event.position())
        if index >= 0:
            self.picked.emit(index)

    # --- painting ------------------------------------------------------------------------

    def paintEvent(self, _event: QPaintEvent) -> None:
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        theme = Theme.from_palette(self.palette())
        painter.fillRect(self.rect(), theme.surface)
        self.paint(painter, theme, QRectF(self.rect()), hovered=self._hovered)

    def print_to(self, printer: QPrinter, caption: str) -> None:
        """Print the curve on one page under ``caption``, in the light theme.

        Raises:
            ValueError: if there is nothing to print.
            OSError: if printing cannot be started.
        """
        if self.profile is None or not self.profile.fractions:
            raise ValueError("there is no curve to print")
        if not printer.docName():
            printer.setDocName(caption)
        font = QFont(self.font())
        font.setPixelSize(_PRINT_FONT_PIXELS)
        theme = Theme.for_export()

        def paint(painter: QPainter) -> None:
            painter.setRenderHint(QPainter.RenderHint.Antialiasing)
            painter.setFont(font)
            page = QRectF(QPointF(0, 0), PRINT_SIZE)
            painter.fillRect(page, theme.surface)
            self.paint(
                painter,
                theme,
                page.adjusted(SPACE_S, SPACE_S, -SPACE_S, -SPACE_S),
                hovered=-1,
                caption=caption,
            )

        print_drawing(printer, PRINT_SIZE, paint)

    def paint(
        self,
        painter: QPainter,
        theme: Theme,
        area: QRectF,
        *,
        hovered: int,
        caption: str = "",
    ) -> None:
        """Paint the curve into ``area``; the same for the screen and the page.

        A caption stands above the plot: the page needs to say what it shows, the screen
        has the tab and the fields for that.
        """
        profile = self.profile
        if profile is None or not profile.fractions:
            return
        metrics = QFontMetricsF(painter.font())
        if caption:
            painter.setPen(theme.ink)
            box = QRectF(area.left(), area.top(), area.width(), metrics.height())
            painter.drawText(box, Qt.AlignmentFlag.AlignLeft, caption)
            area = area.adjusted(0, metrics.height() + SPACE_S, 0, 0)
        plot = self._plot_area(area, metrics)
        layout = self._layout_for(profile, plot)
        if layout is None:
            return
        self._paint_selection(painter, theme, plot, layout)
        self._paint_grid(painter, theme, plot, layout, metrics)
        self._paint_overall(painter, theme, plot, layout)
        self._paint_curve(painter, theme, plot, layout)
        if hovered >= 0:
            self._paint_hovered(painter, theme, plot, layout, hovered)

    def _plot_area(self, area: QRectF, metrics: QFontMetricsF) -> QRectF:
        """What is left of the panel once the numbers of both axes have their room."""
        left = metrics.horizontalAdvance("100 %") + SPACE_S
        bottom = metrics.height() + SPACE_XS
        return area.adjusted(left, metrics.height() / 2, -SPACE_S, -bottom)

    def _paint_selection(
        self, painter: QPainter, theme: Theme, plot: QRectF, layout: CurveLayout
    ) -> None:
        if self.selected is None:
            return
        start, end = self.selected
        left = plot.left() + layout.x_at_position(start)
        right = plot.left() + layout.x_at_position(end)
        if right < left:  # a selection over the origin: both ends of the curve
            painter.fillRect(
                QRectF(plot.left(), plot.top(), right - plot.left(), plot.height()), theme.selection
            )
            right = plot.right()
        painter.fillRect(
            QRectF(left, plot.top(), max(right - left, 1.0), plot.height()), theme.selection
        )

    def _paint_grid(
        self,
        painter: QPainter,
        theme: Theme,
        plot: QRectF,
        layout: CurveLayout,
        metrics: QFontMetricsF,
    ) -> None:
        painter.setPen(QPen(theme.axis, 1.0))
        for fraction in layout.grid:
            y = plot.top() + layout.y_of(fraction)
            painter.drawLine(QPointF(plot.left(), y), QPointF(plot.right(), y))
        painter.setPen(theme.muted)
        for fraction in layout.grid:
            y = plot.top() + layout.y_of(fraction)
            box = QRectF(
                plot.left() - metrics.horizontalAdvance("100 %") - SPACE_S,
                y - metrics.height() / 2,
                metrics.horizontalAdvance("100 %"),
                metrics.height(),
            )
            painter.drawText(
                box, Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter, _percent(fraction)
            )
        for position in layout.ticks:
            x = plot.left() + layout.x_at_position(position - 1)
            painter.setPen(QPen(theme.axis, 1.0))
            painter.drawLine(QPointF(x, plot.bottom()), QPointF(x, plot.bottom() + SPACE_XS))
            painter.setPen(theme.muted)
            text = str(position)  # plain digits, as the maps write their positions
            wide = metrics.horizontalAdvance(text) + SPACE_S  # measured: a long one fits too
            box = QRectF(x - wide / 2, plot.bottom() + SPACE_XS, wide, metrics.height())
            painter.drawText(box, Qt.AlignmentFlag.AlignHCenter | Qt.AlignmentFlag.AlignTop, text)

    def _paint_overall(
        self, painter: QPainter, theme: Theme, plot: QRectF, layout: CurveLayout
    ) -> None:
        if layout.profile.overall is None:
            return
        pen = QPen(theme.muted, 1.0, Qt.PenStyle.DashLine)
        painter.setPen(pen)
        y = plot.top() + layout.y_of(layout.profile.overall)
        painter.drawLine(QPointF(plot.left(), y), QPointF(plot.right(), y))

    def _paint_curve(
        self, painter: QPainter, theme: Theme, plot: QRectF, layout: CurveLayout
    ) -> None:
        painter.setPen(QPen(theme.ink, 1.4))
        painter.setBrush(Qt.BrushStyle.NoBrush)
        for run in layout.runs:
            path = QPainterPath()
            path.moveTo(plot.left() + run[0].x, plot.top() + layout.y_of(run[0].high))
            for column in run[1:]:
                path.lineTo(plot.left() + column.x, plot.top() + layout.y_of(column.high))
            # Back along the lows: where a column holds several points, this draws the
            # whole spread; where it holds one, it retraces the line it came along.
            for column in reversed(run):
                path.lineTo(plot.left() + column.x, plot.top() + layout.y_of(column.low))
            painter.drawPath(path)

    def _paint_hovered(
        self, painter: QPainter, theme: Theme, plot: QRectF, layout: CurveLayout, index: int
    ) -> None:
        if index >= len(layout.profile.fractions):
            return
        x = plot.left() + layout.x_at_position(layout.profile.center(index))
        painter.setPen(QPen(theme.muted, 1.0))
        painter.drawLine(QPointF(x, plot.top()), QPointF(x, plot.bottom()))
        fraction = layout.profile.fractions[index]
        if fraction is not None:
            painter.setBrush(theme.ink)
            painter.setPen(Qt.PenStyle.NoPen)
            painter.drawEllipse(QPointF(x, plot.top() + layout.y_of(fraction)), 2.5, 2.5)
