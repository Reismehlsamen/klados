"""The whole reference in one strip under the sequencing alignment.

It shows where the reads lie, where their differences are and which part of the
reference the alignment shows; a click or a drag moves the alignment there. The reads
lie on lanes from ``AlignmentLayout.overview_lanes``; everything else is a scale from
columns to the width of the strip. More reads that overlap than there are lanes pile up
on the last one; where two or more lie there, the lane is drawn taller and darker, and
the tooltip over it says how many (``AlignmentLayout.overview_stacks``).
"""

from __future__ import annotations

from PySide6.QtCore import QLocale, QPointF, QRectF, QSize, Qt
from PySide6.QtGui import QFont, QFontMetricsF, QMouseEvent, QPainter, QPaintEvent, QPen
from PySide6.QtWidgets import QSizePolicy, QWidget

from gui.alignment_layout import OVERVIEW_LANES, tick_numbers, tick_step
from gui.alignment_view import AlignmentView, accent
from gui.feature_style import Theme, class_of
from gui.panel import mix
from gui.trace_style import difference_colour

_MARGIN = 10.0  # left and right of the strip
_FEATURE_ROW = 5.0
_LANE = 7.0  # one lane of reads, with its gap
_BAR = 5.0
_STACK_EXTRA = 2.0  # how far a pile reaches above and below its lane


class AlignmentOverview(QWidget):
    def __init__(self, view: AlignmentView, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.view = view
        self._lanes: list[int] = []
        self._stacks: list[tuple[int, int, int]] = []
        self._font = QFont(self.font())
        self._font.setPointSizeF(max(self.font().pointSizeF() * 0.8, 7.0))
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        self._default_tip = self.tr("Click or drag to move the alignment there")
        self.setToolTip(self._default_tip)
        self.setMouseTracking(True)
        view.view_changed.connect(self._on_view_changed)
        self._on_view_changed()

    # ------------------------------------------------------------------ geometry

    @property
    def _lane_count(self) -> int:
        return 1 + max(self._lanes, default=0)

    def _reads_top(self) -> float:
        return 8 + _FEATURE_ROW + 5

    def _axis_y(self) -> float:
        return self._reads_top() + self._lane_count * _LANE + 3

    def sizeHint(self) -> QSize:
        metrics = QFontMetricsF(self._font)
        return QSize(400, int(self._axis_y() + 4 + metrics.height() + 4))

    def x_of(self, column: float) -> float:
        layout = self.view.layout_
        count = layout.column_count if layout is not None else 1
        return _MARGIN + column / max(count, 1) * (self.width() - 2 * _MARGIN)

    def column_at(self, x: float) -> int:
        layout = self.view.layout_
        if layout is None:
            return 0
        share = (x - _MARGIN) / max(self.width() - 2 * _MARGIN, 1)
        return min(max(int(share * layout.column_count), 0), max(layout.column_count - 1, 0))

    def stack_at(self, x: float, y: float) -> int:
        """How many reads lie on top of each other at this point of the strip (the last
        lane only), or 0."""
        layout = self.view.layout_
        if layout is None or not self._stacks:
            return 0
        top = self._reads_top() + (OVERVIEW_LANES - 1) * _LANE - _STACK_EXTRA
        if not top <= y <= top + _BAR + 2 * _STACK_EXTRA:
            return 0
        column = (x - _MARGIN) / max(self.width() - 2 * _MARGIN, 1) * layout.column_count
        return next((depth for first, end, depth in self._stacks if first <= column < end), 0)

    # ------------------------------------------------------------------ painting

    def paintEvent(self, event: QPaintEvent) -> None:
        theme = Theme.from_palette(self.palette())
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.fillRect(self.rect(), theme.surface)
        painter.setPen(QPen(theme.axis, 1))
        painter.drawLine(QPointF(0, 0.5), QPointF(self.width(), 0.5))
        layout = self.view.layout_
        if layout is None or layout.column_count == 0:
            painter.end()
            return
        axis = self._axis_y()

        # The reference with its features on top.
        y = 8.0
        painter.fillRect(
            QRectF(_MARGIN, y + _FEATURE_ROW / 2 - 0.5, self.width() - 2 * _MARGIN, 1), theme.axis
        )
        for bar in layout.feature_bars:
            colour = theme.fill(class_of(bar.feature))
            for first, end in bar.spans:
                x0, x1 = self.x_of(first), self.x_of(end)
                painter.fillRect(QRectF(x0, y, max(x1 - x0, 1.5), _FEATURE_ROW), colour)

        # The reads, then where they pile up, then the differences on top of both, so
        # that a pile never hides a difference of a read in it.
        read = self.view.current_read
        current = None if read is None else self.view.placed_index(read)
        plain = mix(theme.muted, theme.surface, 0.45)
        painter.setPen(Qt.PenStyle.NoPen)
        for index, lane in enumerate(self._lanes):
            top = self._reads_top() + lane * _LANE
            first, last = layout.read_range(index)
            spans = (
                [(first, last + 1)]
                if first <= last
                else [(first, layout.column_count), (0, last + 1)]
            )
            painter.setBrush(accent(theme) if index == current else plain)
            for start, end in spans:
                x0, x1 = self.x_of(start), self.x_of(end)
                painter.drawRoundedRect(QRectF(x0, top, max(x1 - x0, 2), _BAR), 2, 2)
        # Where reads lie on top of each other, in the last lane: taller and darker, so it
        # is no longer one read that is meant.
        painter.setBrush(mix(theme.muted, theme.surface, 0.1))
        top = self._reads_top() + (OVERVIEW_LANES - 1) * _LANE - _STACK_EXTRA
        for first, end, _ in self._stacks:
            x0, x1 = self.x_of(first), self.x_of(end)
            painter.drawRoundedRect(QRectF(x0, top, max(x1 - x0, 2), _BAR + 2 * _STACK_EXTRA), 2, 2)
        mark = difference_colour(theme)
        for index, lane in enumerate(self._lanes):
            top = self._reads_top() + lane * _LANE
            for column in layout.difference_columns(index):
                x = self.x_of(column + 0.5)
                painter.fillRect(QRectF(x - 1, top - 1, 2, _BAR + 2), mark)
        painter.setBrush(Qt.BrushStyle.NoBrush)

        # Numbered ticks along the reference.
        metrics = QFontMetricsF(self._font)
        painter.setFont(self._font)
        painter.setPen(QPen(theme.axis, 1))
        painter.drawLine(QPointF(_MARGIN, axis), QPointF(self.width() - _MARGIN, axis))
        length = layout.reference_length
        label_width = metrics.horizontalAdvance(QLocale().toString(length)) + 16
        step = tick_step(length, max(int((self.width() - 2 * _MARGIN) / label_width), 1))
        for number in tick_numbers(length, step):
            x = self.x_of(layout.column_of(number - 1))
            painter.setPen(QPen(theme.axis, 1))
            painter.drawLine(QPointF(x, axis), QPointF(x, axis + 3))
            painter.setPen(theme.secondary_ink)
            painter.drawText(
                QRectF(
                    min(max(x - label_width / 2, 0.0), self.width() - label_width),
                    axis + 3,
                    label_width,
                    metrics.height() + 2,
                ),
                Qt.AlignmentFlag.AlignHCenter | Qt.AlignmentFlag.AlignTop,
                QLocale().toString(number),
            )

        # What the alignment shows.
        first, last = self.view.visible_columns()
        x0, x1 = self.x_of(first), self.x_of(last + 1)
        if x1 - x0 < 4:
            x0, x1 = (x0 + x1) / 2 - 2, (x0 + x1) / 2 + 2
        window = QRectF(x0, 3, x1 - x0, axis - 3)
        painter.setPen(QPen(accent(theme), 1.5))
        painter.setBrush(accent(theme, 0.10))
        painter.drawRoundedRect(window, 3, 3)
        painter.end()

    # ------------------------------------------------------------------ events

    def _on_view_changed(self) -> None:
        layout = self.view.layout_
        lanes = layout.overview_lanes() if layout is not None else []
        self._stacks = layout.overview_stacks(lanes) if layout is not None else []
        if lanes != self._lanes:
            self._lanes = lanes
            self.setFixedHeight(self.sizeHint().height())
        self.update()

    def mousePressEvent(self, event: QMouseEvent) -> None:
        if event.button() == Qt.MouseButton.LeftButton:
            self.view.center_on_column(self.column_at(event.position().x()))

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        if event.buttons() & Qt.MouseButton.LeftButton:
            self.view.center_on_column(self.column_at(event.position().x()))
            return
        depth = self.stack_at(event.position().x(), event.position().y())
        self.setToolTip(
            self.tr("{0} reads lie on top of each other here").format(depth)
            if depth
            else self._default_tip
        )
