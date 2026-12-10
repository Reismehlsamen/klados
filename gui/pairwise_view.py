"""A pairwise alignment as a drawing: the names on the left, the two sequences with the
match line between them, their numbers and the consensus, and an overview strip on top.

Only the columns in view are painted; where things lie comes from
``gui/pairwise_layout.py``. Differences are tinted and framed in the colour of the
sequencing alignment (``gui/trace_style.py``): solid for a mismatch or a gap, dashed for
a similar pair; the current difference gets a strong frame. A click reports the row and
the column; the window turns that into a selection. Export writes what is in view.
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QCoreApplication, QEvent, QLocale, QPointF, QRectF, QSizeF, Qt, Signal
from PySide6.QtGui import (
    QFont,
    QFontMetricsF,
    QMouseEvent,
    QPainter,
    QPaintEvent,
    QPen,
    QResizeEvent,
)
from PySide6.QtWidgets import QAbstractScrollArea, QToolTip, QWidget

from core.align import ColumnKind, PairwiseAlignment, PairwiseDifference
from gui.export import EXPORT_SUFFIXES, export_drawing
from gui.feature_style import Theme
from gui.pairwise_layout import PairMetrics, PairwiseLayout
from gui.panel import mix
from gui.sequence_paint import sequence_font
from gui.trace_style import difference_colour


def _tr(text: str) -> str:
    return QCoreApplication.translate("PairwiseView", text)


def column_kind_label(kind: ColumnKind) -> str:
    return {
        ColumnKind.IDENTICAL: _tr("Identical"),
        ColumnKind.SIMILAR: _tr("Similar"),
        ColumnKind.MISMATCH: _tr("Mismatch"),
        ColumnKind.GAP_IN_FIRST: _tr("Only in B"),
        ColumnKind.GAP_IN_SECOND: _tr("Only in A"),
    }[kind]


class PairwiseView(QAbstractScrollArea):
    column_clicked = Signal(str, int)  # row of the layout, column

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._font = sequence_font()
        self._label_font = QFont(self.font())
        metrics = QFontMetricsF(self._font)
        self._metrics = PairMetrics(
            base_width=round(metrics.horizontalAdvance("W") + 4),
            line_height=round(metrics.height() + 2),
        )
        self._layout: PairwiseLayout | None = None
        self._names = ("", "")
        self._title = ""
        self._message = ""
        self._current: PairwiseDifference | None = None
        self._marked: tuple[int, int] | None = None  # columns clicked, first and last
        self._rows = ("", "", "", "")  # aligned first and second, match line, consensus
        self.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.horizontalScrollBar().valueChanged.connect(self.viewport().update)
        self.setMinimumHeight(int(self._empty_layout_height()) + 24)

    def _empty_layout_height(self) -> float:
        from core.align import PairwiseSettings

        empty = PairwiseAlignment("", "", PairwiseSettings(), 0.0, (), (), (), ())
        return PairwiseLayout(empty, self._metrics).height

    # ------------------------------------------------------------------ what to show

    @property
    def layout_(self) -> PairwiseLayout | None:
        return self._layout

    def set_alignment(
        self,
        alignment: PairwiseAlignment | None,
        names: tuple[str, str] = ("", ""),
        numbers=(None, None),
        message: str = "",
    ) -> None:
        """Show an alignment; without one, only ``message``. ``numbers`` turn positions in
        the aligned letters into the positions to show (see ``PairwiseLayout``)."""
        self._message = message
        self._current = None
        self._marked = None
        self._names = names
        self._title = " / ".join(name for name in names if name)
        if alignment is None or not len(alignment):
            self._layout = None
            self._rows = ("", "", "", "")
        else:
            self._rows = (
                alignment.aligned_first(),
                alignment.aligned_second(),
                alignment.match_line(),
                alignment.consensus(),
            )
            gutter = self._gutter_width(names)
            metrics = PairMetrics(
                self._metrics.base_width, self._metrics.line_height, gutter=gutter
            )
            self._layout = PairwiseLayout(alignment, metrics, *numbers)
        self.horizontalScrollBar().setValue(0)
        self._update_scroll_bar()
        self.viewport().update()

    def _gutter_width(self, names: tuple[str, str]) -> float:
        metrics = QFontMetricsF(self._label_font)
        widest = max(
            [metrics.horizontalAdvance(name) for name in names]
            + [metrics.horizontalAdvance(_tr("Consensus"))]
        )
        return min(max(widest + 16, 80.0), 220.0)

    def set_current(self, difference: PairwiseDifference | None) -> None:
        self._current = difference
        self.viewport().update()

    def mark_columns(self, first: int | None, last: int | None = None) -> None:
        """Underlay columns, as a click or a selection marks them."""
        self._marked = None if first is None else (first, last if last is not None else first)
        self.viewport().update()

    def scroll_to_column(self, column: int) -> None:
        """Bring a column into the middle of the view, unless it is in view already."""
        if self._layout is None:
            return
        x = self._layout.x(column)
        bar = self.horizontalScrollBar()
        width = self.viewport().width() - self._layout.metrics.gutter
        if bar.value() + width * 0.1 <= x <= bar.value() + width * 0.9:
            return
        bar.setValue(int(x - width / 2))

    def visible_columns(self) -> tuple[int, int]:
        if self._layout is None:
            return 0, -1
        left = self.horizontalScrollBar().value()
        width = self.viewport().width() - self._layout.metrics.gutter
        first = self._layout.column_at_x(left)
        last = self._layout.column_at_x(left + width)
        return first, min(last, self._layout.column_count - 1)

    # ------------------------------------------------------------------ export

    def export(self, path: Path) -> None:
        """Write what is in view to a file.

        Raises:
            ValueError: for an unknown suffix, or if there is nothing to export.
            OSError: if the file cannot be written.
        """
        if path.suffix.lower() not in EXPORT_SUFFIXES:
            raise ValueError(f"cannot export an alignment as {path.suffix or '(no suffix)'}")
        if self._layout is None:
            raise ValueError("there is no alignment to export")
        layout = self._layout
        left = float(self.horizontalScrollBar().value())
        width = min(float(self.viewport().width()), layout.metrics.gutter + layout.width - left)
        height = layout.height
        theme = Theme.for_export()

        def paint(painter: QPainter) -> None:
            self._paint(painter, theme, left, width, overview=False)

        export_drawing(
            path, QSizeF(width, height), self._title, theme.surface, paint, what="an alignment"
        )

    # ------------------------------------------------------------------ painting

    def paintEvent(self, event: QPaintEvent) -> None:
        theme = Theme.from_palette(self.palette())
        painter = QPainter(self.viewport())
        painter.fillRect(self.viewport().rect(), theme.surface)
        if self._layout is None:
            painter.setPen(theme.secondary_ink)
            painter.drawText(
                QRectF(self.viewport().rect()).adjusted(20, 10, -20, -10),
                Qt.AlignmentFlag.AlignCenter | Qt.TextFlag.TextWordWrap,
                self._message,
            )
            painter.end()
            return
        self._paint(
            painter,
            theme,
            float(self.horizontalScrollBar().value()),
            float(self.viewport().width()),
            overview=True,
        )
        painter.end()

    def _paint(
        self, painter: QPainter, theme: Theme, left: float, width: float, *, overview: bool
    ) -> None:
        """Paint the drawing scrolled by ``left``, ``width`` wide, names in the gutter."""
        layout = self._layout
        assert layout is not None
        m = layout.metrics
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        if overview:
            self._paint_overview(painter, theme, left, width)
        first = layout.column_at_x(left) - 1
        last = layout.column_at_x(left + width - m.gutter) + 1

        painter.save()
        painter.setClipRect(QRectF(m.gutter, 0, max(width - m.gutter, 0), layout.height))
        painter.translate(m.gutter - left, 0)
        self._paint_columns(painter, theme, first, last)
        painter.restore()
        self._paint_names(painter, theme)

    def _paint_overview(self, painter: QPainter, theme: Theme, left: float, width: float) -> None:
        layout = self._layout
        m = layout.metrics
        strip = QRectF(m.gutter, 2, max(width - m.gutter - 2, 1), m.overview_height - 4)
        painter.fillRect(strip, mix(theme.axis, theme.surface, 0.6))
        pixels = int(strip.width())
        solid = difference_colour(theme)
        pale = difference_colour(theme, 0.45)
        for pixel, kind in enumerate(layout.overview(pixels)):
            if kind is None:
                continue
            colour = pale if kind is ColumnKind.SIMILAR else solid
            painter.fillRect(QRectF(strip.left() + pixel, strip.top(), 1, strip.height()), colour)
        # The part in view.
        if layout.width > 0:
            start = left / layout.width * strip.width()
            span = min((width - m.gutter) / layout.width, 1.0) * strip.width()
            painter.setPen(QPen(theme.ink, 1.2))
            painter.setBrush(Qt.BrushStyle.NoBrush)
            painter.drawRect(
                QRectF(strip.left() + start, strip.top(), max(span, 3), strip.height())
            )

    def _paint_columns(self, painter: QPainter, theme: Theme, first: int, last: int) -> None:
        layout = self._layout
        m = layout.metrics
        alignment = layout.alignment
        bw = m.base_width
        first = max(first, 0)
        last = min(last, layout.column_count - 1)
        aligned = self._rows[:2]
        match, consensus = self._rows[2], self._rows[3]
        tint = difference_colour(theme, 0.28)
        frame = difference_colour(theme)

        if self._marked is not None:
            start, end = self._marked
            top = layout.row_top("first")
            bottom = layout.row_top("second") + layout.row_height("second")
            painter.fillRect(
                QRectF(layout.x(start), top, layout.x(end + 1) - layout.x(start), bottom - top),
                theme.selection,
            )

        # Differences: the tint spans both sequences and the match line between them.
        top = layout.row_top("first")
        bottom = layout.row_top("second") + layout.row_height("second")
        for column in range(first, last + 1):
            kind = alignment.kinds[column]
            if kind is ColumnKind.IDENTICAL:
                continue
            cell = QRectF(layout.x(column), top, bw, bottom - top)
            painter.fillRect(cell, tint)
            pen = QPen(frame, 1.0)
            if kind is ColumnKind.SIMILAR:
                pen.setStyle(Qt.PenStyle.DashLine)
            painter.setPen(pen)
            painter.drawRect(cell.adjusted(0.5, 0.5, -0.5, -0.5))
        if self._current is not None:
            current = self._current
            rect = QRectF(
                layout.x(current.first_column) - 1,
                top - 1,
                layout.x(current.last_column + 1) - layout.x(current.first_column) + 2,
                bottom - top + 2,
            )
            painter.setPen(QPen(theme.ink, 2))
            painter.drawRect(rect)

        painter.setFont(self._font)
        for row, letters in (("first", aligned[0]), ("second", aligned[1])):
            row_top, height = layout.row_top(row), layout.row_height(row)
            for column in range(first, last + 1):
                letter = letters[column]
                painter.setPen(theme.muted if letter == "-" else theme.ink)
                painter.drawText(
                    QRectF(layout.x(column), row_top, bw, height),
                    Qt.AlignmentFlag.AlignCenter,
                    letter,
                )
        painter.setPen(theme.secondary_ink)
        row_top, height = layout.row_top("match"), layout.row_height("match")
        for column in range(first, last + 1):
            if match[column] != " ":
                painter.drawText(
                    QRectF(layout.x(column), row_top, bw, height),
                    Qt.AlignmentFlag.AlignCenter,
                    match[column],
                )
        row_top, height = layout.row_top("consensus"), layout.row_height("consensus")
        painter.setPen(theme.axis)
        painter.drawLine(QPointF(layout.x(first), row_top), QPointF(layout.x(last + 1), row_top))
        for column in range(first, last + 1):
            letter = consensus[column]
            painter.setPen(theme.muted if letter in "-X" else theme.secondary_ink)
            painter.drawText(
                QRectF(layout.x(column), row_top, bw, height),
                Qt.AlignmentFlag.AlignCenter,
                letter,
            )

        # Numbers: every tenth residue, above the first and below the second sequence.
        painter.setFont(self._label_font)
        painter.setPen(theme.secondary_ink)
        for which, row, down in (
            ("first", "first_numbers", True),
            ("second", "second_numbers", False),
        ):
            row_top = layout.row_top(row)
            height = m.line_height
            for column, number in layout.ticks(which, first - 6, last + 6):
                x = layout.x(column) + bw / 2
                if down:
                    painter.drawLine(QPointF(x, row_top + height - 3), QPointF(x, row_top + height))
                    flags = Qt.AlignmentFlag.AlignHCenter | Qt.AlignmentFlag.AlignBottom
                    rect = QRectF(x - 40, row_top, 80, height - 3)
                else:
                    painter.drawLine(QPointF(x, row_top), QPointF(x, row_top + 3))
                    flags = Qt.AlignmentFlag.AlignHCenter | Qt.AlignmentFlag.AlignTop
                    rect = QRectF(x - 40, row_top + 3, 80, height)
                painter.drawText(rect, flags, QLocale().toString(number))

    def _paint_names(self, painter: QPainter, theme: Theme) -> None:
        layout = self._layout
        m = layout.metrics
        painter.fillRect(QRectF(0, 0, m.gutter, layout.height), theme.surface)
        painter.setFont(self._label_font)
        metrics = QFontMetricsF(self._label_font)
        labels = (
            ("first", self._names[0] or "A"),
            ("second", self._names[1] or "B"),
            ("consensus", _tr("Consensus")),
        )
        for row, text in labels:
            painter.setPen(theme.secondary_ink if row == "consensus" else theme.ink)
            shown = metrics.elidedText(text, Qt.TextElideMode.ElideMiddle, m.gutter - 12)
            painter.drawText(
                QRectF(4, layout.row_top(row), m.gutter - 8, layout.row_height(row)),
                Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
                shown,
            )

    # ------------------------------------------------------------------ interaction

    def hit(self, point: QPointF) -> tuple[str, int] | None:
        """The row and column at a point of the viewport; the row ``overview`` for the
        strip, with the column it stands for."""
        layout = self._layout
        if layout is None:
            return None
        m = layout.metrics
        if point.x() < m.gutter:
            return None
        if point.y() < m.overview_height:
            pixels = int(self.viewport().width() - m.gutter - 2)
            return "overview", layout.overview_column(point.x() - m.gutter, pixels)
        x = point.x() - m.gutter + self.horizontalScrollBar().value()
        if not 0 <= x < layout.width:
            return None
        row = layout.row_at_y(point.y())
        if row is None:
            return None
        return row, layout.column_at_x(x)

    def mousePressEvent(self, event: QMouseEvent) -> None:
        if event.button() != Qt.MouseButton.LeftButton:
            return super().mousePressEvent(event)
        found = self.hit(event.position())
        if found is None:
            return
        row, column = found
        if row == "overview":
            self.horizontalScrollBar().setValue(
                int(
                    self._layout.x(column)
                    - (self.viewport().width() - self._layout.metrics.gutter) / 2
                )
            )
            return
        self.column_clicked.emit(row, column)

    def viewportEvent(self, event: QEvent) -> bool:
        if event.type() == QEvent.Type.ToolTip:
            text = self._tooltip(QPointF(event.pos()))
            if text:
                QToolTip.showText(event.globalPos(), text, self.viewport())
            else:
                QToolTip.hideText()
            return True
        return super().viewportEvent(event)

    def _tooltip(self, point: QPointF) -> str:
        found = self.hit(point)
        if found is None or found[0] == "overview":
            return ""
        _, column = found
        layout = self._layout
        locale = QLocale()
        lines = [_tr("Column {0}").format(locale.toString(column + 1))]
        for which, name in (("first", self._names[0] or "A"), ("second", self._names[1] or "B")):
            number = layout.number_at(which, column)
            if number is None:
                lines.append(_tr("{0}: gap").format(name))
            else:
                letters = self._rows[0] if which == "first" else self._rows[1]
                lines.append(
                    _tr("{0}: {1} at {2}").format(name, letters[column], locale.toString(number))
                )
        kind = layout.alignment.kinds[column]
        if kind is not ColumnKind.IDENTICAL:
            lines.append(column_kind_label(kind))
        return "\n".join(lines)

    def resizeEvent(self, event: QResizeEvent) -> None:
        super().resizeEvent(event)
        self._update_scroll_bar()

    def _update_scroll_bar(self) -> None:
        layout = self._layout
        bar = self.horizontalScrollBar()
        if layout is None:
            bar.setRange(0, 0)
            return
        visible = self.viewport().width() - layout.metrics.gutter
        bar.setRange(0, max(0, int(layout.width - visible)))
        bar.setPageStep(max(int(visible), 1))
        bar.setSingleStep(int(layout.metrics.base_width * 3))
