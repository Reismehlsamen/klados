"""The sequencing alignment as a drawing: reference and features on top, each read below
with its bases, its quality and its curves, and a column of names on the left.

Only the columns in view are painted. Where things lie comes from
``gui/alignment_layout.py``. The name column stays when the drawing scrolls sideways;
ruler, reference and features stay when it scrolls down. A click reports the read and
the column, a feature or a name; the window turns that into a selection. Export writes
what is in view, with all reads and the names, as PNG, SVG or PDF.
"""

from __future__ import annotations

from collections.abc import Sequence
from itertools import pairwise
from pathlib import Path

from PySide6.QtCore import QCoreApplication, QEvent, QLocale, QPointF, QRectF, QSizeF, Qt, Signal
from PySide6.QtGui import (
    QColor,
    QFont,
    QFontMetricsF,
    QMouseEvent,
    QPainter,
    QPaintEvent,
    QPen,
    QPolygonF,
    QResizeEvent,
)
from PySide6.QtWidgets import QAbstractScrollArea, QToolTip, QWidget

from core.align import LOW_QUALITY, Difference, DifferenceKind, ReadAlignment
from core.model import TRACE_BASES, Location, SequenceRecord
from gui.alignment_layout import QUALITY_SCALE, AlignmentLayout, FeatureBar, Metrics
from gui.export import EXPORT_SUFFIXES, export_drawing
from gui.feature_style import Theme, class_of, is_displayed
from gui.panel import mix
from gui.sequence_paint import sequence_font
from gui.trace_style import SOLID_FRAME, curve_colour, difference_colour

_GUTTER_PADDING = 10.0


def row_tint(theme: Theme, amount: float = 0.035) -> QColor:
    """A surface a shade towards the ink: the band of the reference, the stretch a read
    covers, the name column."""
    return mix(theme.surface, theme.ink, amount)


def accent(theme: Theme, alpha: float = 1.0) -> QColor:
    """The highlight colour of the palette, for the current read."""
    colour = QColor(theme.selection)
    colour.setAlphaF(alpha)
    return colour


def _tr(text: str) -> str:
    return QCoreApplication.translate("AlignmentView", text)


def kind_label(kind: DifferenceKind) -> str:
    return {
        DifferenceKind.SUBSTITUTION: _tr("Substitution"),
        DifferenceKind.INSERTION: _tr("Insertion"),
        DifferenceKind.DELETION: _tr("Deletion"),
        DifferenceKind.AMBIGUOUS: _tr("Unsure base"),
        DifferenceKind.LOW_QUALITY: _tr("Low quality"),
    }[kind]


class AlignmentView(QAbstractScrollArea):
    column_clicked = Signal(int, int)  # read (-1 for the reference), column of the layout
    read_clicked = Signal(int)  # a name in the name column
    feature_clicked = Signal(int)  # the index of a feature in the record
    view_changed = Signal()  # what is in view, or what is shown, changed

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._font = sequence_font()
        self._label_font = QFont(self.font())
        self._small_font = QFont(self.font())
        self._small_font.setPointSizeF(max(self.font().pointSizeF() * 0.86, 7.0))
        self._name_font = QFont(self.font())
        self._name_font.setWeight(QFont.Weight.DemiBold)
        metrics = QFontMetricsF(self._font)
        small = QFontMetricsF(self._small_font)
        self._metrics = Metrics(
            base_width=round(metrics.horizontalAdvance("W") + 4),
            line_height=round(metrics.height() + 2),
            feature_height=round(small.height() + 5),
        )
        label = QFontMetricsF(self._label_font)
        self.gutter = float(round(min(max(label.horizontalAdvance("M") * 15, 150), 240)))
        self._reference = ""
        self._title = ""
        self._feature_indices: list[int] = []  # the record's index of each feature shown
        self._layout: AlignmentLayout | None = None
        self._read_numbers: list[int] = []  # the read of each placed alignment
        self._selection: Location | None = None
        self._current: tuple[int, Difference | None] | None = None
        self._message = ""
        self.setMouseTracking(True)
        self.viewport().setMouseTracking(True)
        for bar in (self.horizontalScrollBar(), self.verticalScrollBar()):
            bar.valueChanged.connect(self.viewport().update)
            bar.valueChanged.connect(self.view_changed)

    # ------------------------------------------------------------------ what to show

    @property
    def layout_(self) -> AlignmentLayout | None:
        return self._layout

    def set_alignments(
        self,
        record: SequenceRecord | None,
        alignments: Sequence[ReadAlignment],
        message: str = "",
    ) -> None:
        """Show these alignments under the record; with ``message``, only that text."""
        self._message = message
        if record is None or message:
            self._layout = None
            self._reference = ""
            self._read_numbers = []
            self._feature_indices = []
        else:
            self._reference = record.sequence.upper()
            self._title = record.name
            self._read_numbers = [i for i, a in enumerate(alignments) if a.is_placed]
            self._feature_indices = [
                i for i, feature in enumerate(record.features) if is_displayed(feature)
            ]
            self._layout = AlignmentLayout(
                len(record),
                record.is_circular,
                [alignments[i] for i in self._read_numbers],
                self._metrics,
                [record.features[i] for i in self._feature_indices],
            )
        self._update_scroll_bars()
        self.viewport().update()
        self.view_changed.emit()

    def placed_index(self, read: int) -> int | None:
        """The row of a read in the drawing; ``None`` if it is not placed."""
        try:
            return self._read_numbers.index(read)
        except ValueError:
            return None

    def set_selection(self, location: Location | None) -> None:
        self._selection = location
        self.viewport().update()

    def set_current(self, read: int | None, difference: Difference | None = None) -> None:
        """Mark a read as the current one, and frame one of its differences more strongly
        than the others."""
        self._current = None if read is None else (read, difference)
        self.viewport().update()
        self.view_changed.emit()

    @property
    def current_read(self) -> int | None:
        return None if self._current is None else self._current[0]

    def record_feature(self, bar: FeatureBar) -> int:
        """The index in the record of the feature a bar shows."""
        return self._feature_indices[bar.index]

    @property
    def drawing_width(self) -> float:
        """The width the alignment has in the viewport, right of the names."""
        return max(0.0, self.viewport().width() - self.gutter)

    def center_on_column(self, column: int) -> None:
        """Scroll so that a column stands in the middle of the view."""
        if self._layout is not None:
            x = self._layout.x(column) + self._metrics.base_width / 2
            self.horizontalScrollBar().setValue(int(x - self.drawing_width / 2))

    def scroll_to_column(self, column: int) -> None:
        """Bring a column into the middle of the view, unless it is in view already."""
        if self._layout is None:
            return
        x = self._layout.x(column)
        bar = self.horizontalScrollBar()
        width = self.drawing_width
        if bar.value() + width * 0.1 <= x <= bar.value() + width * 0.9:
            return
        bar.setValue(int(x - width / 2))

    def scroll_to_read(self, read: int) -> None:
        index = self.placed_index(read)
        if self._layout is None or index is None:
            return
        rows = self._layout.rows(index)
        bar = self.verticalScrollBar()
        band = self._layout.header_bottom
        height = self.viewport().height()
        if not (bar.value() + band <= rows.top and rows.bottom <= bar.value() + height):
            bar.setValue(int(rows.top - band))

    def ensure_visible(self, location: Location) -> None:
        if self._layout is None or location is None:
            return
        start = location.on_top_strand().segments[0].start
        if start < self._layout.reference_length:
            self.scroll_to_column(self._layout.column_of(start))

    def visible_columns(self) -> tuple[int, int]:
        if self._layout is None:
            return 0, -1
        left = self.horizontalScrollBar().value()
        first = self._layout.column_at_x(left)
        last = self._layout.column_at_x(left + self.drawing_width)
        return first, min(last, self._layout.column_count - 1)

    # ------------------------------------------------------------------ export

    def export(self, path: Path) -> None:
        """Write what is in view, with every read, to a file.

        Raises:
            ValueError: for an unknown suffix, or if there is nothing to export.
            OSError: if the file cannot be written.
        """
        if path.suffix.lower() not in EXPORT_SUFFIXES:
            raise ValueError(f"cannot export an alignment as {path.suffix or '(no suffix)'}")
        if self._layout is None:
            raise ValueError("there is no alignment to export")
        left = float(self.horizontalScrollBar().value())
        width = min(self.drawing_width, self._layout.width - left)
        height = self._layout.height
        theme = Theme.for_export()

        def paint(painter: QPainter) -> None:
            self._paint_all(painter, theme, left, width, height, 0)

        export_drawing(
            path,
            QSizeF(self.gutter + width, height),
            self._title,
            theme.surface,
            paint,
            what="an alignment",
        )

    # ------------------------------------------------------------------ painting

    def paintEvent(self, event: QPaintEvent) -> None:
        theme = Theme.from_palette(self.palette())
        painter = QPainter(self.viewport())
        painter.fillRect(self.viewport().rect(), theme.surface)
        if self._layout is None:
            painter.setPen(theme.secondary_ink)
            painter.drawText(
                QRectF(self.viewport().rect()).adjusted(20, 20, -20, -20),
                Qt.AlignmentFlag.AlignCenter | Qt.TextFlag.TextWordWrap,
                self._message,
            )
            painter.end()
            return
        self._paint_all(
            painter,
            theme,
            float(self.horizontalScrollBar().value()),
            self.drawing_width,
            float(self.viewport().height()),
            self.verticalScrollBar().value(),
        )
        painter.end()

    def _paint_all(
        self, painter: QPainter, theme: Theme, left: float, width: float, height: float, top: float
    ) -> None:
        """The name column, and right of it the columns from ``left`` on, ``width`` wide;
        the reads are scrolled up by ``top``."""
        painter.save()
        painter.setClipRect(QRectF(self.gutter, 0, width, height))
        painter.translate(self.gutter - left, 0)
        self._paint(painter, theme, QRectF(left, 0, width, height), top)
        painter.restore()
        self._paint_gutter(painter, theme, height, top)

    def _paint(self, painter: QPainter, theme: Theme, area: QRectF, top: float) -> None:
        """Paint ``area`` (in columns from the left, rows from the top of what is drawn);
        the reads are scrolled up by ``top``; ruler, reference and features stay."""
        layout = self._layout
        assert layout is not None
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        first = layout.column_at_x(area.left()) - 1
        last = layout.column_at_x(area.right()) + 1
        band = layout.header_bottom

        painter.save()
        painter.setClipRect(QRectF(area.left(), band, area.width(), area.height() - band))
        painter.translate(0, -top)
        reads = QRectF(area.left(), top + band, area.width(), area.height() - band)
        for index in range(len(layout.alignments)):
            rows = layout.rows(index)
            if rows.bottom < reads.top() or rows.top > reads.bottom():
                continue
            self._paint_read_ground(painter, theme, index, reads)
        self._paint_selection(painter, theme, reads)
        for index in range(len(layout.alignments)):
            rows = layout.rows(index)
            if rows.bottom < reads.top() or rows.top > reads.bottom():
                continue
            self._paint_read(painter, theme, index, first, last, reads)
        painter.restore()

        header = QRectF(area.left(), 0, area.width(), band)
        painter.fillRect(header, theme.surface)
        painter.fillRect(
            QRectF(
                area.left(),
                layout.reference_top,
                area.width(),
                layout.reference_bottom - layout.reference_top,
            ),
            row_tint(theme),
        )
        self._paint_selection(painter, theme, header)
        self._paint_ruler_and_reference(painter, theme, first, last)
        self._paint_features(painter, theme, area)
        painter.setPen(QPen(theme.axis, 1))
        painter.drawLine(QPointF(area.left(), band - 0.5), QPointF(area.right(), band - 0.5))

    def _paint_read_ground(self, painter: QPainter, theme: Theme, index: int, area: QRectF) -> None:
        """The stretch a read covers as a faint band, tinted for the current read, and a
        hairline under the read."""
        layout = self._layout
        rows = layout.rows(index)
        current = self._current is not None and self.placed_index(self._current[0]) == index
        if current:
            painter.fillRect(
                QRectF(area.left(), rows.top, area.width(), rows.bottom - rows.top),
                accent(theme, 0.07),
            )
        start, end = layout.read_range(index)
        ground = accent(theme, 0.12) if current else row_tint(theme, 0.045)
        for x0, x1 in self._read_spans(start, end):
            painter.fillRect(
                QRectF(x0, rows.bases - 1, x1 - x0, self._metrics.line_height * 1.4 + 2), ground
            )
        line = QColor(theme.axis)
        line.setAlphaF(0.6)
        painter.setPen(QPen(line, 1))
        painter.drawLine(
            QPointF(area.left(), rows.bottom - 0.5), QPointF(area.right(), rows.bottom - 0.5)
        )

    def _paint_features(self, painter: QPainter, theme: Theme, area: QRectF) -> None:
        layout = self._layout
        m = self._metrics
        painter.setFont(self._small_font)
        metrics = QFontMetricsF(self._small_font)
        for bar in layout.feature_bars:
            kind = class_of(bar.feature)
            y = layout.features_top + bar.lane * m.feature_height + 1.5
            height = m.feature_height - 3
            painter.setPen(QPen(theme.edge(kind), 1))
            painter.setBrush(theme.fill(kind))
            widest: tuple[float, float] = (0.0, 0.0)
            for number, (first, end) in enumerate(bar.spans):
                x0, x1 = layout.x(first), layout.x(end)
                if x1 < area.left() - 20 or x0 > area.right() + 20:
                    continue
                head = 0
                if bar.arrow > 0 and number == len(bar.spans) - 1:
                    head = 1
                elif bar.arrow < 0 and number == 0:
                    head = -1
                painter.drawPolygon(_arrow_bar(x0, x1, y, height, head))
                v0, v1 = max(x0, area.left()), min(x1, area.right())
                if v1 - v0 > widest[1] - widest[0]:
                    widest = (v0, v1)
            room = widest[1] - widest[0] - 10
            if room >= metrics.horizontalAdvance("M") * 2:
                text = metrics.elidedText(bar.label, Qt.TextElideMode.ElideRight, room)
                painter.setPen(theme.text_on_fill(kind))
                painter.drawText(
                    QRectF(widest[0] + 5, y, room, height), Qt.AlignmentFlag.AlignCenter, text
                )
        painter.setBrush(Qt.BrushStyle.NoBrush)

    def _paint_gutter(self, painter: QPainter, theme: Theme, height: float, top: float) -> None:
        """The column of names left of the drawing: the record at the reference, then
        each read with its direction and identity."""
        layout = self._layout
        m = self._metrics
        gutter = self.gutter
        pad = _GUTTER_PADDING
        band = layout.header_bottom
        painter.fillRect(QRectF(0, 0, gutter, height), row_tint(theme, 0.025))
        painter.setPen(QPen(theme.axis, 1))
        painter.drawLine(QPointF(gutter - 0.5, 0), QPointF(gutter - 0.5, height))
        painter.drawLine(QPointF(0, band - 0.5), QPointF(gutter, band - 0.5))
        label = QFontMetricsF(self._name_font)
        painter.setFont(self._name_font)
        painter.setPen(theme.ink)
        painter.drawText(
            QRectF(
                pad,
                layout.reference_top,
                gutter - 2 * pad,
                layout.reference_bottom - layout.reference_top,
            ),
            Qt.AlignmentFlag.AlignVCenter,
            label.elidedText(self._title, Qt.TextElideMode.ElideRight, gutter - 2 * pad),
        )
        if layout.feature_lanes:
            painter.setFont(self._small_font)
            painter.setPen(theme.secondary_ink)
            painter.drawText(
                QRectF(pad, layout.features_top, gutter - 2 * pad, m.feature_height),
                Qt.AlignmentFlag.AlignVCenter,
                _tr("Features"),
            )

        painter.save()
        painter.setClipRect(QRectF(0, band, gutter - 1, height - band))
        painter.translate(0, -top)
        line = QColor(theme.axis)
        line.setAlphaF(0.6)
        small = QFontMetricsF(self._small_font)
        for index, alignment in enumerate(layout.alignments):
            rows = layout.rows(index)
            if rows.bottom < top + band or rows.top > top + height:
                continue
            current = self._current is not None and self.placed_index(self._current[0]) == index
            if current:
                painter.fillRect(
                    QRectF(0, rows.top, gutter - 1, rows.bottom - rows.top), accent(theme, 0.14)
                )
                painter.fillRect(QRectF(0, rows.top, 3, rows.bottom - rows.top), accent(theme))
            painter.setPen(QPen(line, 1))
            painter.drawLine(QPointF(0, rows.bottom - 0.5), QPointF(gutter, rows.bottom - 0.5))
            line_rect = QRectF(pad, rows.bases, gutter - 2 * pad, m.line_height * 1.4)
            identity = _tr("{0} %").format(QLocale().toString(alignment.identity * 100, "f", 1))
            painter.setFont(self._small_font)
            painter.setPen(theme.secondary_ink)
            painter.drawText(
                line_rect, Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignRight, identity
            )
            arrow = "\u2190" if alignment.reverse else "\u2192"
            painter.drawText(line_rect, Qt.AlignmentFlag.AlignVCenter, arrow)
            shift = small.horizontalAdvance("\u2192 ")
            room = line_rect.width() - shift - small.horizontalAdvance(identity) - 8
            painter.setFont(self._name_font)
            painter.setPen(theme.ink)
            painter.drawText(
                line_rect.adjusted(shift, 0, 0, 0),
                Qt.AlignmentFlag.AlignVCenter,
                label.elidedText(alignment.read.name, Qt.TextElideMode.ElideRight, room),
            )
            if rows.bottom - rows.quality >= 2 * small.height():
                problems = len(alignment.problems)
                text = (
                    _tr("1 difference")
                    if problems == 1
                    else _tr("{0} differences").format(QLocale().toString(problems))
                )
                painter.setFont(self._small_font)
                painter.setPen(theme.secondary_ink)
                painter.drawText(
                    QRectF(pad + shift, rows.quality + 2, gutter - 2 * pad, small.height()),
                    Qt.AlignmentFlag.AlignVCenter,
                    text,
                )
        painter.restore()

    def _paint_selection(self, painter: QPainter, theme: Theme, area: QRectF) -> None:
        layout = self._layout
        if self._selection is None:
            return
        for segment in self._selection.on_top_strand().segments:
            if segment.start >= layout.reference_length:
                continue
            start = layout.column_of(segment.start)
            end = layout.column_of(segment.end - 1) + 1 if segment.end > segment.start else start
            x0, x1 = layout.x(start), layout.x(end)
            if x1 - x0 < 2:
                x0, x1 = x0 - 1, x0 + 1
            band = QRectF(x0, area.top(), x1 - x0, area.height())
            painter.fillRect(band, theme.selection)
            # The faint fill alone gets lost in light mode; opaque edges keep the range.
            painter.setPen(QPen(accent(theme), 1))
            painter.drawLine(band.topLeft(), band.bottomLeft())
            painter.drawLine(band.topRight(), band.bottomRight())

    def _paint_ruler_and_reference(
        self, painter: QPainter, theme: Theme, first: int, last: int
    ) -> None:
        layout = self._layout
        m = self._metrics
        width = m.base_width
        painter.setFont(self._label_font)
        painter.setPen(theme.secondary_ink)
        ruler = layout.ruler_height
        for column, position, k in layout.columns_between(first - 10, last + 10):
            if k < 0 and (position + 1) % 10 == 0:
                x = layout.x(column) + width / 2
                painter.drawLine(QPointF(x, ruler - 4), QPointF(x, ruler - 1))
                painter.drawText(
                    QRectF(x - 40, 0, 80, ruler - 4),
                    Qt.AlignmentFlag.AlignHCenter | Qt.AlignmentFlag.AlignBottom,
                    QLocale().toString(position + 1),
                )
        painter.setFont(self._font)
        top, bottom = layout.reference_top, layout.reference_bottom
        painter.setPen(theme.axis)
        painter.drawLine(QPointF(layout.x(first), bottom), QPointF(layout.x(last + 1), bottom))
        for column, position, k in layout.columns_between(first, last):
            rect = QRectF(layout.x(column), top, width, bottom - top)
            painter.setPen(theme.ink if k < 0 else theme.muted)
            painter.drawText(
                rect, Qt.AlignmentFlag.AlignCenter, self._reference[position] if k < 0 else "-"
            )

    def _paint_read(
        self, painter: QPainter, theme: Theme, index: int, first: int, last: int, area: QRectF
    ) -> None:
        layout = self._layout
        m = self._metrics
        width = m.base_width
        alignment = layout.alignments[index]
        oriented = alignment.oriented
        rows = layout.rows(index)
        columns = layout.columns_of(index)
        kinds = layout.kinds_of(index)
        qualities = oriented.qualities
        current = self._current_difference(index)
        tint = difference_colour(theme, 0.28)
        frame = difference_colour(theme)
        painter.setFont(self._font)

        # Bases, with differences tinted and framed: solid for what is wrong, dashed for
        # what is unsure.
        for j, column in enumerate(columns):
            if not first <= column <= last:
                continue
            read_index = alignment.read_columns[j]
            kind = kinds[j]
            cell = QRectF(layout.x(column), rows.bases, width, m.line_height * 1.4)
            if kind is not None and kind is not DifferenceKind.LOW_QUALITY:
                # Low quality shows in the bars and the paler letters; framing it too
                # would bury the real differences at the ends of a read.
                painter.fillRect(cell, tint)
                pen = QPen(frame, 1.2)
                if kind not in SOLID_FRAME:
                    pen.setStyle(Qt.PenStyle.DashLine)
                painter.setPen(pen)
                painter.drawRect(cell.adjusted(0.5, 0.5, -0.5, -0.5))
            low = qualities and read_index >= 0 and qualities[read_index] < LOW_QUALITY
            painter.setPen(theme.secondary_ink if low else theme.ink)
            text = oriented.bases[read_index] if read_index >= 0 else "-"
            painter.drawText(cell, Qt.AlignmentFlag.AlignCenter, text)
        painter.setPen(theme.muted)
        for column in layout.gap_columns(index):
            if first <= column <= last:
                cell = QRectF(layout.x(column), rows.bases, width, m.line_height * 1.4)
                painter.drawText(cell, Qt.AlignmentFlag.AlignCenter, "-")
        if current is not None:
            self._paint_current(painter, theme, index, current)

        # Quality: a bar per base, and a dashed line at the threshold below which a base
        # counts as low quality.
        if qualities:
            bar_colour = mix(theme.muted, theme.surface, 0.25)
            height = m.quality_height
            for j, column in enumerate(columns):
                read_index = alignment.read_columns[j]
                if read_index < 0 or not first <= column <= last:
                    continue
                value = min(qualities[read_index], QUALITY_SCALE) / QUALITY_SCALE * height
                painter.fillRect(
                    QRectF(layout.x(column) + 1, rows.quality + height - value, width - 2, value),
                    bar_colour,
                )
            threshold = rows.quality + height - LOW_QUALITY / QUALITY_SCALE * height
            pen = QPen(theme.secondary_ink, 1, Qt.PenStyle.DashLine)
            painter.setPen(pen)
            start, end = layout.read_range(index)
            for x0, x1 in self._read_spans(start, end):
                x0, x1 = max(x0, area.left()), min(x1, area.right())
                if x0 < x1:
                    painter.drawLine(QPointF(x0, threshold), QPointF(x1, threshold))

        # Curves.
        maximum = layout.curve_maximum(index)
        if maximum <= 0:
            return
        scale = m.trace_height / maximum
        bottom = rows.trace + m.trace_height
        left, right = area.left() - width, area.right() + width
        for channel, base in enumerate(TRACE_BASES):
            curve = oriented.curves[channel]
            # On screen a hairline (one device pixel, width 0): anything wider, even 1 px on
            # a HiDPI screen, makes Qt stroke the curves about five times slower. Exports
            # keep 1 px, which a PDF or SVG viewer would otherwise draw at its thinnest.
            hairline = painter.device() is self.viewport()
            painter.setPen(QPen(curve_colour(theme, base), 0 if hairline else 1))
            for run in layout.anchors(index):
                polygon = QPolygonF()
                for a, b in pairwise(run):
                    if b.x < left or a.x > right:
                        continue
                    for x, value in layout.curve_points(a, b, curve):
                        polygon.append(QPointF(x, bottom - min(value * scale, m.trace_height)))
                if polygon.size() > 1:
                    painter.drawPolyline(polygon)

    def _read_spans(self, start: int, end: int) -> list[tuple[float, float]]:
        layout = self._layout
        if start <= end:
            return [(layout.x(start), layout.x(end + 1))]
        return [(layout.x(start), layout.width), (0.0, layout.x(end + 1))]

    def _current_difference(self, index: int) -> Difference | None:
        if self._current is None or self.placed_index(self._current[0]) != index:
            return None
        return self._current[1]

    def _paint_current(
        self, painter: QPainter, theme: Theme, index: int, difference: Difference
    ) -> None:
        layout = self._layout
        columns = layout.columns_of(index)
        rows = layout.rows(index)
        first = columns[difference.first_column]
        last = columns[difference.last_column]
        if last < first:
            last = first
        rect = QRectF(
            layout.x(first) - 1,
            rows.bases - 1,
            layout.x(last + 1) - layout.x(first) + 2,
            self._metrics.line_height * 1.4 + 2,
        )
        painter.setPen(QPen(theme.ink, 2))
        painter.drawRect(rect)

    # ------------------------------------------------------------------ interaction

    def hit(self, point: QPointF) -> tuple[int, int] | None:
        """The read (``-1`` for the reference) and column at a point of the viewport."""
        if self._layout is None or point.x() < self.gutter:
            return None
        x = point.x() - self.gutter + self.horizontalScrollBar().value()
        y = point.y()
        if y >= self._layout.header_bottom:
            y += self.verticalScrollBar().value()
        if not 0 <= x < self._layout.width:
            return None
        index = self._layout.read_at_y(y)
        if index is None:
            return None
        read = -1 if index < 0 else self._read_numbers[index]
        return read, self._layout.column_at_x(x)

    def mousePressEvent(self, event: QMouseEvent) -> None:
        if event.button() != Qt.MouseButton.LeftButton:
            return super().mousePressEvent(event)
        point = event.position()
        read = self.read_in_gutter(point)
        if read is not None:
            self.read_clicked.emit(read)
            return
        bar = self.feature_at(point)
        if bar is not None:
            self.feature_clicked.emit(self.record_feature(bar))
            return
        found = self.hit(point)
        if found is not None:
            self.column_clicked.emit(*found)

    def read_in_gutter(self, point: QPointF) -> int | None:
        """The read whose name is at a point of the viewport."""
        if self._layout is None or point.x() >= self.gutter:
            return None
        y = point.y()
        if y < self._layout.header_bottom:
            return None
        index = self._layout.read_at_y(y + self.verticalScrollBar().value())
        return None if index is None or index < 0 else self._read_numbers[index]

    def feature_at(self, point: QPointF) -> FeatureBar | None:
        """The feature bar at a point of the viewport."""
        found = self.hit(point)
        if found is None or found[0] != -1:
            return None
        return self._layout.feature_at(found[1], point.y())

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
        read = self.read_in_gutter(point)
        if read is not None:
            alignment = self._layout.alignments[self.placed_index(read)]
            lines = [alignment.read.name]
            if alignment.read.source:
                lines.append(_tr("From {0}").format(alignment.read.source))
            lines.append(
                _tr("Reverse complement of the read") if alignment.reverse else _tr("Forward read")
            )
            lines.append(
                _tr("Identity {0} %").format(QLocale().toString(alignment.identity * 100, "f", 1))
            )
            return "\n".join(lines)
        bar = self.feature_at(point)
        if bar is not None:
            location = bar.feature.location
            return f"{bar.label} ({bar.feature.type})\n{location.to_insdc()}"
        found = self.hit(point)
        if found is None:
            return ""
        read, column = found
        layout = self._layout
        position, k = layout.position_at(column)
        where = (
            _tr("Position {0}").format(QLocale().toString(position + 1))
            if k < 0
            else _tr("Inserted after position {0}").format(QLocale().toString(position + 1))
        )
        if read < 0:
            return where
        index = self.placed_index(read)
        j = layout.column_in_read(index, column)
        if j is None:
            return where
        alignment = layout.alignments[index]
        lines = [f"{alignment.read.name}: {where}"]
        read_index = alignment.read_columns[j]
        if read_index >= 0:
            base = alignment.oriented.bases[read_index]
            text = _tr("Base {0} of the read: {1}").format(QLocale().toString(read_index + 1), base)
            if alignment.oriented.qualities:
                text += _tr(", quality {0}").format(alignment.oriented.qualities[read_index])
            lines.append(text)
        kind = layout.kinds_of(index)[j]
        if kind is not None:
            lines.append(kind_label(kind))
        return "\n".join(lines)

    def resizeEvent(self, event: QResizeEvent) -> None:
        super().resizeEvent(event)
        self._update_scroll_bars()
        self.view_changed.emit()

    def _update_scroll_bars(self) -> None:
        width = self._layout.width if self._layout else 0
        height = self._layout.height if self._layout else 0
        horizontal = self.horizontalScrollBar()
        horizontal.setRange(0, max(0, int(width - self.drawing_width)))
        horizontal.setPageStep(int(self.drawing_width))
        horizontal.setSingleStep(int(self._metrics.base_width * 3))
        vertical = self.verticalScrollBar()
        vertical.setRange(0, max(0, int(height - self.viewport().height())))
        vertical.setPageStep(self.viewport().height())
        vertical.setSingleStep(int(self._metrics.line_height))


def _arrow_bar(x0: float, x1: float, y: float, height: float, head: int) -> QPolygonF:
    """A feature bar from ``x0`` to ``x1``; with ``head`` 1 or -1 pointed on that side."""
    tip = min(height * 0.55, (x1 - x0) / 2) if head else 0.0
    middle = y + height / 2
    bottom = y + height
    if head > 0:
        points = [(x0, y), (x1 - tip, y), (x1, middle), (x1 - tip, bottom), (x0, bottom)]
    elif head < 0:
        points = [(x0 + tip, y), (x1, y), (x1, bottom), (x0 + tip, bottom), (x0, middle)]
    else:
        points = [(x0, y), (x1, y), (x1, bottom), (x0, bottom)]
    return QPolygonF([QPointF(px, py) for px, py in points])
