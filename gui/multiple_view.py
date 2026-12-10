"""A multiple alignment as a drawing: the names on the left, one row per sequence, the
consensus and the conservation line below.

Only what is in view is painted; where things lie comes from ``gui/multiple_layout.py``.
A residue that differs from the consensus is tinted in the colour of the other alignment
windows (``gui/trace_style.py``) and written in full ink, the others in the secondary
colour, so that differences stand out without relying on colour alone. A click reports the
sequence and the column; the tab turns that into a selection. Export writes what is in
view, and so does printing.

A block of rows and columns is selected by dragging (or Shift and a click, or Shift and the
arrow keys), whole rows on their names, whole columns on the ruler. The view changes
nothing itself: dragging the block with Ctrl (Command on macOS), and the keys for gaps,
report what is wanted (``slide_wanted`` and the others), and the tab edits.
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

from PySide6.QtCore import QCoreApplication, QEvent, QLocale, QPointF, QRectF, QSizeF, Qt, Signal
from PySide6.QtGui import (
    QFont,
    QFontMetricsF,
    QKeyEvent,
    QMouseEvent,
    QPainter,
    QPaintEvent,
    QPen,
    QResizeEvent,
)
from PySide6.QtPrintSupport import QPrinter
from PySide6.QtWidgets import QAbstractScrollArea, QToolTip, QWidget

from core.align import MultipleAlignment, slide_limits
from gui.export import EXPORT_SUFFIXES, export_drawing, print_drawing
from gui.feature_style import Theme
from gui.multiple_layout import Block, MultipleLayout, MultipleMetrics
from gui.sequence_paint import sequence_font
from gui.trace_style import difference_colour


def _tr(text: str) -> str:
    return QCoreApplication.translate("MultipleView", text)


_ARROWS = {
    Qt.Key.Key_Left: (0, -1),
    Qt.Key.Key_Right: (0, 1),
    Qt.Key.Key_Up: (-1, 0),
    Qt.Key.Key_Down: (1, 0),
}


class MultipleView(QAbstractScrollArea):
    residue_clicked = Signal(int, int)  # sequence (-1 for consensus), column
    block_changed = Signal()
    slide_wanted = Signal(int)  # the selected block, by this many columns
    gaps_wanted = Signal()  # before the selected block, as wide as it is
    gaps_unwanted = Signal(bool)  # in the block, or (True) the column before it
    rows_move_wanted = Signal(int)  # the selected rows, down or (negative) up

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._font = sequence_font()
        self._label_font = QFont(self.font())
        metrics = QFontMetricsF(self._font)
        self._metrics = MultipleMetrics(
            base_width=round(metrics.horizontalAdvance("W") + 4),
            line_height=round(metrics.height() + 2),
        )
        self._alignment: MultipleAlignment | None = None
        self._layout: MultipleLayout | None = None
        self._message = ""
        self._marked: tuple[int, int] | None = None  # sequence, column
        self._block: Block | None = None
        self._anchor: tuple[int, int] | None = None  # where the block was started
        self._cursor: tuple[int, int] | None = None  # and the corner that moves
        self._dragging = False
        self._slide_from: int | None = None  # the column a slide was started at
        self._slide_by = 0
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self.horizontalScrollBar().valueChanged.connect(self.viewport().update)
        self.verticalScrollBar().valueChanged.connect(self.viewport().update)

    @property
    def layout_(self) -> MultipleLayout | None:
        return self._layout

    def set_alignment(self, alignment: MultipleAlignment | None, message: str = "") -> None:
        self._alignment = alignment if alignment is not None and len(alignment) else None
        self._message = message
        self._marked = None
        self._dragging = False
        self._slide_from, self._slide_by = None, 0
        if self._alignment is None:
            self._layout = None
        else:
            names = QFontMetricsF(self._label_font)
            widest = max(
                [names.horizontalAdvance(name) for name in self._alignment.names]
                + [names.horizontalAdvance(_tr("Consensus"))]
            )
            metrics = MultipleMetrics(
                self._metrics.base_width,
                self._metrics.line_height,
                gutter=min(max(widest + 16, 80.0), 240.0),
            )
            self._layout = MultipleLayout(len(self._alignment), len(self._alignment.rows), metrics)
        kept = self._block
        if kept is not None and self._layout is not None:
            kept = kept.within(self._layout.sequence_count, self._layout.column_count)
        self.select_block(kept if self._layout is not None else None)
        self._update_scroll_bars()
        self.viewport().update()

    @property
    def block(self) -> Block | None:
        """The rows and columns selected."""
        return self._block

    def select_block(self, block: Block | None) -> None:
        self._block = block
        if block is None:
            self._anchor = self._cursor = None
        else:
            self._anchor = (block.first_row, block.start)
            self._cursor = (block.last_row - 1, block.end - 1)
            self._marked = None
        self.block_changed.emit()
        self.viewport().update()

    def _span(self, anchor: tuple[int, int], cursor: tuple[int, int]) -> None:
        self.select_block(Block.spanning(anchor, cursor))
        self._anchor, self._cursor = anchor, cursor

    def mark(self, sequence: int | None, column: int | None = None) -> None:
        """Mark a column of the consensus, or one residue, which is a block of one."""
        self._marked = None
        if sequence is None or column is None:
            self.select_block(None)
        elif sequence < 0:
            self.select_block(None)
            self._marked = (sequence, column)
        else:
            self._span((sequence, column), (sequence, column))
        self.viewport().update()

    def scroll_to_column(self, column: int) -> None:
        if self._layout is None:
            return
        x = self._layout.x(column)
        bar = self.horizontalScrollBar()
        width = self.viewport().width() - self._layout.metrics.gutter
        if not bar.value() + width * 0.1 <= x <= bar.value() + width * 0.9:
            bar.setValue(int(x - width / 2))

    # ------------------------------------------------------------------ export

    def export(self, path: Path) -> None:
        """Write what is in view sideways, with all sequences, to a file.

        Raises:
            ValueError: for an unknown suffix, or if there is nothing to export.
            OSError: if the file cannot be written.
        """
        if path.suffix.lower() not in EXPORT_SUFFIXES:
            raise ValueError(f"cannot export an alignment as {path.suffix or '(no suffix)'}")
        size, paint = self._in_view()
        title = " / ".join(self._alignment.names[:3])
        export_drawing(path, size, title, Theme.for_export().surface, paint, what="an alignment")

    def print_to(self, printer: QPrinter) -> None:
        """Print what is in view sideways, with all sequences, on one page.

        Raises:
            ValueError: if there is nothing to print.
            OSError: if printing cannot be started.
        """
        print_drawing(printer, *self._in_view())

    def _in_view(self) -> tuple[QSizeF, Callable[[QPainter], None]]:
        """The size of what is in view sideways, with all sequences, and how to paint it."""
        if self._layout is None:
            raise ValueError("there is no alignment to export")
        layout = self._layout
        left = float(self.horizontalScrollBar().value())
        width = min(float(self.viewport().width()), layout.metrics.gutter + layout.width - left)
        theme = Theme.for_export()

        def paint(painter: QPainter) -> None:
            self._paint(painter, theme, left, 0.0, width, layout.height, selection=False)

        return QSizeF(width, layout.height), paint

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
        else:
            self._paint(
                painter,
                theme,
                float(self.horizontalScrollBar().value()),
                float(self.verticalScrollBar().value()),
                float(self.viewport().width()),
                float(self.viewport().height()),
            )
        painter.end()

    def _paint(
        self,
        painter: QPainter,
        theme: Theme,
        left: float,
        top: float,
        width: float,
        height: float,
        *,
        selection: bool = True,
    ) -> None:
        layout = self._layout
        alignment = self._alignment
        m = layout.metrics
        bw = m.base_width
        first = max(layout.column_at_x(left) - 1, 0)
        last = min(layout.column_at_x(left + width - m.gutter) + 1, layout.column_count - 1)
        tint = difference_colour(theme, 0.28)

        painter.save()
        painter.setClipRect(QRectF(m.gutter, 0, max(width - m.gutter, 0), height))
        painter.translate(m.gutter - left, -top)
        # Ruler: every tenth column of the alignment.
        painter.setFont(self._label_font)
        painter.setPen(theme.secondary_ink)
        for column in layout.ticks(first - 6, last + 6):
            x = layout.x(column) + bw / 2
            painter.drawLine(QPointF(x, layout.ruler_height - 3), QPointF(x, layout.ruler_height))
            painter.drawText(
                QRectF(x - 40, 0, 80, layout.ruler_height - 3),
                Qt.AlignmentFlag.AlignHCenter | Qt.AlignmentFlag.AlignBottom,
                QLocale().toString(column + 1),
            )
        painter.setFont(self._font)
        rows = layout.rows_between(top, top + height)
        if selection and self._marked is not None:
            painter.fillRect(
                QRectF(layout.x(self._marked[1]), layout.consensus_top, bw, layout.row_height),
                theme.selection,
            )
        block = self._block if selection else None
        for row in rows:
            letters = alignment.rows[row]
            differs = alignment.differs_from_consensus(row)
            y = layout.sequence_top(row)
            for column in range(first, last + 1):
                cell = QRectF(layout.x(column), y, bw, layout.row_height)
                letter = letters[column]
                if block is not None and block.contains(row, column):
                    # The selection covers the tint of a difference, as in the sequence view.
                    painter.fillRect(cell, theme.selection)
                    painter.setPen(theme.ink)
                elif differs[column]:
                    painter.fillRect(cell, tint)
                    painter.setPen(theme.ink)
                else:
                    painter.setPen(theme.muted if letter == "-" else theme.secondary_ink)
                painter.drawText(cell, Qt.AlignmentFlag.AlignCenter, letter)
        if block is not None:
            # The frame tells the selection from the tint of a difference.
            painter.setBrush(Qt.BrushStyle.NoBrush)
            if self._slide_by:
                painter.setPen(QPen(theme.ink, 1, Qt.PenStyle.DashLine))
                painter.drawRect(self._block_rect(block.moved(columns=self._slide_by)))
            painter.setPen(QPen(theme.ink, 1))
            painter.drawRect(self._block_rect(block))
        consensus = alignment.consensus()
        conservation = alignment.conservation()
        painter.setPen(theme.axis)
        painter.drawLine(
            QPointF(layout.x(first), layout.consensus_top),
            QPointF(layout.x(last + 1), layout.consensus_top),
        )
        for column in range(first, last + 1):
            for y, text in (
                (layout.consensus_top, consensus[column]),
                (layout.conservation_top, conservation[column]),
            ):
                if text != " ":
                    painter.setPen(theme.ink)
                    painter.drawText(
                        QRectF(layout.x(column), y, bw, layout.row_height),
                        Qt.AlignmentFlag.AlignCenter,
                        text,
                    )
        painter.restore()

        # Names, which do not scroll sideways.
        painter.save()
        painter.fillRect(QRectF(0, 0, m.gutter, height), theme.surface)
        painter.translate(0, -top)
        painter.setFont(self._label_font)
        names = QFontMetricsF(self._label_font)
        labels = [(layout.sequence_top(row), alignment.names[row], theme.ink) for row in rows]
        labels.append((layout.consensus_top, _tr("Consensus"), theme.secondary_ink))
        for y, text, colour in labels:
            painter.setPen(colour)
            painter.drawText(
                QRectF(4, y, m.gutter - 8, layout.row_height),
                Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
                names.elidedText(text, Qt.TextElideMode.ElideMiddle, m.gutter - 12),
            )
        painter.setPen(QPen(theme.axis, 1))
        painter.drawLine(QPointF(m.gutter - 2, top), QPointF(m.gutter - 2, top + height))
        painter.restore()

    # ------------------------------------------------------------------ interaction

    def hit(self, point: QPointF) -> tuple[int, int] | None:
        """The sequence (``-1`` for the consensus) and column at a point of the viewport."""
        layout = self._layout
        if layout is None or point.x() < layout.metrics.gutter:
            return None
        x = point.x() - layout.metrics.gutter + self.horizontalScrollBar().value()
        y = point.y() + self.verticalScrollBar().value()
        row = layout.row_at_y(y)
        if row is None or not 0 <= x < layout.width:
            return None
        return row, layout.column_at_x(x)

    def _block_rect(self, block: Block) -> QRectF:
        layout = self._layout
        return QRectF(
            layout.x(block.start),
            layout.sequence_top(block.first_row),
            block.width * layout.metrics.base_width,
            len(block.rows) * layout.row_height,
        )

    def _cell_near(self, point: QPointF) -> tuple[int, int]:
        """The sequence and column nearest to a point, for dragging beyond the letters."""
        layout = self._layout
        x = point.x() - layout.metrics.gutter + self.horizontalScrollBar().value()
        y = point.y() + self.verticalScrollBar().value()
        row = int((y - layout.ruler_height) // layout.row_height)
        return (
            min(max(row, 0), layout.sequence_count - 1),
            min(max(layout.column_at_x(x), 0), layout.column_count - 1),
        )

    def mousePressEvent(self, event: QMouseEvent) -> None:
        if event.button() != Qt.MouseButton.LeftButton or self._layout is None:
            return super().mousePressEvent(event)
        layout = self._layout
        point = event.position()
        shift = bool(event.modifiers() & Qt.KeyboardModifier.ShiftModifier)
        y = point.y() + self.verticalScrollBar().value()
        row = layout.row_at_y(y)
        if point.x() < layout.metrics.gutter:
            if row is not None and row >= 0:
                first = self._anchor[0] if shift and self._anchor is not None else row
                self._span((first, 0), (row, layout.column_count - 1))
            return None
        if y < layout.ruler_height:
            column = self._cell_near(point)[1]
            first = self._anchor[1] if shift and self._anchor is not None else column
            self._span((0, first), (layout.sequence_count - 1, column))
            return None
        found = self.hit(point)
        if found is None:
            return None
        if found[0] < 0:
            self.residue_clicked.emit(*found)
            return None
        if event.modifiers() & Qt.KeyboardModifier.ControlModifier:
            if self._block is None or not self._block.contains(*found):
                self._span(found, found)
            self._slide_from, self._slide_by = found[1], 0
            return None
        if shift and self._anchor is not None:
            self._span(self._anchor, found)
        else:
            self.residue_clicked.emit(*found)
            self._span(found, found)
        self._dragging = True
        return None

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        if self._layout is None or not event.buttons() & Qt.MouseButton.LeftButton:
            return super().mouseMoveEvent(event)
        if self._slide_from is not None and self._block is not None:
            x = (
                event.position().x()
                - self._layout.metrics.gutter
                + self.horizontalScrollBar().value()
            )
            self._slide_by = self._possible_slide(self._layout.column_at_x(x) - self._slide_from)
            self.viewport().update()
        elif self._dragging and self._anchor is not None:
            cell = self._cell_near(event.position())
            if cell != self._cursor:
                self._span(self._anchor, cell)
                self.scroll_to_column(cell[1])
        return None

    def mouseReleaseEvent(self, event: QMouseEvent) -> None:
        by, self._slide_by = self._slide_by, 0
        sliding, self._slide_from = self._slide_from is not None, None
        self._dragging = False
        self.viewport().update()
        if sliding and by:
            self.slide_wanted.emit(by)
        super().mouseReleaseEvent(event)

    def _possible_slide(self, shift: int) -> int:
        block = self._block
        left, right = slide_limits(self._alignment, block.rows, block.start, block.end)
        return max(-left, shift if right is None else min(shift, right))

    def keyPressEvent(self, event: QKeyEvent) -> None:
        layout = self._layout
        if layout is None or self._block is None:
            return super().keyPressEvent(event)
        key = event.key()
        modifiers = event.modifiers()
        shift = bool(modifiers & Qt.KeyboardModifier.ShiftModifier)
        alt = bool(modifiers & Qt.KeyboardModifier.AltModifier)
        rows, columns = _ARROWS.get(key, (0, 0))
        if alt and columns:
            self.slide_wanted.emit(columns)
        elif alt and rows:
            self.rows_move_wanted.emit(rows)
        elif key in _ARROWS:
            row, column = self._cursor
            cell = (
                min(max(row + rows, 0), layout.sequence_count - 1),
                min(max(column + columns, 0), layout.column_count - 1),
            )
            self._span(self._anchor if shift else cell, cell)
            self.scroll_to_column(cell[1])
        elif key in (Qt.Key.Key_Space, Qt.Key.Key_Minus):
            self.gaps_wanted.emit()
        elif key == Qt.Key.Key_Delete:
            self.gaps_unwanted.emit(False)
        elif key == Qt.Key.Key_Backspace:
            self.gaps_unwanted.emit(True)
        else:
            return super().keyPressEvent(event)
        return None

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
        if found is None:
            return ""
        row, column = found
        locale = QLocale()
        alignment = self._alignment
        lines = [_tr("Column {0}").format(locale.toString(column + 1))]
        if row < 0:
            lines.append(_tr("Consensus: {0}").format(alignment.consensus()[column]))
            return "\n".join(lines)
        source = alignment.sources[row]
        index = alignment.residue_indices(row)[column]
        if index < 0:
            lines.append(_tr("{0}: gap").format(source.name))
        else:
            lines.append(
                _tr("{0}: {1} at {2}").format(
                    source.name,
                    alignment.rows[row][column],
                    locale.toString(source.original_index(index) + 1),
                )
            )
        return "\n".join(lines)

    def resizeEvent(self, event: QResizeEvent) -> None:
        super().resizeEvent(event)
        self._update_scroll_bars()

    def _update_scroll_bars(self) -> None:
        layout = self._layout
        horizontal, vertical = self.horizontalScrollBar(), self.verticalScrollBar()
        if layout is None:
            horizontal.setRange(0, 0)
            vertical.setRange(0, 0)
            return
        visible = self.viewport().width() - layout.metrics.gutter
        horizontal.setRange(0, max(0, int(layout.width - visible)))
        horizontal.setPageStep(max(int(visible), 1))
        horizontal.setSingleStep(int(layout.metrics.base_width * 3))
        vertical.setRange(0, max(0, int(layout.height - self.viewport().height())))
        vertical.setPageStep(max(self.viewport().height(), 1))
        vertical.setSingleStep(int(layout.row_height))
