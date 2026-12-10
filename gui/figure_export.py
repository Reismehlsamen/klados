"""The panels the window shows as one figure: map, sequence and the table of C, each
with a letter above and its legend below, as PNG, SVG or PDF.

Every panel is drawn anew in the light theme, without the selection: the map as its
export draws it (``map_drawing``), the rows of the sequence as the printout paints them
(``paint_row``), the table from its model. Where they go says gui/figure_layout.py.
Letters, legends and the table use the figure font; map and sequence keep the system
font. As in the other exports, fonts have a size in pixels.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from pathlib import Path

from PySide6.QtCore import QLineF, QLocale, QModelIndex, QRectF, QSize, QSizeF, Qt
from PySide6.QtGui import QColor, QFont, QFontInfo, QFontMetricsF, QPainter
from PySide6.QtWidgets import QTableView

from core.analysis import translate_frame
from gui.export import export_drawing
from gui.feature_style import Theme
from gui.figure_layout import (
    LETTER_PIXELS,
    Box,
    FigureLayout,
    Tile,
    lay_out_figure,
    whole_rows,
)
from gui.figure_panel import LEGEND_PIXELS
from gui.fonts import FIGURE_FAMILY
from gui.map_drawing import paint_drawing
from gui.map_view import MapWidget, map_drawing
from gui.sequence_paint import SequenceContent, SequenceFonts, lay_out, paint_row, sequence_font
from gui.sequence_view import SequenceView
from gui.spacing import SPACE_L, SPACE_S, SPACE_XS

TABLE_PIXELS = 12
_SWATCH = 10
_WRAP = Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignTop | Qt.TextFlag.TextWordWrap


@dataclass(frozen=True)
class FigurePart:
    """One panel: its left edge on screen, the size of what it shows, its legend, and
    what paints it from the top left corner."""

    x: float
    size: QSizeF
    legend: str
    paint: Callable[[QPainter], None]


def _font(pixels: int, *, bold: bool = False) -> QFont:
    font = QFont(FIGURE_FAMILY)
    font.setPixelSize(pixels)
    font.setBold(bold)
    return font


def _rect(box: Box) -> QRectF:
    return QRectF(box.x, box.y, box.width, box.height)


def map_part(view: MapWidget, area: QSize, x: float, legend: str) -> FigurePart:
    """The whole map, laid out for ``area`` with the text as large as on screen."""
    drawing = map_drawing(
        view.record,
        view.mode,
        view.font(),
        view.cut_sites,
        view.orfs,
        view.primer_sites,
        size=QSizeF(area),
        font_pixels=QFontInfo(view.font()).pixelSize(),
    )
    return FigurePart(x, drawing.size, legend, lambda painter: paint_drawing(painter, drawing))


def sequence_part(view: SequenceView, x: float, legend: str, *, single_strand: bool) -> FigurePart:
    """The rows in view, from the one at the top, as many whole ones as fit (at least one),
    laid out for the width of the view."""
    record = view.record
    area = view.viewport().size()
    fonts = SequenceFonts.for_print(view.font(), QFontInfo(sequence_font()).pixelSize())
    frames = view.translation_frames
    layout = lay_out(
        record,
        fonts,
        area.width(),
        strands=1 if single_strand else 2,
        frames=frames,
        cuts=view.cut_sites,
        orfs=view.orfs,
        primer_sites=view.primer_sites,
    )
    first = layout.row_of(view.top_base())
    heights = (layout.row_height(row) for row in range(first, layout.row_count))
    end = first + whole_rows(heights, area.height())
    top = layout.row_top(first)
    height = layout.row_top(end - 1) + layout.row_height(end - 1) - top
    translations = {frame: translate_frame(record.sequence, frame) for frame in frames}
    content = SequenceContent(
        record,
        layout,
        fonts,
        translations.__getitem__,
        frames,
        view.cut_sites,
        view.orfs,
        view.primer_sites,
    )
    theme = Theme.for_export()

    def paint(painter: QPainter) -> None:
        for row in range(first, end):
            paint_row(painter, content, theme, row, y_offset=top)

    return FigurePart(x, QSizeF(area.width(), height), legend, paint)


def table_part(view: QTableView, x: float, legend: str) -> FigurePart:
    """The columns and rows of a table that are in view, the header in bold; a colour the
    model gives a cell (the feature classes) as a small swatch before its text."""
    model = view.model()
    columns = [c for c in range(model.columnCount()) if not view.isColumnHidden(c)]
    height = view.viewport().height()
    rows = [
        r
        for r in range(model.rowCount())
        if not view.isRowHidden(r)
        and 0 <= view.rowViewportPosition(r) + view.rowHeight(r) / 2 <= height
    ]
    delegate, locale = view.itemDelegate(), QLocale()
    font, bold = _font(TABLE_PIXELS), _font(TABLE_PIXELS, bold=True)
    metrics, bold_metrics = QFontMetricsF(font), QFontMetricsF(bold)
    row_height = metrics.height() + SPACE_S

    def text(index: QModelIndex) -> str:
        value = index.data()
        return "" if value is None else delegate.displayText(value, locale)

    def swatch(index: QModelIndex) -> QColor | None:
        value = index.data(Qt.ItemDataRole.DecorationRole)
        return value if isinstance(value, QColor) else None

    def alignment(column: int) -> Qt.AlignmentFlag:
        value = (
            model.index(rows[0], column).data(Qt.ItemDataRole.TextAlignmentRole) if rows else None
        )
        horizontal = Qt.AlignmentFlag(int(value or 0)) & Qt.AlignmentFlag.AlignHorizontal_Mask
        return (horizontal or Qt.AlignmentFlag.AlignLeft) | Qt.AlignmentFlag.AlignVCenter

    header = [str(model.headerData(c, Qt.Orientation.Horizontal) or "") for c in columns]
    cells = [[model.index(r, c) for c in columns] for r in rows]
    indents = [
        _SWATCH + SPACE_XS if any(swatch(row[i]) is not None for row in cells) else 0
        for i in range(len(columns))
    ]
    widths = [
        max(
            [bold_metrics.horizontalAdvance(header[i])]
            + [indents[i] + metrics.horizontalAdvance(text(row[i])) for row in cells]
        )
        for i in range(len(columns))
    ]
    lefts = [sum(widths[:i]) + SPACE_L * i for i in range(len(columns))]
    width = lefts[-1] + widths[-1] if columns else 0
    aligns = [alignment(c) for c in columns]
    theme = Theme.for_export()

    def paint(painter: QPainter) -> None:
        # Qt writes the variable figure font into a PDF in one weight, so bold alone
        # would not set the header apart there; the second ink does.
        painter.setPen(theme.secondary_ink)
        painter.setFont(bold)
        for i, title in enumerate(header):
            painter.drawText(QRectF(lefts[i], 0, widths[i], row_height), aligns[i], title)
        painter.setPen(theme.axis)
        painter.drawLine(QLineF(0, row_height, width, row_height))
        painter.setFont(font)
        painter.setPen(theme.ink)
        for number, row in enumerate(cells, start=1):
            y = number * row_height
            for i, index in enumerate(row):
                colour = swatch(index)
                if colour is not None and colour.alpha():
                    middle = y + (row_height - _SWATCH) / 2
                    painter.fillRect(QRectF(lefts[i], middle, _SWATCH, _SWATCH), colour)
                cell = QRectF(lefts[i] + indents[i], y, widths[i] - indents[i], row_height)
                painter.drawText(cell, aligns[i], text(index))

    return FigurePart(x, QSizeF(width, row_height * (1 + len(rows))), legend, paint)


def _legend_height(text: str, width: float) -> float:
    if not text:
        return 0
    bounds = QFontMetricsF(_font(LEGEND_PIXELS)).boundingRect(
        QRectF(0, 0, width, 1_000_000), _WRAP, text
    )
    return bounds.height()


def lay_out_parts(parts: Sequence[FigurePart]) -> FigureLayout:
    """Where the parts go, their legends wrapped to the width of each."""
    return lay_out_figure(
        [
            Tile(
                part.x,
                part.size.width(),
                part.size.height(),
                _legend_height(part.legend, part.size.width()),
            )
            for part in parts
        ]
    )


def export_figure(path: Path, title: str, parts: Sequence[FigurePart]) -> None:
    """Write the parts as one figure, as PNG, SVG or PDF by the suffix of ``path``.

    Raises:
        ValueError: for an unknown suffix, or without parts.
        OSError: if the file cannot be written.
    """
    layout = lay_out_parts(parts)
    theme = Theme.for_export()
    size = QSizeF(layout.width, layout.height)

    def paint(painter: QPainter) -> None:
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.setRenderHint(QPainter.RenderHint.TextAntialiasing)
        # SVG would be transparent, and PNG and PDF white anyway.
        painter.fillRect(QRectF(0, 0, layout.width, layout.height), theme.surface)
        for part, placed in zip(parts, layout.panels, strict=True):
            painter.setPen(theme.ink)
            painter.setFont(_font(LETTER_PIXELS, bold=True))
            letter = Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignBottom
            painter.drawText(_rect(placed.letter_box), letter, placed.letter)
            painter.save()
            painter.translate(placed.content.x, placed.content.y)
            part.paint(painter)
            painter.restore()
            if placed.legend is not None:
                painter.setPen(theme.secondary_ink)
                painter.setFont(_font(LEGEND_PIXELS))
                painter.drawText(_rect(placed.legend), _WRAP, part.legend)

    export_drawing(path, size, title, theme.surface, paint, what="a figure")
