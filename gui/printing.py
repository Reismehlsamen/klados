"""Printing: asking for a printer, and the printout of the sequence over several pages.

The map and the gel each fit on one page (``print_drawing`` in gui/export.py). The
sequence takes as many pages as it needs. Its rows are laid out and painted as on
screen (gui/sequence_paint.py), in the light theme and without the selection, and split
into pages without cutting a row (``paginate`` in gui/sequence_layout.py).

The printout has a fixed size on paper, whatever the paper: the bases are printed at
about 9 pt, so a wider page (landscape, or Letter against A4) holds more bases per row
instead of larger letters. As for the map, the fonts have a size in pixels and the
painter is scaled to the printer, so that text measured without the printer lands where
the layout put it.
"""

from __future__ import annotations

from collections.abc import Sequence

from PySide6.QtCore import QCoreApplication, QLineF, QLocale, QRectF, Qt
from PySide6.QtGui import QFont, QFontMetricsF, QPainter, QPen
from PySide6.QtPrintSupport import QPrintDialog, QPrinter
from PySide6.QtWidgets import QDialog, QWidget

from core.analysis import CutSite, translate_frame
from core.analysis.orf import Orf
from core.model import SequenceRecord
from gui.feature_style import Theme
from gui.primer_style import PrimerSite
from gui.sequence_layout import paginate
from gui.sequence_paint import SequenceContent, SequenceFonts, lay_out, paint_row

PRINT_FONT_PIXELS = 11  # size of the bases in the units the printout is laid out in
_POINTS_PER_UNIT = 9 / PRINT_FONT_PIXELS  # so that the bases come out at 9 pt
_HEADER_GAP = 12.0  # between the page header and the first row


def _tr(text: str) -> str:
    return QCoreApplication.translate("Printing", text)


def ask_printer(parent: QWidget) -> QPrinter | None:
    """Let the user choose a printer; ``None`` if the dialog was cancelled."""
    printer = QPrinter(QPrinter.PrinterMode.HighResolution)
    dialog = QPrintDialog(printer, parent)
    accepted = dialog.exec() == QDialog.DialogCode.Accepted
    dialog.deleteLater()
    return printer if accepted else None


def print_sequence(
    record: SequenceRecord,
    printer: QPrinter,
    font: QFont,
    *,
    frames: Sequence[int] = (),
    cuts: Sequence[CutSite] = (),
    orfs: Sequence[Orf] = (),
    primer_sites: Sequence[PrimerSite] = (),
    single_stranded: bool = False,
) -> int:
    """Print the sequence with its features, translations and cut sites.

    Each page has a header with the name of the record, its length and topology, and
    the page number. A page range chosen in the print dialog is honoured. ``font`` is
    the font of the names (the widget font); the bases use the fixed-width font.

    Returns the number of pages printed.

    Raises:
        OSError: if printing cannot be started.
    """
    fonts = SequenceFonts.for_print(font, PRINT_FONT_PIXELS)
    title_font = QFont(font)
    title_font.setPixelSize(PRINT_FONT_PIXELS + 1)
    title_font.setBold(True)
    title_height = max(QFontMetricsF(title_font).height(), QFontMetricsF(fonts.label).height())
    header_height = title_height + _HEADER_GAP

    # Device pixels per unit of the layout.
    scale = printer.resolution() / 72 * _POINTS_PER_UNIT
    page = printer.pageRect(QPrinter.Unit.DevicePixel)
    width, height = page.width() / scale, page.height() / scale
    frames = tuple(frames)
    cuts = tuple(cuts)
    orfs = tuple(orfs)
    primer_sites = tuple(primer_sites)
    layout = lay_out(
        record,
        fonts,
        width,
        strands=1 if single_stranded else 2,
        frames=frames,
        cuts=cuts,
        orfs=orfs,
        primer_sites=primer_sites,
    )
    translations = {frame: translate_frame(record.sequence, frame) for frame in frames}
    content = SequenceContent(
        record, layout, fonts, translations.__getitem__, frames, cuts, orfs, primer_sites
    )
    pages = paginate(layout, height - header_height)
    wanted = _wanted_pages(printer, len(pages))

    unit = _tr("nt") if single_stranded or record.is_rna else _tr("bp")
    topology = _tr("circular") if record.is_circular else _tr("linear")
    details = f"{QLocale().toString(len(record))} {unit}  ·  {topology}"
    theme = Theme.for_export()

    if not printer.docName():
        printer.setDocName(record.name)
    painter = QPainter()
    if not painter.begin(printer):
        raise OSError(_tr("Printing could not be started."))
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    painter.setRenderHint(QPainter.RenderHint.TextAntialiasing)
    printed = 0
    for number, rows in enumerate(pages, start=1):
        if number not in wanted:
            continue
        if printed and not printer.newPage():
            painter.end()
            raise OSError(_tr("The printer did not take the next page."))
        painter.save()
        painter.scale(scale, scale)
        _paint_header(
            painter,
            theme,
            QRectF(0, 0, width, title_height),
            (title_font, fonts.label),
            record.name,
            details,
            _tr("Page {0} of {1}").format(number, len(pages)),
        )
        # A row taller than the page is cut off at the bottom, not drawn over the margin.
        painter.setClipRect(QRectF(0, header_height, width, height - header_height))
        y_offset = layout.row_top(rows.start) - header_height
        for row in rows:
            paint_row(painter, content, theme, row, y_offset=y_offset)
        painter.restore()
        printed += 1
    painter.end()
    return printed


def _wanted_pages(printer: QPrinter, count: int) -> range:
    """The page numbers to print: all, or the range chosen in the print dialog."""
    first, last = printer.fromPage(), printer.toPage()
    if first <= 0:
        return range(1, count + 1)
    return range(first, min(max(last, first), count) + 1)


def _paint_header(
    painter: QPainter,
    theme: Theme,
    rect: QRectF,
    fonts: tuple[QFont, QFont],
    name: str,
    details: str,
    page: str,
) -> None:
    """Name of the record and its length on the left, the page number on the right,
    with a thin line underneath."""
    title_font, small_font = fonts
    small = QFontMetricsF(small_font)
    title = QFontMetricsF(title_font)
    align_left = Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter
    page_width = small.horizontalAdvance(page) + 2
    details_width = small.horizontalAdvance(details) + 2
    # A long name gives way first; the length and the page number always fit.
    name_room = max(rect.width() - page_width - details_width - 40, rect.width() * 0.3)
    shown_name = title.elidedText(name, Qt.TextElideMode.ElideRight, name_room)
    name_width = title.horizontalAdvance(shown_name) + 2

    painter.setFont(title_font)
    painter.setPen(theme.ink)
    painter.drawText(
        QRectF(rect.left(), rect.top(), name_width, rect.height()), align_left, shown_name
    )
    painter.setFont(small_font)
    painter.setPen(theme.secondary_ink)
    details_left = rect.left() + name_width + 14
    details_room = max(0.0, rect.right() - page_width - 14 - details_left)
    painter.drawText(
        QRectF(details_left, rect.top(), details_room, rect.height()),
        align_left,
        small.elidedText(details, Qt.TextElideMode.ElideRight, details_room),
    )
    painter.drawText(
        QRectF(rect.right() - page_width, rect.top(), page_width, rect.height()),
        Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter,
        page,
    )
    painter.setPen(QPen(theme.axis, 0.8))
    y = rect.bottom() + 4
    painter.drawLine(QLineF(rect.left(), y, rect.right(), y))
