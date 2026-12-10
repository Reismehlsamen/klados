"""Writing a drawing to a file (PNG, SVG or PDF, chosen by the file suffix), or
printing it on one page.

The map and the gel both paint themselves with a ``QPainter``; this is the part they
share, so that both export and print the same way.
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

from PySide6.QtCore import QCoreApplication, QMarginsF, QPointF, QRectF, QSizeF
from PySide6.QtGui import QColor, QImage, QPageSize, QPainter, QPdfWriter
from PySide6.QtPrintSupport import QPrinter
from PySide6.QtSvg import QSvgGenerator

EXPORT_SUFFIXES = (".png", ".svg", ".pdf")
_PNG_SCALE = 2  # pixels per unit of the drawing
_UNITS_PER_INCH = 72
_INCHES_PER_METER = 1 / 0.0254
# Beyond this an image would take gigabytes. Qt would try, and the system might end the
# program for it.
MAX_PIXELS = 200_000_000


def export_drawing(
    path: Path,
    size: QSizeF,
    title: str,
    background: QColor,
    paint: Callable[[QPainter], None],
    *,
    what: str = "a drawing",
    dpi: int | None = None,
) -> None:
    """Write what ``paint`` draws on an area of ``size`` to a file.

    With ``dpi`` a PNG has that many pixels for each inch (72 units of the drawing) and
    says so; without it, two pixels for each unit. SVG and PDF have no resolution.

    Raises:
        ValueError: for an unknown suffix.
        OSError: if the file cannot be written.
    """
    suffix = path.suffix.lower()
    if suffix not in EXPORT_SUFFIXES:
        raise ValueError(f"cannot export {what} as {suffix or '(no suffix)'}")
    failure = OSError(f"Cannot write {path.name}.")

    if suffix == ".png":
        image = draw_image(size, background, paint, dpi=dpi)
        if image.isNull() or not image.save(str(path), "PNG"):
            raise failure
        return

    painter = QPainter()
    if suffix == ".svg":
        generator = QSvgGenerator()
        generator.setFileName(str(path))
        generator.setSize(size.toSize())
        generator.setViewBox(QRectF(QPointF(0, 0), size))
        generator.setTitle(title)
        if not painter.begin(generator):
            raise failure
    else:
        writer = QPdfWriter(str(path))
        writer.setTitle(title)
        writer.setPageSize(QPageSize(size, QPageSize.Unit.Point))
        writer.setPageMargins(QMarginsF(0, 0, 0, 0))
        if not painter.begin(writer):
            raise failure
        scale = writer.width() / size.width()
        painter.scale(scale, scale)
    paint(painter)
    painter.end()
    if not path.is_file() or path.stat().st_size == 0:
        raise failure


def draw_image(
    size: QSizeF, background: QColor, paint: Callable[[QPainter], None], *, dpi: int | None = None
) -> QImage:
    """What ``paint`` draws on an area of ``size`` as an image; a null image if it would
    be too large. See :func:`export_drawing` for ``dpi``."""
    scale = _PNG_SCALE if dpi is None else dpi / _UNITS_PER_INCH
    width, height = int(size.width() * scale), int(size.height() * scale)
    if width * height > MAX_PIXELS:
        return QImage()
    image = QImage(width, height, QImage.Format.Format_ARGB32_Premultiplied)
    if image.isNull():
        return image
    if dpi is not None:
        image.setDotsPerMeterX(round(dpi * _INCHES_PER_METER))
        image.setDotsPerMeterY(round(dpi * _INCHES_PER_METER))
    image.fill(background)
    painter = QPainter(image)
    # Fonts have pixel sizes, so that the resolution of the image does not change them.
    painter.scale(scale, scale)
    paint(painter)
    painter.end()
    return image


def print_drawing(printer: QPrinter, size: QSizeF, paint: Callable[[QPainter], None]) -> None:
    """Print what ``paint`` draws on an area of ``size`` on one page, as large as fits,
    centred from left to right.

    Raises:
        OSError: if printing cannot be started.
    """
    painter = QPainter()
    if not painter.begin(printer):
        raise OSError(QCoreApplication.translate("Printing", "Printing could not be started."))
    # Only the size of the printable area counts: the painter already starts at its corner.
    page = printer.pageRect(QPrinter.Unit.DevicePixel)
    scale = min(page.width() / size.width(), page.height() / size.height())
    painter.translate((page.width() - size.width() * scale) / 2, 0)
    painter.scale(scale, scale)
    paint(painter)
    painter.end()
