"""A finished map: the things to paint, in painting order, and the painting itself.

The scene of :mod:`gui.map_view` knows where everything goes; a :class:`MapDrawing` is
what comes out of it once the colours and fonts are settled. Every element carries all
it takes to paint it, so that a drawing can be looked at, changed with
``dataclasses.replace`` and painted without the record it came from. The screen, the
export and the print all go through :func:`paint_drawing`.

Every element says what it belongs to:

* ``role``: what kind of thing it is, a feature, an enzyme, the scale, ...
* ``group``: the thing itself. The shape, the label and the leader of one feature share
  a group, so that moving or hiding the thing can take all of it along.
* ``key``: the element, unique within the drawing and the same every time the same
  record is drawn.

A key is the group followed by the part the element plays in it. Groups and parts:

=====================  =======================================================
``backbone``           the circle or line of the molecule; its key is the group
``ruler``              the line under a linear map; its key is the group
``tick:<position>``    ``:mark``, ``:number``
``feature:<index>``    ``:shape``, ``:connector``, ``:stem``, ``:leader``, ``:label``
``cut:<name>:<base>``  ``:mark``, ``:leader``, ``:label``; the base is the one the
                       top strand is cut after
``primer:<index>``     ``:shaft``, ``:head``, ``:leader``, ``:label``
``orf:<index>``        ``:line``
``title``, ``length``  name and length of the molecule; the key is the group
``legend:<class>``     ``:swatch``, ``:label``
``selection``          only on screen, where something is selected
=====================  =======================================================

The indices are those of the record's features and of the ORFs and primer sites the map
was drawn with. Where a thing needs a part twice, such as an ORF that runs over the
origin of a linear map, the keys after the first get a number: ``orf:1:line``,
``orf:1:line:2``. The same goes for two cuts of one enzyme at one base, whose second
group is ``cut:<name>:<base>:2``. A group has at most one label and at most one leader,
so ``<group>:label`` and ``<group>:leader`` always find them. A leader runs from the
thing to its label: the label is at ``line.p2()``. On the circular map it begins where
the ``:mark`` of a cut or the ``:stem`` of a feature ends, outside of everything drawn on
the circle. A label along the arc of its feature is an :class:`ArcTextElement`.
"""

from __future__ import annotations

import enum
import math
from dataclasses import dataclass

from PySide6.QtCore import QLineF, QPointF, QRectF, QSizeF, Qt
from PySide6.QtGui import QColor, QFont, QFontMetricsF, QPainter, QPainterPath, QPen, QTransform


class MapRole(enum.Enum):
    """What kind of thing an element of a map belongs to."""

    BACKBONE = "backbone"
    SCALE = "scale"
    FEATURE = "feature"
    ENZYME = "enzyme"
    PRIMER = "primer"
    ORF = "orf"
    TITLE = "title"
    LEGEND = "legend"
    SELECTION = "selection"
    #: Added to a finished drawing by hand; no map has one by itself.
    NOTE = "note"


@dataclass(frozen=True, slots=True)
class MapElement:
    """One thing to paint. Treat the Qt objects it carries as read-only."""

    key: str
    role: MapRole
    group: str


@dataclass(frozen=True, slots=True)
class PathElement(MapElement):
    """A shape, filled, outlined or both."""

    path: QPainterPath
    fill: QColor | None = None
    stroke: QColor | None = None
    stroke_width: float = 1.0
    stroke_style: Qt.PenStyle = Qt.PenStyle.SolidLine


@dataclass(frozen=True, slots=True)
class LineElement(MapElement):
    """A straight line."""

    line: QLineF
    stroke: QColor
    stroke_width: float = 1.0
    stroke_style: Qt.PenStyle = Qt.PenStyle.SolidLine


@dataclass(frozen=True, slots=True)
class TextElement(MapElement):
    """One line of text, aligned within a rectangle; longer text runs over its edges."""

    text: str
    rect: QRectF
    alignment: Qt.AlignmentFlag
    font: QFont
    color: QColor


@dataclass(frozen=True, slots=True)
class ArcTextElement(MapElement):
    """One line of text along an arc, its middle at ``angle`` degrees clockwise from twelve
    o'clock. The middle of its capitals lies on the radius. On the lower half of a circle
    it runs the other way round, so that it is never upside down."""

    text: str
    center: QPointF
    radius: float
    angle: float
    font: QFont
    color: QColor


@dataclass(frozen=True, slots=True)
class MapDrawing:
    """A map ready to be painted on an area of ``size``.

    :func:`paint_drawing` leaves the background to whoever paints, because a PDF or a
    printed page has none.
    """

    size: QSizeF
    background: QColor
    elements: tuple[MapElement, ...]


#: Cap and join of the lines around shapes: arrow heads end softly.
_ROUND = (Qt.PenCapStyle.FlatCap, Qt.PenJoinStyle.RoundJoin)


def paint_drawing(painter: QPainter, drawing: MapDrawing) -> None:
    """Paint the elements of a drawing, the first one at the bottom."""
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    painter.setRenderHint(QPainter.RenderHint.TextAntialiasing)
    # A crowded map has thousands of elements that look alike, and setting a pen costs
    # as much as drawing a short line with it: set one only where it changes.
    pen: tuple | None = None
    brush: QColor | None = None
    font: QFont | None = None
    painter.setBrush(Qt.BrushStyle.NoBrush)
    for element in drawing.elements:
        if isinstance(element, LineElement):
            wanted = (element.stroke, element.stroke_width, element.stroke_style)
            if wanted != pen:
                painter.setPen(QPen(*wanted))
                pen = wanted
            painter.drawLine(element.line)
        elif isinstance(element, TextElement):
            wanted = (element.color,)
            if wanted != pen:
                painter.setPen(element.color)
                pen = wanted
            if element.font is not font:
                painter.setFont(element.font)
                font = element.font
            flags = element.alignment.value | Qt.TextFlag.TextDontClip.value
            painter.drawText(element.rect, flags, element.text)
        elif isinstance(element, ArcTextElement):
            wanted = (element.color,)
            if wanted != pen:
                painter.setPen(element.color)
                pen = wanted
            painter.setFont(element.font)
            font = element.font
            _paint_arc_text(painter, element)
        elif isinstance(element, PathElement):
            if element.stroke is None:
                wanted = (None,)
                if wanted != pen:
                    painter.setPen(Qt.PenStyle.NoPen)
                    pen = wanted
            else:
                wanted = (element.stroke, element.stroke_width, element.stroke_style, *_ROUND)
                if wanted != pen:
                    painter.setPen(QPen(*wanted))
                    pen = wanted
            if element.fill is not brush:
                painter.setBrush(Qt.BrushStyle.NoBrush if element.fill is None else element.fill)
                brush = element.fill
            painter.drawPath(element.path)


def _paint_arc_text(painter: QPainter, element: ArcTextElement) -> None:
    """Letter by letter, each turned to stand on the arc; the letters stay text in an SVG."""
    metrics = QFontMetricsF(element.font)
    flipped = 90 < element.angle % 360 < 270
    start = -metrics.horizontalAdvance(element.text) / 2
    baseline = metrics.capHeight() / 2
    before = painter.transform()
    for index, letter in enumerate(element.text):
        if letter.isspace():
            continue
        width = metrics.horizontalAdvance(letter)
        # Measured up to here, so that the distance between two letters is the font's own.
        middle = start + metrics.horizontalAdvance(element.text[: index + 1]) - width / 2
        turn = math.degrees(middle / element.radius)
        place = QTransform()
        place.translate(element.center.x(), element.center.y())
        place.rotate(element.angle + (-turn if flipped else turn))
        place.translate(0, -element.radius)
        if flipped:
            place.rotate(180)
        painter.setTransform(place * before)
        painter.drawText(QPointF(-width / 2, baseline), letter)
    painter.setTransform(before)
