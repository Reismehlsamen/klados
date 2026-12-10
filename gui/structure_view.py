"""The drawing of a secondary structure: bases in circles, the backbone, the pairs.

The geometry comes from ``gui/structure_layout.py``; this widget only scales it to the
screen (y turned the right way up), zooms with the mouse wheel around the pointer and moves
the drawing when it is dragged. A new drawing is fitted into the widget.

Each base can be filled by how probable its state is (paired with that partner, or
unpaired), in five steps of 20 %, on a two-sided scale: red for unsure, grey around a
toss-up (40-60 %), green for sure; the further from the middle, the stronger the colour,
in both modes. The red and green are the vermilion and bluish green of Okabe & Ito, made
for colour-blind readers: a plain red against a plain green measured only 3 apart for
deuteranopes (target 8), these 8.9 or more at the strong ends and 8.7 or more at the
weak ones. Following the dataviz guidelines (diverging: two hues, neutral grey middle,
equal steps per side), each side was checked as an ordered scale with their palette
validator (one hue, lightness in order, visible gaps, the faintest step at least 2:1
against the surface, light #ffffff and dark #191919); the greys are the guidelines' neutral
midpoints. Colour is never alone: hovering a
base names its state and probability, the text under the drawing gives the probability in
tenths, and a legend explains the steps. Letters take the ink that reads on their fill.
"""

from __future__ import annotations

import itertools

from PySide6.QtCore import QEvent, QPointF, QRectF, QSize, Qt
from PySide6.QtGui import (
    QColor,
    QFont,
    QHelpEvent,
    QMouseEvent,
    QPainter,
    QPaintEvent,
    QPen,
    QWheelEvent,
)
from PySide6.QtWidgets import QSizePolicy, QToolTip, QWidget

from gui.feature_style import Theme, ink_on
from gui.structure_layout import StructureLayout

_MARGIN = 2.0  # units of free space around the drawing when it is fitted
_RADIUS = 0.34  # of a base's circle, in units: leaves room for the pair lines
_NUMBER_DISTANCE = 1.6  # from a base to its number
_MIN_LETTER_SCALE = 7.0  # pixels per unit below which letters are left out
_ZOOM_STEP = 1.15

# Five steps of 20 %, least sure first: strong red, weak red, grey, weak green, strong green.
PROBABILITY_STEPS_LIGHT = ("#c25200", "#ee9b68", "#efefef", "#5ec5a6", "#00805d")
PROBABILITY_STEPS_DARK = ("#e86c1a", "#8c3a0a", "#383838", "#0b6650", "#1cb38b")


def probability_step(probability: float) -> int:
    """0 for below 20 %, 1 for 20 to 40 %, ..., 4 for 80 % and more."""
    return min(max(int(probability * 5), 0), 4)


def probability_color(probability: float, *, dark: bool) -> str:
    steps = PROBABILITY_STEPS_DARK if dark else PROBABILITY_STEPS_LIGHT
    return steps[probability_step(probability)]


class StructureView(QWidget):
    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        self.setMouseTracking(False)
        self.drawing: StructureLayout | None = None
        self.sequence = ""
        self.probabilities: tuple[float, ...] = ()
        self.color_by_probability = True
        self._partner: dict[int, int] = {}
        self.scale = 20.0  # pixels per unit
        self.offset = QPointF(0, 0)  # where the origin of the layout is on the widget
        self._drag_from: QPointF | None = None

    def sizeHint(self) -> QSize:
        return QSize(560, 420)

    def set_structure(
        self,
        layout: StructureLayout | None,
        sequence: str,
        probabilities: tuple[float, ...] = (),
    ) -> None:
        """Show a new drawing, fitted into the widget."""
        self.drawing = layout
        self.sequence = sequence
        self.probabilities = probabilities
        self._partner = {}
        for i, j in layout.pairs if layout is not None else ():
            self._partner[i] = j
            self._partner[j] = i
        self.fit()

    def set_color_by_probability(self, on: bool) -> None:
        self.color_by_probability = on
        self.update()

    def base_at(self, point: QPointF) -> int | None:
        """The base under a point of the widget, if any."""
        if self.drawing is None:
            return None
        reach = max(_RADIUS * self.scale, 4.0)
        best, best_distance = None, reach
        for index, (x, y) in enumerate(self.drawing.positions):
            at = self.to_widget(x, y)
            distance = ((at.x() - point.x()) ** 2 + (at.y() - point.y()) ** 2) ** 0.5
            if distance <= best_distance:
                best, best_distance = index, distance
        return best

    def tooltip_text(self, index: int) -> str:
        """What a base is: its number and letter, its state and how probable that is."""
        base = self.sequence[index] if index < len(self.sequence) else ""
        partner = self._partner.get(index)
        state = (
            self.tr("paired with {0}").format(partner + 1)
            if partner is not None
            else self.tr("unpaired")
        )
        text = self.tr("Base {0} ({1}): {2}").format(index + 1, base, state)
        if index < len(self.probabilities):
            text += self.tr(", probability {0} %").format(round(100 * self.probabilities[index]))
        return text

    def event(self, event: QEvent) -> bool:
        if event.type() == QEvent.Type.ToolTip and isinstance(event, QHelpEvent):
            index = self.base_at(QPointF(event.pos()))
            text = self.tooltip_text(index) if index is not None else self.toolTip()
            QToolTip.showText(event.globalPos(), text, self)
            return True
        return super().event(event)

    def replace_layout(self, layout: StructureLayout) -> None:
        """The same structure turned or mirrored; fitted again."""
        self.drawing = layout
        self.fit()

    def fit(self) -> None:
        if self.drawing is None or not self.drawing.positions:
            self.update()
            return
        left, bottom, right, top = self.drawing.bounds()
        width = right - left + 2 * _MARGIN
        height = top - bottom + 2 * _MARGIN
        self.scale = max(min(self.width() / width, self.height() / height, 40.0), 1.0)
        centre_x, centre_y = (left + right) / 2, (bottom + top) / 2
        self.offset = QPointF(
            self.width() / 2 - centre_x * self.scale, self.height() / 2 + centre_y * self.scale
        )
        self.update()

    def to_widget(self, x: float, y: float) -> QPointF:
        return QPointF(self.offset.x() + x * self.scale, self.offset.y() - y * self.scale)

    # --- painting -----------------------------------------------------------------------

    def paintEvent(self, _event: QPaintEvent) -> None:
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        theme = Theme.from_palette(self.palette())
        painter.fillRect(self.rect(), theme.surface)
        layout = self.drawing
        if layout is None or not layout.positions:
            return
        points = [self.to_widget(x, y) for x, y in layout.positions]
        scale = self.scale

        painter.setPen(QPen(theme.axis, max(1.0, 0.08 * scale)))
        for a, b in itertools.pairwise(points):
            painter.drawLine(a, b)
        painter.setPen(QPen(theme.ink, max(1.0, 0.12 * scale)))
        for i, j in layout.pairs:
            painter.drawLine(points[i], points[j])

        radius = _RADIUS * scale
        letters = scale >= _MIN_LETTER_SCALE
        fills = self._fills(theme, len(points), letters)
        painter.setPen(QPen(theme.ink, max(1.0, 0.05 * scale)))
        for point, fill in zip(points, fills, strict=True):
            painter.setBrush(fill)
            size = radius if letters else 2.0
            painter.drawEllipse(point, size, size)

        if letters:
            font = QFont(self.font())
            font.setPixelSize(max(1, round(0.5 * scale)))
            font.setBold(True)
            painter.setFont(font)
            colored = self._colored()
            for point, base, fill in zip(points, self.sequence, fills, strict=False):
                painter.setPen(ink_on(fill) if colored else theme.ink)
                box = QRectF(point.x() - radius, point.y() - radius, 2 * radius, 2 * radius)
                painter.drawText(box, Qt.AlignmentFlag.AlignCenter, base)

        self._paint_numbers(painter, theme, layout, points)

    def _colored(self) -> bool:
        return self.color_by_probability and bool(self.probabilities)

    def _fills(self, theme: Theme, count: int, letters: bool) -> list[QColor]:
        if self._colored():
            return [
                QColor(probability_color(p, dark=theme.dark)) for p in self.probabilities[:count]
            ] + [QColor(theme.surface)] * max(count - len(self.probabilities), 0)
        return [QColor(theme.surface if letters else theme.ink)] * count

    def _paint_numbers(
        self, painter: QPainter, theme: Theme, layout: StructureLayout, points: list[QPointF]
    ) -> None:
        font = QFont(self.font())
        font.setPixelSize(max(9, round(0.45 * self.scale)))
        painter.setFont(font)
        painter.setPen(theme.muted)
        last = len(points) - 1
        labels = {0: "5'", last: "3'"} if last > 0 else {0: "5'"}
        for index in range(9, len(points), 10):
            labels.setdefault(index, str(index + 1))
        width = 4 * font.pixelSize()
        metrics = painter.fontMetrics()
        drawn: list[QRectF] = []
        # The ends first; a number that would land on one already drawn is left out.
        for index, text in labels.items():
            dx, dy = layout.outward[index]
            at = self.to_widget(
                layout.positions[index][0] + dx * _NUMBER_DISTANCE,
                layout.positions[index][1] + dy * _NUMBER_DISTANCE,
            )
            used = QRectF(
                at.x() - metrics.horizontalAdvance(text) / 2 - 2,
                at.y() - metrics.height() / 2,
                metrics.horizontalAdvance(text) + 4,
                metrics.height(),
            )
            if any(used.intersects(other) for other in drawn):
                continue
            drawn.append(used)
            box = QRectF(at.x() - width / 2, at.y() - width / 2, width, width)
            painter.drawText(box, Qt.AlignmentFlag.AlignCenter, text)

    # --- zoom and move ------------------------------------------------------------------

    def wheelEvent(self, event: QWheelEvent) -> None:
        steps = event.angleDelta().y() / 120
        if not steps or self.drawing is None:
            return
        factor = _ZOOM_STEP**steps
        scale = min(max(self.scale * factor, 1.0), 200.0)
        at = event.position()
        # Keep the point under the pointer where it is.
        self.offset = at + (self.offset - at) * (scale / self.scale)
        self.scale = scale
        self.update()

    def mousePressEvent(self, event: QMouseEvent) -> None:
        if event.button() == Qt.MouseButton.LeftButton:
            self._drag_from = event.position()
            self.setCursor(Qt.CursorShape.ClosedHandCursor)

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        if self._drag_from is not None:
            self.offset += event.position() - self._drag_from
            self._drag_from = event.position()
            self.update()

    def mouseReleaseEvent(self, _event: QMouseEvent) -> None:
        self._drag_from = None
        self.unsetCursor()

    def mouseDoubleClickEvent(self, _event: QMouseEvent) -> None:
        self.fit()

    def resizeEvent(self, event) -> None:
        super().resizeEvent(event)
        self.fit()


class ProbabilityLegend(QWidget):
    """The five steps of the colours, with what they mean."""

    _SWATCH = 12
    _GAP = 4

    def _labels(self) -> list[str]:
        return [
            self.tr("below 20 % (unsure)"),
            "20\N{EN DASH}40 %",
            "40\N{EN DASH}60 %",
            "60\N{EN DASH}80 %",
            self.tr("80 % and more (sure)"),
        ]

    def _title(self) -> str:
        return self.tr("Probability of the state shown:")

    def sizeHint(self) -> QSize:
        metrics = self.fontMetrics()
        width = metrics.horizontalAdvance(self._title()) + 2 * self._GAP
        for label in self._labels():
            width += self._SWATCH + self._GAP + metrics.horizontalAdvance(label) + 3 * self._GAP
        return QSize(width, max(metrics.height(), self._SWATCH) + 4)

    def paintEvent(self, _event: QPaintEvent) -> None:
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        theme = Theme.from_palette(self.palette())
        metrics = self.fontMetrics()
        middle = self.height() / 2
        painter.setPen(theme.secondary_ink)
        x = 0.0
        title = self._title()
        painter.drawText(QPointF(x, middle + metrics.ascent() / 2 - 1), title)
        x += metrics.horizontalAdvance(title) + 2 * self._GAP
        steps = PROBABILITY_STEPS_DARK if theme.dark else PROBABILITY_STEPS_LIGHT
        for colour, label in zip(steps, self._labels(), strict=True):
            painter.setPen(QPen(theme.ink, 1.0))
            painter.setBrush(QColor(colour))
            painter.drawEllipse(QRectF(x, middle - self._SWATCH / 2, self._SWATCH, self._SWATCH))
            x += self._SWATCH + self._GAP
            painter.setPen(theme.secondary_ink)
            painter.drawText(QPointF(x, middle + metrics.ascent() / 2 - 1), label)
            x += metrics.horizontalAdvance(label) + 3 * self._GAP
