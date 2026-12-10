"""Laying the user's edits over the drawing of a map.

:func:`apply_edits` takes the drawing of a map (``gui/map_drawing.py``) and gives a new
one; the drawing it got stays as it is. It knows elements by their role, their group and
the part they play in it, never the record or the scene they came from.

What follows from an edit without being asked for:

- A label on a feature keeps an ink that can be read: where its fill was changed, it
  carries the ink that stands out better; moved off its feature, the ink of the page.
- What a map draws in the colour of a feature, its outline and the line to its label,
  follows the colour it is given.
- A name along the arc of its feature stays there as long as it fits. A longer or larger
  one becomes a straight label outside the circle, a moved one a straight label.
- The line from a label to its place on the map follows a label that was moved or grew;
  a label moved off its feature gets one.
- Outlines in the colour of the page follow the page. On a dark page, text and lines
  that could not be seen there turn light.
"""

from __future__ import annotations

import dataclasses
import math
from collections.abc import Callable, Iterable
from pathlib import Path

from PySide6.QtCore import QLineF, QPointF, QRectF, QSizeF, Qt
from PySide6.QtGui import QColor, QFont, QFontMetricsF, QPainter, QPainterPath

from gui.export import export_drawing
from gui.feature_style import Theme, contrast_ratio, ink_on
from gui.map_drawing import (
    ArcTextElement,
    LineElement,
    MapDrawing,
    MapElement,
    MapRole,
    PathElement,
    TextElement,
    paint_drawing,
)
from gui.map_editor_edits import (
    EXPORT_DPI,
    TRANSPARENT,
    WHITE,
    Canvas,
    Dash,
    MapEdits,
    Note,
    NoteKind,
    Run,
    Runs,
    Script,
    Style,
    Subject,
    class_target,
    group_target,
    plain_runs,
    role_target,
    runs_text,
)

INK = "#0b0b0b"
#: Text below this contrast is hard to read (WCAG 2.1).
READABLE = 4.5
_SEEN = 3.0  # text that stands out less than this from the page turns
_LINE_SEEN = 1.6
_SCRIPT_SIZE = 0.7
_LEADER_GAP = 3.0
_LEADER_MIN = 6.0  # how far from its feature a label gets a leader of its own
_HEAD_LENGTH, _HEAD_WIDTH = 4.0, 3.2  # of an arrow, in line widths
_PEN = {
    Dash.SOLID: Qt.PenStyle.SolidLine,
    Dash.DASHED: Qt.PenStyle.DashLine,
    Dash.DOTTED: Qt.PenStyle.DotLine,
}

#: The parts that are the line from a thing to its label.
LEADER_PARTS = ("leader", "stem")
Text = TextElement | ArcTextElement

SubjectOf = Callable[[str], Subject]


def part_of(element: MapElement) -> str:
    """The part an element plays in its group: "shape", "label", ...; "" for the only one."""
    part = element.key.removeprefix(element.group).removeprefix(":")
    return part.split("~")[0].split(":")[0]


def is_text(element: MapElement) -> bool:
    return isinstance(element, (TextElement, ArcTextElement))


def edge_of(fill: QColor) -> QColor:
    """The outline of a feature of any colour, as ``Theme.edge`` has it for the classes."""
    return fill.darker(128)


def leader_of(fill: QColor, surface: QColor) -> QColor:
    """The line from a feature of any colour to its label, as ``Theme.leader`` has it."""
    color = fill
    for _ in range(12):
        if contrast_ratio(color, surface) >= 3:
            break
        color = color.darker(112)
    return color


def opaque(color: QColor, below: QColor) -> QColor:
    """How a colour that lets something through looks on top of another."""
    alpha = color.alphaF()
    if alpha >= 1:
        return color
    return QColor.fromRgbF(
        color.redF() * alpha + below.redF() * (1 - alpha),
        color.greenF() * alpha + below.greenF() * (1 - alpha),
        color.blueF() * alpha + below.blueF() * (1 - alpha),
    )


class Resolver:
    """The style that holds for each thing of a map, put together once per thing."""

    def __init__(self, edits: MapEdits, subject_of: SubjectOf) -> None:
        self._edits = edits
        self._subject_of = subject_of
        self._general: dict[tuple[str, str | None], Style] = {}
        self._needs_subject = any(
            target.startswith(("class:", "role:feature")) for target in edits.styles
        )

    def style(self, role: str, group: str) -> Style:
        edits = self._edits
        category = None
        if self._needs_subject and role in (MapRole.FEATURE.value, MapRole.LEGEND.value):
            category = self._subject_of(group).category
        key = (role, category)
        general = self._general.get(key)
        if general is None:
            general = self._general[key] = self._general_style(role, category)
        style = edits.style(group_target(group)).over(general)
        if (
            edits.max_cuts is not None
            and role == MapRole.ENZYME.value
            and style.hidden is None
            and self._subject_of(group).cuts > edits.max_cuts
        ):
            style = dataclasses.replace(style, hidden=True)
        return style

    def is_hidden(self, role: str, group: str) -> bool:
        return bool(self.style(role, group).hidden)

    def _general_style(self, role: str, category: str | None) -> Style:
        edits = self._edits
        style = edits.style(role_target(role))
        if category is None:
            return style
        of_class = edits.style(class_target(category))
        if role == MapRole.LEGEND.value:
            # The legend says what the features look like: their colour, and whether
            # there are any.
            features = of_class.over(edits.style(role_target(MapRole.FEATURE.value)))
            return style.over(Style(fill=features.fill, hidden=features.hidden))
        return of_class.over(style)


# ----------------------------------------------------------------- applying


def apply_edits(
    drawing: MapDrawing,
    edits: MapEdits,
    subject_of: SubjectOf,
    font: QFont,
    *,
    only: Iterable[str] | None = None,
) -> MapDrawing:
    """The drawing with the edits; the drawing itself if there are none.

    Args:
        subject_of: what each group stands for.
        font: the font of the map, for texts the user added.
        only: only these groups, for showing what is being dragged.
    """
    if not edits and only is None:
        return drawing
    return _Application(drawing, edits, subject_of, font).run(
        None if only is None else frozenset(only)
    )


class _Application:
    def __init__(
        self, drawing: MapDrawing, edits: MapEdits, subject_of: SubjectOf, font: QFont
    ) -> None:
        self.drawing = drawing
        self.edits = edits
        self.font = font
        self.resolver = Resolver(edits, subject_of)
        self.theme = Theme.for_export()
        canvas = edits.canvas
        self.transparent = canvas.background == TRANSPARENT
        if canvas.background == WHITE:
            self.background = drawing.background
        elif self.transparent:
            self.background = QColor(0, 0, 0, 0)
        else:
            self.background = QColor(canvas.background)
        self.page_changed = not self.transparent and self.background != drawing.background
        # Per group: the shape and the leader as the map has them.
        self.shapes: dict[str, PathElement] = {}
        self.leaders: dict[str, MapElement] = {}
        # Where the label of a group is; None for one along its arc.
        self.label_rects: dict[str, QRectF | None] = {}
        self.starts: list[QPointF] = []  # where the lines to labels begin

    def run(self, only: frozenset[str] | None) -> MapDrawing:
        edits = self.edits
        touched = set(edits.positions) | set(edits.texts)
        elements = self.drawing.elements
        if only is not None:
            elements = tuple(e for e in elements if e.group in only)
        visible = []
        for element in elements:
            style = self.resolver.style(element.role.value, element.group)
            part = part_of(element)
            if style.hidden or (style.label_hidden and part in ("label", *LEADER_PARTS)):
                continue
            visible.append((element, part, style))
            if is_text(element):
                if style.text_size is not None or style.bold is not None:
                    touched.add(element.group)
            elif part == "leader":
                self.leaders[element.group] = element
                if isinstance(element, LineElement):
                    self.starts.append(element.line.p1())
            elif part == "shape" and element.group not in self.shapes:
                self.shapes[element.group] = element

        behind, above = self._notes(only)
        result: list[MapElement] = list(behind)
        for element, part, style in visible:
            if is_text(element):
                continue
            if part == "leader" and element.group in touched:
                continue  # laid out again with its label, below
            result.append(self._restyled(element, part, style))
        for element, _part, style in visible:
            if is_text(element) and element.group in touched:
                leader = self._leader(element, style)
                if leader is not None:
                    result.append(leader)
        # Texts on top, in their order; nothing in a map lies over a text of it.
        for element, _part, style in visible:
            if is_text(element):
                result.extend(self._text(element, style))
        result.extend(above)
        return MapDrawing(self.drawing.size, self.background, tuple(result))

    # -- shapes and lines

    def _restyled(self, element: MapElement, part: str, style: Style) -> MapElement:
        if not isinstance(element, (PathElement, LineElement)):
            return element  # a kind this does not know stays as it is
        to_label = part in LEADER_PARTS
        line = style.leader if to_label else style.line
        width = None if to_label else style.line_width
        dash = None if to_label else style.dash
        if line is None and style.fill is not None:
            line = self._following(element, part, QColor(style.fill))
        changes: dict = {}
        if element.stroke is not None or line is not None:
            stroke = element.stroke
            if line is not None:
                changes["stroke"] = QColor(line)
                if to_label and style.leader is None and self.page_changed:
                    changes["stroke"] = self._seen(QColor(line), _LINE_SEEN)
            elif stroke == self.drawing.background and self.page_changed:
                changes["stroke"] = self.background
            elif stroke is not None and self.page_changed:
                seen = self._seen(stroke, _LINE_SEEN)
                if seen is not stroke:
                    changes["stroke"] = seen
            if width == 0:
                # Qt draws a pen of no width as a hairline.
                changes["stroke"] = (
                    None if isinstance(element, PathElement) else QColor(Qt.GlobalColor.transparent)
                )
            elif width is not None:
                changes["stroke_width"] = width
            if dash is not None:
                changes["stroke_style"] = _PEN[dash]
        if isinstance(element, PathElement) and element.fill is not None and style.fill is not None:
            changes["fill"] = QColor(style.fill)
        return dataclasses.replace(element, **changes) if changes else element

    def _following(self, element: MapElement, part: str, fill: QColor) -> QColor | None:
        """The colour of an outline or line that has that of its feature, when the
        feature gets another; ``None`` for one that has a colour of its own."""
        if isinstance(element, PathElement) and element.fill is not None:
            return edge_of(fill) if element.stroke == edge_of(element.fill) else None
        shape = self.shapes.get(element.group)
        if part in LEADER_PARTS and shape is not None and shape.fill is not None:
            surface = self.drawing.background
            if element.stroke == leader_of(shape.fill, surface):
                return leader_of(fill, surface)
        return None

    def _seen(self, color: QColor, least: float) -> QColor:
        """A colour as it is if it stands out from a page of another colour, else an ink
        that does."""
        if contrast_ratio(color, self.background) >= least:
            return color
        return ink_on(self.background)

    # -- text

    def _text(self, element: Text, style: Style) -> list[Text]:
        group = element.group
        runs = self.edits.texts.get(group)
        font = self._font(element.font, style)
        position = self.edits.positions.get(group)
        rect = self._label_rect(element, style)
        color = self._ink(element, style, rect)
        if runs is None and font is element.font and position is None:
            if color is element.color:
                return [element]
            return [dataclasses.replace(element, color=color)]
        if isinstance(element, ArcTextElement):
            if rect is None:
                return lay_out_arc(element, runs or plain_runs(element.text), font, color)
            element = TextElement(
                element.key,
                element.role,
                group,
                element.text,
                rect,
                Qt.AlignmentFlag.AlignCenter,
                font,
                color,
            )
        return lay_out_runs(element, runs or plain_runs(element.text), font, color, rect)

    def _font(self, font: QFont, style: Style) -> QFont:
        if style.text_size is None and style.bold is None and style.italic is None:
            return font
        font = QFont(font)
        if style.text_size is not None:
            font.setPixelSize(style.text_size)
        if style.bold is not None:
            font.setBold(style.bold)
        if style.italic is not None:
            font.setItalic(style.italic)
        return font

    def _label_rect(self, element: Text, style: Style) -> QRectF | None:
        group = element.group
        if group not in self.label_rects:
            if isinstance(element, ArcTextElement):
                self.label_rects[group] = self._arc_rect(element, style)
            else:
                self.label_rects[group] = self._straight_rect(element, style)
        return self.label_rects[group]

    def _arc_rect(self, element: ArcTextElement, style: Style) -> QRectF | None:
        """Where a name is that leaves its arc; ``None`` for one that stays on it."""
        runs = self.edits.texts.get(element.group) or plain_runs(element.text)
        font = self._font(element.font, style)
        size = runs_size(runs, font)
        position = self.edits.positions.get(element.group)
        if position is not None:
            return _rect_around(self._at(position), size)
        if self._fits_arc(element, size.width(), font):
            return None
        # Outside the circle, with its near end where the lines to other labels begin.
        tips = [math.dist(p.toTuple(), element.center.toTuple()) for p in self.starts]
        radius = max([element.radius + size.height(), *tips]) + 10
        radians = math.radians(element.angle)
        dx, dy = math.sin(radians), -math.cos(radians)
        middle = element.center + QPointF(
            dx * radius + size.width() / 2 * dx, dy * radius + size.height() / 2 * dy
        )
        return _rect_around(middle, size)

    def _fits_arc(self, element: ArcTextElement, width: float, font: QFont) -> bool:
        before = QFontMetricsF(element.font)
        metrics = QFontMetricsF(font)
        if (
            width <= before.horizontalAdvance(element.text) + 0.5
            and metrics.capHeight() <= before.capHeight() + 0.1
        ):
            return True
        shape = self.shapes.get(element.group)
        if shape is None:
            return False
        half = math.degrees(width / 2 / element.radius)
        if half >= 180:
            return False
        rise = metrics.capHeight() / 2
        # All along, not only at its ends: a long name comes round to its feature again.
        places = [(element.angle + step / 8 * half, element.radius) for step in range(-8, 9)]
        places += [(element.angle, element.radius + side * rise) for side in (-1, 1)]
        return all(
            shape.path.contains(polar(element.center, radius, angle)) for angle, radius in places
        )

    def _straight_rect(self, element: TextElement, style: Style) -> QRectF:
        group = element.group
        runs = self.edits.texts.get(group)
        position = self.edits.positions.get(group)
        font = self._font(element.font, style)
        rect = element.rect
        if runs is not None or position is not None or font is not element.font:
            size = runs_size(runs or plain_runs(element.text), font)
            if position is not None:
                rect = _rect_around(self._at(position), size)
            else:
                rect = _resized(element.rect, element.alignment, size)
        return rect

    def _ink(self, element: Text, style: Style, rect: QRectF | None) -> QColor:
        if style.text_color is not None:
            return QColor(style.text_color)
        shape = self.shapes.get(element.group)
        if shape is not None and shape.fill is not None:
            was_on = shape.path.contains(text_middle(element))
            if rect is None or shape.path.contains(rect.center()):
                if style.fill is not None or not was_on:
                    return ink_on(QColor(style.fill) if style.fill is not None else shape.fill)
                return element.color
            if was_on:
                page = self.background if not self.transparent else QColor(WHITE)
                return ink_on(page)
        if self.page_changed:
            return self._seen(element.color, _SEEN)
        return element.color

    # -- leaders

    def _leader(self, label: Text, style: Style) -> LineElement | None:
        group = label.group
        rect = self._label_rect(label, style)
        if rect is None:
            return None
        old = self.leaders.get(group)
        color = QColor(style.leader) if style.leader is not None else None
        if old is not None and isinstance(label, TextElement):
            start = _map_end(old, label.rect)
            width, pen = old.stroke_width, old.stroke_style
            if color is None and style.fill is not None:
                color = self._following(old, "leader", QColor(style.fill))
            color = color or old.stroke
        else:
            shape = self.shapes.get(group)
            moved = group in self.edits.positions or isinstance(label, ArcTextElement)
            if not moved or shape is None or shape.fill is None:
                return None
            start = _nearest(shape.path, rect.center())
            width, pen = 1.0, Qt.PenStyle.SolidLine
            fill = QColor(style.fill) if style.fill is not None else shape.fill
            color = color or leader_of(fill, self.drawing.background)
            if _distance(start, rect) < _LEADER_MIN or shape.path.contains(rect.center()):
                return None
        if self.page_changed and style.leader is None:
            color = self._seen(color, _LINE_SEEN)
        end = _attachment(rect, start)
        if end is None:
            return None
        return LineElement(
            f"{group}:leader", label.role, group, QLineF(start, end), color, width, pen
        )

    # -- what the user added

    def _notes(self, only: frozenset[str] | None) -> tuple[list[MapElement], list[MapElement]]:
        behind: list[MapElement] = []
        above: list[MapElement] = []
        for note in self.edits.notes:
            if only is not None and note.group not in only:
                continue
            style = self.resolver.style(MapRole.NOTE.value, note.group)
            if style.hidden:
                continue
            (behind if note.behind else above).extend(self._note(note, style))
        return behind, above

    def _note(self, note: Note, style: Style) -> list[MapElement]:
        group, role = note.group, MapRole.NOTE
        ink = QColor(INK)
        if self.page_changed:
            ink = self._seen(ink, _SEEN)
        line = QColor(style.line) if style.line is not None else ink
        width = 1.5 if style.line_width is None else style.line_width
        pen = _PEN[style.dash or Dash.SOLID]
        start, end = self._at(note.start), self._at(note.end)
        if note.kind is NoteKind.TEXT:
            font = self._font(self.font, style)
            color = QColor(style.text_color) if style.text_color is not None else ink
            rect = _rect_around(start, runs_size(note.runs, font))
            base = TextElement(
                f"{group}:label", role, group, "", rect, Qt.AlignmentFlag.AlignCenter, font, color
            )
            return list(lay_out_runs(base, note.runs, font, color, rect))
        if note.kind is NoteKind.ARROW:
            whole = QLineF(start, end)
            if not note.head or whole.length() < 1:
                return [LineElement(f"{group}:line", role, group, whole, line, width, pen)]
            size = min(max(_HEAD_LENGTH * width, 6.0), whole.length())
            head = _arrow_head(whole, size, size * _HEAD_WIDTH / _HEAD_LENGTH)
            shaft = QLineF(start, whole.pointAt(1 - 0.8 * size / whole.length()))
            return [
                LineElement(f"{group}:line", role, group, shaft, line, width, pen),
                PathElement(f"{group}:head", role, group, head, fill=line),
            ]
        path = QPainterPath()
        box = QRectF(start, end).normalized()
        if note.ellipse:
            path.addEllipse(box)
        else:
            path.addRect(box)
        fill = QColor(style.fill) if style.fill is not None else None
        stroke = line if width > 0 else None
        return [PathElement(f"{group}:shape", role, group, path, fill, stroke, width or 1.0, pen)]

    def _at(self, point: tuple[float, float]) -> QPointF:
        size = self.drawing.size
        return QPointF(point[0] * size.width(), point[1] * size.height())


# -------------------------------------------------------------------- texts


def _run_font(run: Run, font: QFont) -> QFont:
    if not run.bold and not run.italic and run.script is Script.NORMAL:
        return font
    result = QFont(font)
    if run.bold:
        result.setBold(True)
    if run.italic:
        result.setItalic(True)
    if run.script is not Script.NORMAL:
        result.setPixelSize(max(1, round(font.pixelSize() * _SCRIPT_SIZE)))
    return result


def runs_size(runs: Runs, font: QFont) -> QSizeF:
    width = sum(QFontMetricsF(_run_font(run, font)).horizontalAdvance(run.text) for run in runs)
    return QSizeF(width, QFontMetricsF(font).height())


def lay_out_runs(
    element: TextElement, runs: Runs, font: QFont, color: QColor, rect: QRectF
) -> list[TextElement]:
    """A text as one element per run, side by side; a plain text stays one element."""
    if len(runs) == 1 and runs[0] == Run(runs[0].text):
        return [dataclasses.replace(element, text=runs[0].text, rect=rect, font=font, color=color)]
    metrics = QFontMetricsF(font)
    size = runs_size(runs, font)
    line = _resized(rect, element.alignment, size)
    baseline = line.center().y() - metrics.height() / 2 + metrics.ascent()
    x = line.left()
    result = []
    for index, run in enumerate(run for run in runs if run.text):
        run_font = _run_font(run, font)
        run_metrics = QFontMetricsF(run_font)
        width = run_metrics.horizontalAdvance(run.text)
        shift = {
            Script.NORMAL: 0.0,
            Script.SUPER: -metrics.ascent() * 0.35,
            Script.SUB: metrics.descent() * 0.6,
        }[run.script]
        top = baseline + shift - run_metrics.ascent()
        result.append(
            dataclasses.replace(
                element,
                key=element.key if index == 0 else f"{element.key}~{index}",
                text=run.text,
                rect=QRectF(x, top, width, run_metrics.height()),
                alignment=Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                font=run_font,
                color=color,
            )
        )
        x += width
    return result


def lay_out_arc(
    element: ArcTextElement, runs: Runs, font: QFont, color: QColor
) -> list[ArcTextElement]:
    """A name along its arc as one element per run, one after the other."""
    metrics = QFontMetricsF(font)
    flipped = 90 < element.angle % 360 < 270
    along = -runs_size(runs, font).width() / 2
    result = []
    for index, run in enumerate(run for run in runs if run.text):
        run_font = _run_font(run, font)
        width = QFontMetricsF(run_font).horizontalAdvance(run.text)
        turn = math.degrees((along + width / 2) / element.radius)
        rise = {
            Script.NORMAL: 0.0,
            Script.SUPER: metrics.ascent() * 0.3,
            Script.SUB: -metrics.ascent() * 0.2,
        }[run.script]
        result.append(
            dataclasses.replace(
                element,
                key=element.key if index == 0 else f"{element.key}~{index}",
                text=run.text,
                angle=element.angle + (-turn if flipped else turn),
                radius=element.radius + (-rise if flipped else rise),
                font=run_font,
                color=color,
            )
        )
        along += width
    return result


def polar(center: QPointF, radius: float, angle: float) -> QPointF:
    """The point at an angle clockwise from twelve o'clock."""
    radians = math.radians(angle)
    return QPointF(center.x() + radius * math.sin(radians), center.y() - radius * math.cos(radians))


def arc_band(element: ArcTextElement) -> QPainterPath:
    """The stretch of ring that the letters of a name along an arc take up."""
    metrics = QFontMetricsF(element.font)
    half = math.degrees(metrics.horizontalAdvance(element.text) / 2 / element.radius)
    rise = metrics.ascent() / 2 + 1
    outer, inner = element.radius + rise, max(0.0, element.radius - rise)
    first = 90 - (element.angle - half)
    path = QPainterPath()
    box = _circle(element.center, outer)
    path.arcMoveTo(box, first)
    path.arcTo(box, first, -2 * half)
    path.arcTo(_circle(element.center, inner), first - 2 * half, 2 * half)
    path.closeSubpath()
    return path


def _circle(center: QPointF, radius: float) -> QRectF:
    return QRectF(center.x() - radius, center.y() - radius, 2 * radius, 2 * radius)


def text_middle(element: Text) -> QPointF:
    if isinstance(element, ArcTextElement):
        return polar(element.center, element.radius, element.angle)
    return element.rect.center()


def tight_rect(element: Text) -> QRectF:
    """Where the letters of a text are: maps give their labels a little room besides."""
    if isinstance(element, ArcTextElement):
        return arc_band(element).boundingRect()
    width = QFontMetricsF(element.font).horizontalAdvance(element.text)
    height = QFontMetricsF(element.font).height()
    return _resized(element.rect, element.alignment, QSizeF(width, height))


def full_text(elements: Iterable[MapElement]) -> str:
    """The text of one group, joined from its runs."""
    return runs_text(tuple(Run(element.text) for element in elements if is_text(element)))


# ----------------------------------------------------------------- geometry


def _rect_around(middle: QPointF, size: QSizeF) -> QRectF:
    return QRectF(
        middle.x() - size.width() / 2,
        middle.y() - size.height() / 2,
        size.width(),
        size.height(),
    )


def _resized(rect: QRectF, alignment: Qt.AlignmentFlag, size: QSizeF) -> QRectF:
    """A rectangle of another size, held where its text is aligned."""
    if alignment & Qt.AlignmentFlag.AlignLeft:
        x = rect.left()
    elif alignment & Qt.AlignmentFlag.AlignRight:
        x = rect.right() - size.width()
    else:
        x = rect.center().x() - size.width() / 2
    return QRectF(x, rect.center().y() - size.height() / 2, size.width(), size.height())


def _map_end(leader: MapElement, label: QRectF) -> QPointF:
    """The end of a leader that is at the map: the one further from its label."""
    if isinstance(leader, LineElement):
        ends = (leader.line.p1(), leader.line.p2())
    else:
        ends = (leader.path.pointAtPercent(0), leader.path.pointAtPercent(1))
    return max(ends, key=lambda point: _distance(point, label))


def _distance(point: QPointF, rect: QRectF) -> float:
    dx = max(rect.left() - point.x(), 0, point.x() - rect.right())
    dy = max(rect.top() - point.y(), 0, point.y() - rect.bottom())
    return (dx * dx + dy * dy) ** 0.5


def _attachment(rect: QRectF, start: QPointF) -> QPointF | None:
    """Where a leader from ``start`` meets a label; ``None`` if it begins inside it."""
    middle = rect.center()
    if rect.contains(start):
        return None
    if start.x() < rect.left():
        return QPointF(rect.left() - _LEADER_GAP, middle.y())
    if start.x() > rect.right():
        return QPointF(rect.right() + _LEADER_GAP, middle.y())
    return QPointF(start.x(), rect.top() - 1 if start.y() < rect.top() else rect.bottom() + 1)


def _nearest(path: QPainterPath, point: QPointF) -> QPointF:
    """The point on the outline of a shape that is nearest to ``point``."""
    samples = [path.pointAtPercent(i / 120) for i in range(121)]
    return min(samples, key=lambda p: (p.x() - point.x()) ** 2 + (p.y() - point.y()) ** 2)


def _arrow_head(line: QLineF, length: float, width: float) -> QPainterPath:
    tip = line.p2()
    back = line.pointAt(1 - length / line.length())
    normal = line.normalVector().unitVector()
    dx, dy = normal.dx() * width / 2, normal.dy() * width / 2
    path = QPainterPath(tip)
    path.lineTo(back.x() + dx, back.y() + dy)
    path.lineTo(back.x() - dx, back.y() - dy)
    path.closeSubpath()
    return path


# ---------------------------------------------------------------- exporting


def paint_page(painter: QPainter, drawing: MapDrawing, canvas: Canvas) -> None:
    """Paint an edited drawing as large as it is on paper, and the page under it if the
    user gave it a colour. Without one nothing is painted there, as in the direct export."""
    if canvas.unit != 1:
        painter.scale(canvas.unit, canvas.unit)
    if canvas.background not in (WHITE, TRANSPARENT):
        painter.fillRect(QRectF(QPointF(0, 0), drawing.size), drawing.background)
    paint_drawing(painter, drawing)


def export_edited(path: Path, drawing: MapDrawing, canvas: Canvas, title: str) -> None:
    """Write an edited drawing as PNG, SVG or PDF.

    Raises:
        ValueError: for an unknown suffix.
        OSError: if the file cannot be written.
    """
    export_drawing(
        path,
        drawing.size * canvas.unit,
        title,
        drawing.background,
        lambda painter: paint_page(painter, drawing, canvas),
        what="a map",
        dpi=None if canvas.dpi == EXPORT_DPI else canvas.dpi,
    )
