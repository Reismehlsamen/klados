"""What the user changed about the picture of a map, as plain data.

The map itself is never edited. :class:`MapEdits` is a list of overrides that are laid
over the drawing of a map each time it is drawn (``gui/map_editor_apply.py``), so that
resetting is dropping an override, and a map whose record changed gets the same
overrides again. Nothing here needs Qt.

Rules:

- A style belongs to a target: ``role:<role>`` (all enzymes), ``class:<class>`` (all
  coding features) or ``group:<group>`` (one thing, under the name its elements carry in
  ``gui/map_drawing.py``). Where several apply, the more specific one wins, property by
  property; a property that is ``None`` says nothing.
- The entries of the legend follow the features: the colour given to a class is that of
  its swatch, and a class that is hidden loses its entry.
- Positions are fractions of the picture, 0 to 1 from its top left corner, so that they
  stay where they are when the size of the picture changes. A moved text is placed by
  the middle of its box.
- Sizes of type and lines are in units of the drawing, in which the type of a map is
  always :data:`BASE_TEXT` high. How large that is on paper says the canvas: a picture
  for a small figure is laid out on a small area and then scaled as a whole, so that its
  lines and gaps get finer along with its type, and a label that was made twice as large
  as the others stays so. In every file that is exported a point is 1/72 inch.
- A text consists of runs, pieces that are italic, bold, raised or lowered on their own.
"""

from __future__ import annotations

import dataclasses
import enum
from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Any

POINTS_PER_MM = 72 / 25.4
NOTE_PREFIX = "note:"
TRANSPARENT = "transparent"
WHITE = "#ffffff"
#: The type size of a map in units of its drawing.
BASE_TEXT = 13
#: Resolution of the direct export: two pixels for each unit of the drawing.
EXPORT_DPI = 144
MIN_DPI, MAX_DPI = 72, 1200
MIN_MM, MAX_MM = 20.0, 1200.0
MIN_TEXT, MAX_TEXT = 4, 200
MIN_POINTS, MAX_POINTS = 3.0, 100.0
MAX_LINE_WIDTH = 40.0


class EditsError(ValueError):
    """Edits that make no sense, for example from a damaged file."""


@dataclass(frozen=True, slots=True)
class Subject:
    """What a group of elements stands for: one feature, one cut site, the title, ..."""

    group: str
    role: str  # the value of a ``MapRole``
    name: str  # as a person would call it: "bla (CDS)", "EcoRI (396)"
    category: str | None = None  # the value of a ``FeatureClass``
    cuts: int = 0  # how often the enzyme of a cut site cuts


# ------------------------------------------------------------------ targets


def role_target(role: str) -> str:
    return f"role:{role}"


def class_target(category: str) -> str:
    return f"class:{category}"


def group_target(group: str) -> str:
    return f"group:{group}"


# ------------------------------------------------------------------- styles


class Dash(enum.Enum):
    SOLID = "solid"
    DASHED = "dashed"
    DOTTED = "dotted"


@dataclass(frozen=True, slots=True)
class Style:
    """What an override says about the look of its target; ``None`` says nothing."""

    fill: str | None = None
    #: The colour of outlines, marks and lines; of an own arrow or frame its line.
    line: str | None = None
    line_width: float | None = None
    dash: Dash | None = None
    leader: str | None = None
    text_color: str | None = None
    text_size: int | None = None
    bold: bool | None = None
    italic: bool | None = None
    hidden: bool | None = None
    label_hidden: bool | None = None

    @property
    def is_empty(self) -> bool:
        return self == _EMPTY

    def over(self, below: Style) -> Style:
        """This style where it says something, ``below`` where it does not."""
        if self == _EMPTY:
            return below
        if below == _EMPTY:
            return self
        return Style(
            **{
                name: getattr(below, name) if (value := getattr(self, name)) is None else value
                for name in STYLE_FIELDS
            }
        )

    def without(self, names: set[str] | frozenset[str]) -> Style:
        return dataclasses.replace(self, **dict.fromkeys(names))

    def set_properties(self) -> dict[str, Any]:
        return {name: value for name in STYLE_FIELDS if (value := getattr(self, name)) is not None}


STYLE_FIELDS = tuple(f.name for f in dataclasses.fields(Style))
_EMPTY = Style()
#: What "copy format" takes along: the look, not whether something is shown.
FORMAT_FIELDS = tuple(name for name in STYLE_FIELDS if name not in ("hidden", "label_hidden"))


# --------------------------------------------------------------------- text


class Script(enum.Enum):
    NORMAL = ""
    SUPER = "super"
    SUB = "sub"


@dataclass(frozen=True, slots=True)
class Run:
    """A piece of a text with a look of its own, on top of the look of the whole text."""

    text: str
    bold: bool = False
    italic: bool = False
    script: Script = Script.NORMAL


Runs = tuple[Run, ...]


def plain_runs(text: str) -> Runs:
    return (Run(text),) if text else ()


def runs_text(runs: Runs) -> str:
    return "".join(run.text for run in runs)


# -------------------------------------------------------------------- notes


class NoteKind(enum.Enum):
    TEXT = "text"
    ARROW = "arrow"
    FRAME = "frame"


Point = tuple[float, float]


@dataclass(frozen=True, slots=True)
class Note:
    """Something the user added. A text sits with its middle at ``start``; an arrow runs
    from ``start`` to ``end``; a frame spans the two. The look is a style of its group."""

    number: int
    kind: NoteKind
    start: Point
    end: Point = (0.0, 0.0)
    runs: Runs = ()
    head: bool = True  # an arrow without a head is a line
    ellipse: bool = False
    behind: bool = False  # a frame under the map

    @property
    def group(self) -> str:
        return f"{NOTE_PREFIX}{self.number}"


# ------------------------------------------------------------------- canvas


@dataclass(frozen=True, slots=True)
class Canvas:
    """The picture as a whole. Without a size it has that of the direct export, and its
    type as well; an empty family is that of the direct export."""

    width: float | None = None  # in points, as the height and the type size
    height: float | None = None
    font_family: str = ""
    font_size: float | None = None
    background: str = WHITE
    dpi: int = EXPORT_DPI

    @property
    def unit(self) -> float:
        """How many points a unit of the drawing is."""
        if self.width is None or self.height is None or self.font_size is None:
            return 1.0
        return self.font_size / BASE_TEXT


class Purpose(enum.Enum):
    """What a picture is made for; sets size, type, resolution and background at once."""

    EXPORT = "export"
    ONE_COLUMN = "one_column"
    TWO_COLUMNS = "two_columns"
    SLIDE = "slide"
    POSTER = "poster"


# width in mm, height as a part of the width (circular, linear), type size in points,
# resolution, background
_PURPOSES: dict[Purpose, tuple[float, float, float, float, int, str]] = {
    Purpose.ONE_COLUMN: (85.0, 0.85, 0.6, 6.0, 600, WHITE),
    Purpose.TWO_COLUMNS: (170.0, 0.7, 0.4, 7.0, 600, WHITE),
    Purpose.SLIDE: (254.0, 0.5625, 0.5625, 13.0, 220, TRANSPARENT),
    Purpose.POSTER: (400.0, 0.8, 0.4, 20.0, 300, WHITE),
}


def purpose_canvas(purpose: Purpose, *, circular: bool, font_family: str = "") -> Canvas:
    if purpose is Purpose.EXPORT:
        return Canvas(font_family=font_family)
    width, tall, flat, font_size, dpi, background = _PURPOSES[purpose]
    points = width * POINTS_PER_MM
    return Canvas(
        points, points * (tall if circular else flat), font_family, font_size, background, dpi
    )


def canvas_purpose(canvas: Canvas, *, circular: bool) -> Purpose | None:
    """Which purpose a canvas is exactly that of, or ``None``."""
    for purpose in Purpose:
        if canvas == purpose_canvas(purpose, circular=circular, font_family=canvas.font_family):
            return purpose
    return None


# -------------------------------------------------------------------- edits


@dataclass(frozen=True)
class MapEdits:
    """Everything the user changed. Immutable: every change makes a new object, and the
    mappings in it are never altered."""

    styles: Mapping[str, Style] = field(default_factory=dict)
    texts: Mapping[str, Runs] = field(default_factory=dict)
    positions: Mapping[str, Point] = field(default_factory=dict)
    notes: tuple[Note, ...] = ()
    canvas: Canvas = Canvas()
    #: Whether what is shown takes the room of what is hidden.
    tidy: bool = True
    #: Enzymes that cut more often than this are hidden; ``None`` for no limit.
    max_cuts: int | None = None

    def __bool__(self) -> bool:
        return self != NO_EDITS

    def style(self, target: str) -> Style:
        return self.styles.get(target, _EMPTY)

    def with_style(self, target: str, **properties: Any) -> MapEdits:
        """With some properties of a target set; ``None`` takes one back."""
        style = dataclasses.replace(self.style(target), **properties)
        styles = {name: value for name, value in self.styles.items() if name != target}
        if not style.is_empty:
            styles[target] = style
        return dataclasses.replace(self, styles=styles)

    def without_properties(self, targets: set[str], names: set[str]) -> MapEdits:
        """With some properties of several targets taken back, so that a more general
        style shows through."""
        styles = {}
        for target, style in self.styles.items():
            if target in targets:
                style = style.without(names)
            if not style.is_empty:
                styles[target] = style
        return dataclasses.replace(self, styles=styles)

    def with_text(self, group: str, runs: Runs | None) -> MapEdits:
        """With another text; ``None`` for the text of the map."""
        if (note := self.note(group)) is not None:
            return self.with_note(dataclasses.replace(note, runs=runs or ()))
        return dataclasses.replace(self, texts=_put(self.texts, group, runs))

    def with_position(self, group: str, position: Point | None) -> MapEdits:
        """With a text somewhere else; ``None`` for where the map puts it."""
        if (note := self.note(group)) is not None:
            return self if position is None else self.with_note(_moved_to(note, position))
        return dataclasses.replace(self, positions=_put(self.positions, group, position))

    # -- notes

    def note(self, group: str) -> Note | None:
        return next((note for note in self.notes if note.group == group), None)

    def next_note_number(self) -> int:
        return max((note.number for note in self.notes), default=0) + 1

    def with_note(self, note: Note) -> MapEdits:
        """With a note added, or the one of its number replaced."""
        if self.note(note.group) is None:
            return dataclasses.replace(self, notes=(*self.notes, note))
        notes = tuple(note if old.number == note.number else old for old in self.notes)
        return dataclasses.replace(self, notes=notes)

    # -- taking changes back

    def without_group(self, group: str) -> MapEdits:
        """Without anything that was changed about one thing; an own note is removed."""
        target = group_target(group)
        return dataclasses.replace(
            self,
            styles={name: style for name, style in self.styles.items() if name != target},
            texts=_put(self.texts, group, None),
            positions=_put(self.positions, group, None),
            notes=tuple(note for note in self.notes if note.group != group),
        )

    def groups(self) -> set[str]:
        """The things of the map these edits say something about, without own notes."""
        named = {t.removeprefix("group:") for t in self.styles if t.startswith("group:")}
        named |= set(self.texts) | set(self.positions)
        return {group for group in named if not group.startswith(NOTE_PREFIX)}

    # -- what makes a style for other maps

    def general(self) -> MapEdits:
        """Only what holds for any map: the styles of roles and classes, and the picture
        as a whole."""
        return MapEdits(
            styles={t: s for t, s in self.styles.items() if not t.startswith("group:")},
            canvas=self.canvas,
            tidy=self.tidy,
            max_cuts=self.max_cuts,
        )

    def with_general(self, other: MapEdits) -> MapEdits:
        """With the styles of roles and classes of other edits laid over these, property
        by property, and their canvas; what other edits say nothing about stays."""
        general = other.general()
        styles = dict(self.styles)
        for target, style in general.styles.items():
            styles[target] = style.over(styles.get(target, _EMPTY))
        return dataclasses.replace(
            self,
            styles=styles,
            canvas=general.canvas,
            tidy=general.tidy,
            max_cuts=general.max_cuts,
        )


NO_EDITS = MapEdits()


def _put(mapping: Mapping, key: str, value: Any) -> dict:
    result = {name: old for name, old in mapping.items() if name != key}
    if value is not None:
        result[key] = value
    return result


def note_center(note: Note) -> Point:
    if note.kind is NoteKind.TEXT:
        return note.start
    return ((note.start[0] + note.end[0]) / 2, (note.start[1] + note.end[1]) / 2)


def _moved_to(note: Note, position: Point) -> Note:
    x, y = note_center(note)
    dx, dy = position[0] - x, position[1] - y
    return dataclasses.replace(
        note,
        start=(note.start[0] + dx, note.start[1] + dy),
        end=(note.end[0] + dx, note.end[1] + dy),
    )


# --------------------------------------------------------------------- JSON


def edits_to_data(edits: MapEdits) -> dict[str, Any]:
    """Edits as JSON data; what says nothing is left out."""
    data: dict[str, Any] = {}
    if edits.styles:
        data["styles"] = {
            target: _plain(style.set_properties()) for target, style in edits.styles.items()
        }
    if edits.texts:
        data["texts"] = {group: _runs_data(runs) for group, runs in edits.texts.items()}
    if edits.positions:
        data["positions"] = {group: list(point) for group, point in edits.positions.items()}
    if edits.notes:
        data["notes"] = [
            {
                "number": note.number,
                "kind": note.kind.value,
                "start": list(note.start),
                "end": list(note.end),
                "text": _runs_data(note.runs),
                "head": note.head,
                "ellipse": note.ellipse,
                "behind": note.behind,
            }
            for note in edits.notes
        ]
    if edits.canvas != Canvas():
        data["canvas"] = dataclasses.asdict(edits.canvas)
    if not edits.tidy:
        data["tidy"] = False
    if edits.max_cuts is not None:
        data["max_cuts"] = edits.max_cuts
    return data


def edits_from_data(data: Any) -> MapEdits:
    """Edits from JSON data. Raises :class:`EditsError` if any of it makes no sense."""
    try:
        cuts = data.get("max_cuts")
        return MapEdits(
            styles={str(t): _style(s) for t, s in _dict(data.get("styles", {})).items()},
            texts={str(g): _runs(r) for g, r in _dict(data.get("texts", {})).items()},
            positions={str(g): _point(p) for g, p in _dict(data.get("positions", {})).items()},
            notes=tuple(_note(note) for note in _list(data.get("notes", []))),
            canvas=_canvas(_dict(data.get("canvas", {}))),
            tidy=_flag(data.get("tidy", True)),
            max_cuts=None if cuts is None else int(_number(cuts, 1, 1000)),
        )
    except EditsError:
        raise
    except (AttributeError, KeyError, TypeError, ValueError) as exc:
        raise EditsError(f"the edits make no sense: {exc}") from exc


def _plain(properties: dict[str, Any]) -> dict[str, Any]:
    return {k: v.value if isinstance(v, enum.Enum) else v for k, v in properties.items()}


def _runs_data(runs: Runs) -> list[dict[str, Any]]:
    result = []
    for run in runs:
        entry: dict[str, Any] = {"text": run.text}
        if run.bold:
            entry["bold"] = True
        if run.italic:
            entry["italic"] = True
        if run.script is not Script.NORMAL:
            entry["script"] = run.script.value
        result.append(entry)
    return result


def _dict(value: Any) -> dict:
    if not isinstance(value, dict):
        raise EditsError(f"expected an object, found {value!r}")
    return value


def _list(value: Any) -> list:
    if not isinstance(value, list):
        raise EditsError(f"expected a list, found {value!r}")
    return value


def _flag(value: Any) -> bool:
    if not isinstance(value, bool):
        raise EditsError(f"expected true or false, found {value!r}")
    return value


def _number(value: Any, low: float, high: float) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not low <= value <= high:
        raise EditsError(f"expected a number from {low:g} to {high:g}, found {value!r}")
    return value


def _color(value: Any) -> str:
    digits = value[1:] if isinstance(value, str) and value.startswith("#") else ""
    if len(digits) not in (6, 8) or any(c not in "0123456789abcdefABCDEF" for c in digits):
        raise EditsError(f"expected a color such as #2774d0, found {value!r}")
    return value.lower()


def _point(value: Any) -> Point:
    x, y = _list(value)
    # Well beyond the edge is possible after a map got smaller, but not any number.
    return float(_number(x, -5, 5)), float(_number(y, -5, 5))


_PROPERTY_READERS = {
    "fill": _color,
    "line": _color,
    "line_width": lambda value: float(_number(value, 0, MAX_LINE_WIDTH)),
    "dash": Dash,
    "leader": _color,
    "text_color": _color,
    "text_size": lambda value: int(_number(value, MIN_TEXT, MAX_TEXT)),
    "bold": _flag,
    "italic": _flag,
    "hidden": _flag,
    "label_hidden": _flag,
}


def _style(data: Any) -> Style:
    properties = {}
    for name, value in _dict(data).items():
        if name not in _PROPERTY_READERS:
            raise EditsError(f"unknown property {name!r}")
        properties[name] = _PROPERTY_READERS[name](value)
    return Style(**properties)


def _runs(data: Any) -> Runs:
    return tuple(
        Run(
            str(entry["text"]),
            _flag(entry.get("bold", False)),
            _flag(entry.get("italic", False)),
            Script(entry.get("script", "")),
        )
        for entry in map(_dict, _list(data))
    )


def _note(data: Any) -> Note:
    data = _dict(data)
    return Note(
        int(_number(data["number"], 1, 1_000_000)),
        NoteKind(data["kind"]),
        _point(data["start"]),
        _point(data["end"]),
        _runs(data.get("text", [])),
        _flag(data.get("head", True)),
        _flag(data.get("ellipse", False)),
        _flag(data.get("behind", False)),
    )


def _canvas(data: dict) -> Canvas:
    default = Canvas()
    low, high = MIN_MM * POINTS_PER_MM - 1, MAX_MM * POINTS_PER_MM + 1

    def length(name: str) -> float | None:
        value = data.get(name)
        return None if value is None else float(_number(value, low, high))

    size = data.get("font_size")
    background = data.get("background", default.background)
    return Canvas(
        length("width"),
        length("height"),
        str(data.get("font_family", "")),
        None if size is None else float(_number(size, MIN_POINTS, MAX_POINTS)),
        TRANSPARENT if background == TRANSPARENT else _color(background),
        int(_number(data.get("dpi", default.dpi), MIN_DPI, MAX_DPI)),
    )
