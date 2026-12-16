"""Editing the picture of a map: what is selected, what was changed, undo and redo.

A :class:`MapEditSession` is the editing of one map, without any widget: the window and
its canvas show it and call its methods, each of which is one step to undo. Sessions
belong to a file, a record and a kind of map and last until the file is closed
(:class:`MapSessions`). Nothing here changes a record.

What is outlined is what changes: the selection is either the things that were picked,
or all of their class, or all of their kind (:class:`Scope`). A change for all of a
class takes back what single ones of it had of their own, so that it really holds for
all of them. The next pick starts with single things again.
"""

from __future__ import annotations

import dataclasses
import enum
import weakref
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field
from typing import Any

from PySide6.QtCore import QCoreApplication, QObject, QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QFontInfo, QUndoCommand, QUndoStack

from gui.document import Document
from gui.feature_style import FeatureClass, class_label, contrast_ratio, ink_on
from gui.map_drawing import ArcTextElement, MapDrawing, MapElement, MapRole, PathElement
from gui.map_editor_apply import (
    LEADER_PARTS,
    READABLE,
    Resolver,
    Text,
    apply_edits,
    is_text,
    opaque,
    part_of,
    runs_size,
    text_middle,
    tight_rect,
)
from gui.map_editor_edits import (
    BASE_TEXT,
    FORMAT_FIELDS,
    NO_EDITS,
    NOTE_PREFIX,
    TRANSPARENT,
    WHITE,
    Canvas,
    Dash,
    MapEdits,
    Note,
    NoteKind,
    Point,
    Purpose,
    Runs,
    Style,
    Subject,
    canvas_purpose,
    class_target,
    group_target,
    note_center,
    plain_runs,
    purpose_canvas,
    role_target,
)
from gui.map_editor_files import EditsFile, MapStyle
from gui.map_editor_source import MapSource
from gui.map_view import MapMode

_DASHES = {
    Qt.PenStyle.DashLine: Dash.DASHED,
    Qt.PenStyle.DotLine: Dash.DOTTED,
}


def _tr(text: str) -> str:
    return QCoreApplication.translate("MapEditor", text)


class Scope(enum.Enum):
    """How far a selection reaches."""

    ONE = "one"
    CLASS = "class"
    ROLE = "role"


class Align(enum.Enum):
    LEFT = "left"
    CENTER = "center"
    RIGHT = "right"
    MIDDLE = "middle"  # on one height


@dataclass(frozen=True)
class Look:
    """How the selected things look, for the controls that change it. A property that
    none of them has is not in ``has``; one in which they differ is in ``mixed``."""

    values: dict[str, Any] = field(default_factory=dict)
    has: frozenset[str] = frozenset()
    mixed: frozenset[str] = frozenset()

    def __getattr__(self, name: str) -> Any:
        return self.__dict__["values"].get(name)


class MapEditSession(QObject):
    """The editing of one map."""

    changed = Signal()  # the drawing is another one
    selection_changed = Signal()
    # What can be undone is something else. After ``changed``: a change is made before
    # it is on the stack.
    history_changed = Signal()

    def __init__(
        self, source: MapSource, edits: MapEdits = NO_EDITS, parent: QObject | None = None
    ) -> None:
        super().__init__(parent)
        self.source = source
        self._edits = edits
        self._saved = edits
        self._drawing: MapDrawing | None = None
        self._resolver: Resolver | None = None
        # The texts of the map as it is laid out, by group.
        self._originals: tuple[MapDrawing, dict[str, Text]] | None = None
        self._selection: tuple[str, ...] = ()
        self._scope = Scope.ONE
        self.undo_stack = QUndoStack(self)
        # Each style applied, as what it was laid over and what it made; ``edits`` to
        # start with are a style laid over none (the one for new maps).
        self._style_bases: list[tuple[MapEdits, MapEdits]] = [(NO_EDITS, edits)]

    # ------------------------------------------------------------------- state

    @property
    def edits(self) -> MapEdits:
        return self._edits

    @property
    def drawing(self) -> MapDrawing:
        """The map with the edits."""
        if self._drawing is None:
            self._drawing = self._applied(self._edits)
        return self._drawing

    def part(self, groups: Iterable[str], edits: MapEdits | None = None) -> MapDrawing:
        """Only some things of the map, for showing them while they are dragged."""
        edits = self._edits if edits is None else edits
        return apply_edits(
            self.source.drawing(edits),
            edits,
            self.source.subject,
            self.source.font(edits.canvas),
            only=groups,
        )

    def _applied(self, edits: MapEdits) -> MapDrawing:
        return apply_edits(
            self.source.drawing(edits),
            edits,
            self.source.subject,
            self.source.font(edits.canvas),
        )

    def original(self) -> MapDrawing:
        """The map without any edits, as the direct export has it."""
        return self.source.drawing(NO_EDITS)

    @property
    def is_modified(self) -> bool:
        """Whether there are edits that are in no file."""
        return self._edits != self._saved

    def mark_saved(self) -> None:
        self._saved = self._edits

    def missing(self) -> list[str]:
        """The edited things that this map does not have (any more)."""
        return self.source.missing(self._edits)

    def set_source(self, source: MapSource) -> None:
        """The map changed, for example because the record was edited."""
        self.source = source
        self._refresh()

    def file_content(self) -> EditsFile:
        return EditsFile(
            self._edits, self.source.title, len(self.source.record), self.source.is_circular
        )

    def _refresh(self) -> None:
        self._drawing = None
        self._resolver = None
        groups = {element.group for element in self.drawing.elements}
        kept = tuple(group for group in self._selection if group in groups)
        if kept != self._selection:
            self._selection = kept
            if not kept:
                self._scope = Scope.ONE
        self.changed.emit()
        self.selection_changed.emit()

    # ----------------------------------------------------------------- changes

    def change(self, edits: MapEdits, description: str, *, merge: str = "") -> None:
        """Make a change that can be undone. Changes in a row with the same ``merge``
        are one step, such as turning a wheel."""
        if edits != self._edits:
            self.undo_stack.push(_Change(self, self._edits, edits, description, merge))
            self.history_changed.emit()

    def undo(self) -> None:
        self.undo_stack.undo()
        self.history_changed.emit()

    def redo(self) -> None:
        self.undo_stack.redo()
        self.history_changed.emit()

    def _set(self, edits: MapEdits) -> None:
        self._edits = edits
        self._refresh()

    def set_edits(self, edits: MapEdits, description: str) -> None:
        self.change(edits, description)

    # --------------------------------------------------------------- selection

    @property
    def selection(self) -> tuple[str, ...]:
        """The things that were picked."""
        return self._selection

    @property
    def scope(self) -> Scope:
        return self._scope

    def select(self, groups: Iterable[str], *, add: bool = False) -> None:
        """Pick things; with ``add`` in addition to what is picked, or no longer if it is."""
        groups = tuple(dict.fromkeys(groups))
        if add:
            picked = [group for group in self._selection if group not in groups]
            picked += [group for group in groups if group not in self._selection]
            groups = tuple(picked)
        if groups != self._selection or self._scope is not Scope.ONE:
            self._selection = groups
            self._scope = Scope.ONE
            self.selection_changed.emit()

    def set_scope(self, scope: Scope) -> None:
        if scope in self.scopes() and scope is not self._scope:
            self._scope = scope
            self.selection_changed.emit()

    def scopes(self) -> list[Scope]:
        """How far the selection can reach: not beyond what was picked if that is of
        more than one kind."""
        if not self._selection:
            return []
        subjects = self._picked()
        scopes = [Scope.ONE]
        if len({s.category for s in subjects}) == 1 and subjects[0].category is not None:
            scopes.append(Scope.CLASS)
        role = subjects[0].role
        if len({s.role for s in subjects}) == 1 and role in _ROLES_AS_ONE:
            scopes.append(Scope.ROLE)
        return scopes

    def scope_label(self, scope: Scope) -> str:
        subjects = self._picked()
        if scope is Scope.ONE or not subjects:
            return _tr("This one") if len(subjects) == 1 else _tr("These {0}").format(len(subjects))
        if scope is Scope.CLASS:
            label = class_label(FeatureClass(subjects[0].category))
            return _tr("All in class {0}").format(label)
        return _tr("All {0}").format(role_label(subjects[0].role))

    def _picked(self) -> list[Subject]:
        return [self.source.subject(group) for group in self._selection]

    def selected_groups(self) -> set[str]:
        """What a change would change: the things to outline."""
        if self._scope is Scope.ONE or not self._selection:
            return set(self._selection)
        first = self.source.subject(self._selection[0])
        groups = {}
        for element in self.drawing.elements:
            groups.setdefault(element.group, element.role.value)
        if self._scope is Scope.ROLE:
            return {group for group, role in groups.items() if role == first.role}
        return {g for g in groups if self.source.subject(g).category == first.category}

    def title(self) -> str:
        """What is selected, as a heading."""
        subjects = self._picked()
        if not subjects:
            return ""
        if self._scope is not Scope.ONE:
            return self.scope_label(self._scope)
        if len(subjects) == 1:
            return subjects[0].name
        return _tr("{0} selected").format(len(subjects))

    def select_next(self, step: int = 1) -> None:
        """Pick the next thing in the order of the drawing, for use with the keyboard."""
        groups = list(dict.fromkeys(element.group for element in self.drawing.elements))
        if not groups:
            return
        last = self._selection[-1] if self._selection else None
        index = groups.index(last) + step if last in groups else (0 if step > 0 else -1)
        self.select([groups[index % len(groups)]])

    # -------------------------------------------------------------------- look

    def look(self) -> Look:
        """How the selected things look now."""
        return self._look(self.selected_groups())

    def look_of(self, group: str) -> Look:
        return self._look({group})

    def _look(self, groups: set[str]) -> Look:
        found: dict[str, list[Any]] = {}

        def note(name: str, value: Any) -> None:
            values = found.setdefault(name, [])
            if value not in values:
                values.append(value)

        texts: dict[str, list[str]] = {}
        for element in self.drawing.elements:
            if element.group not in groups:
                continue
            part = part_of(element)
            if is_text(element):
                first = element.group not in texts
                texts.setdefault(element.group, []).append(element.text)
                note("text_color", _name(element.color))
                if first:
                    note("text_size", self._text_size(element))
                    note("bold", self._flag(element, "bold", element.font.bold()))
                    note("italic", self._flag(element, "italic", element.font.italic()))
                continue
            if isinstance(element, PathElement) and element.fill is not None and part != "head":
                note("fill", _name(element.fill))
            if part in LEADER_PARTS:
                note("leader", _name(element.stroke))
            elif self._style_of(element).line_width == 0:
                # Without a line, but it can get one again.
                note("line", self._style_of(element).line)
                note("line_width", 0.0)
            elif element.stroke is not None:
                note("line", _name(element.stroke))
                note("line_width", round(element.stroke_width, 2))
                note("dash", _DASHES.get(element.stroke_style, Dash.SOLID))
        for group in groups:
            own = self._edits.note(group)
            if own is not None and own.kind is NoteKind.FRAME:
                found.setdefault("fill", []).append(self._edits.style(group_target(group)).fill)
                note("behind", own.behind)
                note("ellipse", own.ellipse)
            elif own is not None and own.kind is NoteKind.ARROW:
                note("head", own.head)
        for pieces in texts.values():
            note("text", "".join(pieces))
        return Look(
            {name: values[0] for name, values in found.items() if len(values) == 1},
            frozenset(found),
            frozenset(name for name, values in found.items() if len(values) > 1),
        )

    def _style_of(self, element: MapElement) -> Style:
        if self._resolver is None:
            self._resolver = Resolver(self._edits, self.source.subject)
        return self._resolver.style(element.role.value, element.group)

    def _text_size(self, element: Text) -> int:
        size = self._style_of(element).text_size
        if size is not None:
            return size
        original = self._original_text(element.group)
        return original.font.pixelSize() if original is not None else element.font.pixelSize()

    def _flag(self, element: Text, name: str, seen: bool) -> bool:
        value = getattr(self._style_of(element), name)
        if value is not None:
            return value
        # A first run that is italic does not make the whole text italic.
        original = self._original_text(element.group)
        if original is None:
            return False
        return getattr(original.font, name)()

    def _original_text(self, group: str) -> Text | None:
        layout = self.source.drawing(self._edits)
        if self._originals is None or self._originals[0] is not layout:
            texts = {e.group: e for e in layout.elements if is_text(e)}
            self._originals = (layout, texts)
        return self._originals[1].get(group)

    def runs(self, group: str) -> Runs | None:
        """The text of one thing; ``None`` if it has none."""
        note = self._edits.note(group)
        if note is not None:
            return note.runs if note.kind is NoteKind.TEXT else None
        if group in self._edits.texts:
            return self._edits.texts[group]
        original = self._original_text(group)
        return None if original is None else plain_runs(original.text)

    def text_rect(self, group: str, drawing: MapDrawing | None = None) -> QRectF | None:
        """Where the text of one thing is drawn; for a name along an arc, where it would
        be as a straight one in the same place."""
        rect: QRectF | None = None
        for element in (drawing or self.drawing).elements:
            if element.group != group or not is_text(element):
                continue
            if isinstance(element, ArcTextElement):
                original = self._original_text(group) or element
                size = runs_size(self.runs(group) or (), element.font)
                middle = text_middle(original)
                return QRectF(middle - QPointF(size.width() / 2, size.height() / 2), size)
            letters = tight_rect(element)
            rect = letters if rect is None else rect.united(letters)
        return rect

    def contrast_problem(self) -> tuple[float, str] | None:
        """The contrast of a selected text if it is hard to read, and the ink that reads
        better there. Only colours the user chose are questioned."""
        worst: tuple[float, str] | None = None
        groups = self.selected_groups()
        shapes = {
            e.group: e
            for e in self.drawing.elements
            if e.group in groups and part_of(e) == "shape" and isinstance(e, PathElement)
        }
        page = QColor(WHITE) if self._edits.canvas.background == TRANSPARENT else None
        for element in self.drawing.elements:
            if element.group not in groups or not is_text(element):
                continue
            if self._style_of(element).text_color is None:
                continue
            below = page or self.drawing.background
            shape = shapes.get(element.group)
            on_fill = shape is not None and shape.fill is not None
            if on_fill and shape.path.contains(text_middle(element)):
                below = opaque(shape.fill, below)
            ratio = contrast_ratio(element.color, below)
            if ratio < READABLE and (worst is None or ratio < worst[0]):
                worst = (ratio, ink_on(below).name())
        return worst

    # ------------------------------------------------------------------- style

    def set_style(self, description: str, *, merge: str = "", **properties: Any) -> None:
        """Change the look of what is selected; ``None`` takes a property back."""
        if self._selection:
            edits = self._styled(self._edits, properties)
            self.change(edits, description, merge=merge)

    def _styled(self, edits: MapEdits, properties: dict[str, Any]) -> MapEdits:
        names = set(properties)
        if self._scope is Scope.ONE:
            for group in self._selection:
                own = dict(properties)
                subject = self.source.subject(group)
                if "fill" in own and subject.role == MapRole.LEGEND.value:
                    # A legend that shows another colour than the features would lie.
                    edits = self._for_class(edits, subject.category, {"fill": own.pop("fill")})
                if own:
                    edits = edits.with_style(group_target(group), **own)
            return edits
        first = self.source.subject(self._selection[0])
        if self._scope is Scope.CLASS:
            return self._for_class(edits, first.category, properties)
        target = role_target(first.role)
        edits = edits.without_properties(self._below(edits, target), names)
        return edits.with_style(target, **properties)

    def _for_class(
        self, edits: MapEdits, category: str | None, properties: dict[str, Any]
    ) -> MapEdits:
        target = class_target(category or "")
        edits = edits.without_properties(self._below(edits, target), set(properties))
        return edits.with_style(target, **properties)

    def _below(self, edits: MapEdits, target: str) -> set[str]:
        """The more special targets of ``edits`` within a role or class target."""
        below = set()
        for other in edits.styles:
            if other.startswith("group:"):
                subject = self.source.subject(other.removeprefix("group:"))
                if target in (role_target(subject.role), class_target(subject.category or "")):
                    below.add(other)
            elif other.startswith("class:") and target == role_target(MapRole.FEATURE.value):
                below.add(other)
        return below

    def format(self) -> Style | None:
        """The look of the first selected thing, to be given to others."""
        if not self._selection:
            return None
        group = self._selection[0]
        explicit = Resolver(self._edits, self.source.subject).style(
            self.source.subject(group).role, group
        )
        look = self.look_of(group)
        values = {
            name: look.values[name]
            for name in ("fill", "text_size", "bold", "italic", "line_width", "dash")
            if look.values.get(name) is not None
        }
        # The colours of text and outlines follow their surroundings unless someone
        # chose them.
        for name in ("line", "leader", "text_color"):
            if getattr(explicit, name) is not None:
                values[name] = getattr(explicit, name)
        return Style(**values)

    def apply_format(self, style: Style) -> None:
        properties = {
            name: value for name, value in style.set_properties().items() if name in FORMAT_FIELDS
        }
        if properties:
            self.set_style(_tr("Apply format"), **properties)

    # -------------------------------------------------------------------- text

    def set_text(self, group: str, runs: Runs, *, merge: str = "") -> None:
        original = self._original_text(group)
        own = self._edits.note(group) is not None
        back = not own and original is not None and runs == plain_runs(original.text)
        edits = self._edits.with_text(group, None if back else runs)
        self.change(edits, _tr("Change text"), merge=merge)

    # ------------------------------------------------------------------ moving

    def is_movable(self, group: str) -> bool:
        """Shapes stay: they show where something lies on the molecule."""
        return self._edits.note(group) is not None or self.text_rect(group) is not None

    def moved(self, groups: Sequence[str], dx: float, dy: float) -> MapEdits:
        """The edits with some texts and notes moved, by units of the drawing."""
        edits = self._edits
        size = self.drawing.size
        for group in groups:
            place = self._place(group)
            if place is not None:
                x, y = place
                edits = edits.with_position(group, (x + dx / size.width(), y + dy / size.height()))
        return edits

    def _place(self, group: str) -> Point | None:
        note = self._edits.note(group)
        if note is not None:
            return note_center(note)
        if group in self._edits.positions:
            return self._edits.positions[group]
        rect = self.text_rect(group)
        if rect is None:
            return None
        size = self.drawing.size
        return rect.center().x() / size.width(), rect.center().y() / size.height()

    def move(self, groups: Sequence[str], dx: float, dy: float, *, merge: str = "") -> None:
        self.change(self.moved(groups, dx, dy), _tr("Move"), merge=merge)

    def nudge(self, dx: float, dy: float) -> None:
        groups = [group for group in self._selection if self.is_movable(group)]
        if groups:
            self.move(groups, dx, dy, merge="nudge " + " ".join(groups))

    def align(self, how: Align) -> None:
        """Line up the selected texts with the outermost of them."""
        rects = self._movable_rects()
        if len(rects) < 2:
            return
        edits = self._edits
        size = self.drawing.size
        left = min(rect.left() for rect in rects.values())
        right = max(rect.right() for rect in rects.values())
        middle = sum(rect.center().y() for rect in rects.values()) / len(rects)
        for group, rect in rects.items():
            x, y = rect.center().x(), rect.center().y()
            if how is Align.LEFT:
                x = left + rect.width() / 2
            elif how is Align.RIGHT:
                x = right - rect.width() / 2
            elif how is Align.CENTER:
                x = (left + right) / 2
            else:
                y = middle
            edits = edits.with_position(group, (x / size.width(), y / size.height()))
        self.change(edits, _tr("Align"))

    def distribute(self) -> None:
        """Put the selected texts at equal distances between the top and the bottom one."""
        rects = self._movable_rects()
        if len(rects) < 3:
            return
        ordered = sorted(rects, key=lambda group: rects[group].center().y())
        top = rects[ordered[0]].center().y()
        step = (rects[ordered[-1]].center().y() - top) / (len(ordered) - 1)
        edits = self._edits
        size = self.drawing.size
        for index, group in enumerate(ordered):
            y = top + index * step
            x = rects[group].center().x()
            edits = edits.with_position(group, (x / size.width(), y / size.height()))
        self.change(edits, _tr("Distribute"))

    def _movable_rects(self) -> dict[str, QRectF]:
        rects = {}
        for group in self._selection:
            rect = self.text_rect(group)
            if rect is not None:
                rects[group] = rect
        return rects

    # ------------------------------------------------------------------ hiding

    def hide_selected(self) -> None:
        """Hide what is selected; own notes are removed."""
        if not self._selection:
            return
        if self._scope is not Scope.ONE:
            self.set_style(_tr("Hide"), hidden=True)
            return
        edits = self._edits
        for group in self._selection:
            if edits.note(group) is not None:
                edits = edits.without_group(group)
            else:
                edits = edits.with_style(group_target(group), hidden=True)
        only_notes = all(group.startswith(NOTE_PREFIX) for group in self._selection)
        self.change(edits, _tr("Delete") if only_notes else _tr("Hide"))

    def hide_labels(self, hidden: bool = True) -> None:
        self.set_style(
            _tr("Hide label") if hidden else _tr("Show label"), label_hidden=hidden or None
        )

    def labels_hidden(self) -> bool:
        """Whether a selected thing has a label that was hidden."""
        resolver = Resolver(self._edits, self.source.subject)
        return any(
            resolver.style(subject.role, subject.group).label_hidden for subject in self._picked()
        )

    def show(self, group: str) -> None:
        """Show a thing that was hidden by itself."""
        self.change(self._edits.with_style(group_target(group), hidden=None), _tr("Show"))

    def show_all(self) -> None:
        targets = {t for t in self._edits.styles if t.startswith("group:")}
        self.change(self._edits.without_properties(targets, {"hidden"}), _tr("Show"))

    def hidden(self) -> list[Subject]:
        """The things that were hidden one by one, and those the map does not have."""
        return [
            self.source.subject(target.removeprefix("group:"))
            for target, style in self._edits.styles.items()
            if target.startswith("group:") and style.hidden
        ]

    def keep_only_selected(self) -> None:
        """Hide everything else of the kind of what is selected."""
        if not self._selection:
            return
        edits = self._edits
        for role in {subject.role for subject in self._picked()}:
            edits = edits.with_style(role_target(role), hidden=True)
        for group in self.selected_groups():
            edits = edits.with_style(group_target(group), hidden=False)
        self.change(edits, _tr("Keep only selected"))

    def roles(self) -> list[MapRole]:
        """The kinds of things this map has, in the order they are offered."""
        present = {element.role for element in self.original().elements}
        return [role for role in SHOWN_ROLES if role in present]

    def is_shown(self, role: MapRole) -> bool:
        return not self._edits.style(role_target(role.value)).hidden

    def set_shown(self, role: MapRole, shown: bool) -> None:
        edits = self._edits.with_style(role_target(role.value), hidden=None if shown else True)
        label = role_label(role.value)
        text = _tr("Show {0}") if shown else _tr("Hide {0}")
        self.change(edits, text.format(label))

    def set_max_cuts(self, cuts: int | None) -> None:
        self.change(dataclasses.replace(self._edits, max_cuts=cuts), _tr("Choose enzymes"))

    def set_tidy(self, tidy: bool) -> None:
        self.change(dataclasses.replace(self._edits, tidy=tidy), _tr("Rearrange labels"))

    # ------------------------------------------------------------------- notes

    def add_note(self, kind: NoteKind, at: Point = (0.5, 0.5), text: str = "") -> str:
        """Add something of the user's own, select it and return its group."""
        number = self._edits.next_note_number()
        x, y = at
        if kind is NoteKind.TEXT:
            note = Note(number, kind, at, runs=plain_runs(text or _tr("Text")))
            name = _tr("Add text")
        elif kind is NoteKind.ARROW:
            note = Note(number, kind, (x - 0.08, y + 0.06), (x + 0.02, y - 0.02))
            name = _tr("Add arrow")
        else:
            note = Note(number, kind, (x - 0.12, y - 0.08), (x + 0.12, y + 0.08))
            name = _tr("Add frame")
        self.change(self._edits.with_note(note), name)
        self.select([note.group])
        return note.group

    def set_note(self, group: str, *, merge: str = "", **properties: Any) -> None:
        """Change an own note: its points, whether an arrow has a head, ..."""
        note = self._edits.note(group)
        if note is not None:
            edits = self._edits.with_note(dataclasses.replace(note, **properties))
            self.change(edits, _tr("Change note"), merge=merge)

    def set_notes(self, **properties: Any) -> None:
        """The same for every selected note it makes sense for."""
        edits = self._edits
        for group in self._selection:
            note = edits.note(group)
            if note is not None:
                edits = edits.with_note(dataclasses.replace(note, **properties))
        self.change(edits, _tr("Change note"))

    # --------------------------------------------------------- picture, styles

    def set_canvas(self, *, merge: str = "", **properties: Any) -> None:
        canvas = self._edits.canvas
        if {"width", "height", "font_size"} & set(properties):
            # A picture has a size of its own in all of these or in none.
            now = self.canvas()
            canvas = dataclasses.replace(
                canvas, width=now.width, height=now.height, font_size=now.font_size
            )
        canvas = dataclasses.replace(canvas, **properties)
        self.change(
            dataclasses.replace(self._edits, canvas=canvas), _tr("Change picture"), merge=merge
        )

    def purpose(self) -> Purpose | None:
        return canvas_purpose(self._edits.canvas, circular=self.source.is_circular)

    def set_purpose(self, purpose: Purpose) -> None:
        canvas = purpose_canvas(
            purpose,
            circular=self.source.is_circular,
            font_family=self._edits.canvas.font_family,
        )
        self.change(dataclasses.replace(self._edits, canvas=canvas), _tr("Change picture"))

    def canvas(self) -> Canvas:
        """The canvas with nothing left open: size and type as they are drawn."""
        canvas = self._edits.canvas
        size = self.drawing.size * canvas.unit
        family = QFontInfo(self.source.font(canvas)).family()
        return dataclasses.replace(
            canvas,
            width=canvas.width or size.width(),
            height=canvas.height or size.height(),
            font_family=canvas.font_family or family,
            font_size=BASE_TEXT * canvas.unit,
        )

    def apply_style(self, style: MapStyle) -> None:
        """Lay a style over the edits. What it sets reaches single things too; everything
        else that was changed stays. Edits as a style left them, also after Undo, get the
        new style over what that one was laid over, so nothing of it stays."""
        bases = reversed(self._style_bases)
        base = next((b for b, after in bases if after == self._edits), self._edits)
        edits = base
        for target, own in style.edits.general().styles.items():
            edits = edits.without_properties(self._below(edits, target), set(own.set_properties()))
        edits = style.applied_to(edits, circular=self.source.is_circular)
        self._style_bases.append((base, edits))
        self.change(edits, _tr("Apply style {0}").format(style.name))

    # ------------------------------------------------------------ taking back

    def reset_selected(self) -> None:
        """Take back everything that was changed about what is selected. Own notes keep
        their place and text."""
        edits = self._edits
        if self._scope is Scope.CLASS:
            edits = edits.without_properties(
                {class_target(self.source.subject(self._selection[0]).category or "")},
                set(dataclasses.asdict(Style())),
            )
        elif self._scope is Scope.ROLE:
            edits = edits.without_properties(
                {role_target(self.source.subject(self._selection[0]).role)},
                set(dataclasses.asdict(Style())),
            )
        for group in self.selected_groups():
            note = edits.note(group)
            edits = edits.without_group(group)
            if note is not None:
                edits = edits.with_note(note)
        self.change(edits, _tr("Reset"))

    def reset_place(self) -> None:
        edits = self._edits
        for group in self._selection:
            if edits.note(group) is None:
                edits = edits.with_position(group, None)
        self.change(edits, _tr("Reset position"))

    def reset_all(self) -> None:
        self.change(NO_EDITS, _tr("Reset all"))


class _Change(QUndoCommand):
    def __init__(
        self, session: MapEditSession, before: MapEdits, after: MapEdits, text: str, merge: str
    ) -> None:
        super().__init__(text)
        self._session = session
        self._before = before
        self._after = after
        self._merge = merge

    def id(self) -> int:
        return 1 if self._merge else -1

    def mergeWith(self, other: QUndoCommand) -> bool:
        if not isinstance(other, _Change) or other._merge != self._merge:
            return False
        self._after = other._after
        self.setObsolete(self._before == self._after)
        return True

    def redo(self) -> None:
        self._session._set(self._after)

    def undo(self) -> None:
        self._session._set(self._before)


#: The kinds of things that can be shown or hidden as a whole.
SHOWN_ROLES = (
    MapRole.FEATURE,
    MapRole.ENZYME,
    MapRole.ORF,
    MapRole.PRIMER,
    MapRole.SCALE,
    MapRole.LEGEND,
    MapRole.TITLE,
)
_ROLES_AS_ONE = frozenset(role.value for role in SHOWN_ROLES)


def role_label(role: str) -> str:
    return {
        MapRole.FEATURE.value: _tr("Features"),
        MapRole.ENZYME.value: _tr("Enzymes"),
        MapRole.ORF.value: _tr("ORFs"),
        MapRole.PRIMER.value: _tr("Primers"),
        MapRole.SCALE.value: _tr("Scale"),
        MapRole.LEGEND.value: _tr("Legend"),
        MapRole.TITLE.value: _tr("Name and length"),
    }.get(role, role)


def _name(color: QColor | None) -> str | None:
    if color is None:
        return None
    return color.name(
        QColor.NameFormat.HexArgb if color.alpha() < 255 else QColor.NameFormat.HexRgb
    )


class MapSessions(QObject):
    """The sessions of files: one per record and kind of map. They belong to this
    object, not to the document, so that they outlive a file that is closed."""

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._sessions: weakref.WeakKeyDictionary[
            Document, dict[tuple[int, MapMode], MapEditSession]
        ] = weakref.WeakKeyDictionary()

    def get(
        self,
        document: Document,
        index: int,
        mode: MapMode,
        make_source: Callable[[], MapSource],
        edits: MapEdits = NO_EDITS,
    ) -> MapEditSession:
        """The session of a map, started with ``edits`` if there is none yet. An old one
        gets the map as it is now."""
        sessions = self._sessions.setdefault(document, {})
        session = sessions.get((index, mode))
        if session is None:
            session = sessions[index, mode] = MapEditSession(make_source(), edits, self)
        else:
            session.set_source(make_source())
        return session

    def unsaved(self, document: Document) -> list[MapEditSession]:
        """The sessions of a file with edits that are in no file."""
        return [s for s in self._sessions.get(document, {}).values() if s.is_modified]
