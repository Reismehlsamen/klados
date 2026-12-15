"""Files of the map editor: the edits of one map, and the styles for any map.

Edits are a UTF-8 JSON file with the suffix ``.kladosmap``, usually next to the picture::

    {"format": "klados-map-edits", "version": 1,
     "map": {"name": "pUC19", "length": 2686, "kind": "circular"},
     "edits": {...}}

They can be opened on another map as well; what it does not have is named by the editor
(``MapSource.missing``) and stays in the edits.

Styles are what edits say about any map (``MapEdits.general``), under a name. The user's
own are in one file in the per-user application data folder, on Windows
``%APPDATA%\\Klados\\Map Styles.json``; every change is written at once. Those that come
with the program are in here and cannot be replaced.

A style is shared as a file with the suffix ``.kladosstyle`` in the format of that file,
holding one style or several. Importing never replaces a style: one of the same name and
look is already there, one of the same name with another look comes in as "Name (2)".
"""

from __future__ import annotations

import contextlib
import dataclasses
import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from PySide6.QtCore import QCoreApplication, QObject, QStandardPaths, Signal

from core.io.formats import SequenceFileError
from core.io.writer import write_text_atomically
from gui.feature_style import FeatureClass
from gui.map_editor_edits import (
    Canvas,
    EditsError,
    MapEdits,
    Purpose,
    Style,
    canvas_purpose,
    class_target,
    edits_from_data,
    edits_to_data,
    purpose_canvas,
    role_target,
)
from gui.settings import map_style, save_map_style

EDITS_SUFFIX = ".kladosmap"
STYLE_SUFFIX = ".kladosstyle"
_EDITS_TAG = "klados-map-edits"
_STYLES_TAG = "klados-map-styles"
# The name before 04.12.2026 (the program was called Virga): files written then are still read.
_LEGACY_PREFIX = "virga-"
_VERSION = 1
_NAME_LENGTH = 80


def _tr(text: str) -> str:
    return QCoreApplication.translate("MapEditor", text)


# ------------------------------------------------------------ edits of a map


@dataclass(frozen=True, slots=True)
class EditsFile:
    """The edits in a file and the map they were made on."""

    edits: MapEdits
    name: str
    length: int
    circular: bool


def write_edits(path: Path, content: EditsFile) -> None:
    """Write edits to a file, replacing it. Raises :class:`EditsError`."""
    data = {
        "format": _EDITS_TAG,
        "version": _VERSION,
        "map": {
            "name": content.name,
            "length": content.length,
            "kind": "circular" if content.circular else "linear",
        },
        "edits": edits_to_data(content.edits),
    }
    _write(path, data)


def read_edits(path: Path) -> EditsFile:
    """Read a file of edits. Raises :class:`EditsError`."""
    data = _read(path, _EDITS_TAG, _tr("a file of map edits"))
    about = data.get("map")
    about = about if isinstance(about, dict) else {}
    length = about.get("length")
    return EditsFile(
        edits_from_data(data.get("edits")),
        str(about.get("name", "")),
        length if isinstance(length, int) else 0,
        about.get("kind") != "linear",
    )


def _write(path: Path, data: dict[str, Any]) -> None:
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        text = json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False)
        write_text_atomically(path, text + "\n")
    except (OSError, ValueError, SequenceFileError) as exc:
        raise EditsError(str(exc)) from exc


def _read(path: Path, tag: str, what: str) -> dict[str, Any]:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except OSError as exc:
        raise EditsError(str(exc)) from exc
    except ValueError as exc:
        raise EditsError(_tr("{0} is not {1}.").format(path.name, what)) from exc
    if not isinstance(data, dict) or data.get("format") not in (
        tag,
        _LEGACY_PREFIX + tag.removeprefix("klados-"),
    ):
        raise EditsError(_tr("{0} is not {1}.").format(path.name, what))
    version = data.get("version")
    if not isinstance(version, int) or version > _VERSION:
        raise EditsError(_tr("{0} was written by a newer version.").format(path.name))
    return data


# ------------------------------------------------------------ styles for maps


@dataclass(frozen=True, slots=True)
class MapStyle:
    """A named look. ``with_canvas`` says whether it also sets the picture as a whole:
    size, font, background and resolution, which enzymes are shown and whether what is
    shown takes the room of what is hidden. ``description`` is for those that come with
    the program."""

    name: str
    edits: MapEdits
    with_canvas: bool = True
    description: str = ""

    def applied_to(self, edits: MapEdits, *, circular: bool) -> MapEdits:
        """Edits with this style; what was changed about single things stays."""
        result = edits.with_general(self.edits)
        if not self.with_canvas:
            return dataclasses.replace(
                result, canvas=edits.canvas, tidy=edits.tidy, max_cuts=edits.max_cuts
            )
        # A style without a font of its own keeps the one chosen; a size that belongs to a
        # purpose is the one for this kind of map.
        canvas = result.canvas
        if not canvas.font_family:
            canvas = dataclasses.replace(canvas, font_family=edits.canvas.font_family)
        purpose = canvas_purpose(canvas, circular=not circular)
        if purpose is not None:
            canvas = purpose_canvas(purpose, circular=circular, font_family=canvas.font_family)
        return dataclasses.replace(result, canvas=canvas)


# Neighbouring classes on a typical plasmid are kept apart in lightness.
_GRAYS = {
    FeatureClass.CODING: "#4d4d4d",
    FeatureClass.GENE: "#b3b3b3",
    FeatureClass.REGULATORY: "#d9d9d9",
    FeatureClass.TERMINATOR: "#1a1a1a",
    FeatureClass.ORIGIN: "#808080",
    FeatureClass.PRIMER: "#f2f2f2",
    FeatureClass.REPEAT: "#c6c6c6",
    FeatureClass.RNA: "#666666",
    FeatureClass.OTHER: "#999999",
}


_INK = "#0b0b0b"


def _hidden(*roles: str) -> dict[str, Style]:
    return {role_target(role): Style(hidden=True) for role in roles}


def _picture(purpose: Purpose) -> Canvas:
    # Made for a circular map; ``MapStyle.applied_to`` takes the size for a linear one.
    return purpose_canvas(purpose, circular=True)


def built_in_styles() -> list[MapStyle]:
    """The styles that come with the program. They only hide, never show again what
    was hidden: that stays a choice of the user."""
    bold_dark = {
        role_target("feature"): Style(bold=True, leader=_INK),
        role_target("enzyme"): Style(text_color=_INK),
        role_target("title"): Style(bold=True),
    }
    return [
        MapStyle(
            _tr("Publication"),
            MapEdits(
                styles=_hidden("primer", "orf"), canvas=_picture(Purpose.ONE_COLUMN), max_cuts=1
            ),
            description=_tr(
                "For a figure in a journal: one column wide, unique cutters only, "
                "without primers and ORFs."
            ),
        ),
        MapStyle(
            _tr("Slide"),
            MapEdits(
                styles=bold_dark
                | {role_target("backbone"): Style(line_width=3.0)}
                | _hidden("scale", "primer", "orf"),
                canvas=_picture(Purpose.SLIDE),
                max_cuts=1,
            ),
            description=_tr(
                "For a talk: the size of a slide, transparent, bold names, unique cutters "
                "only, without scale, primers and ORFs."
            ),
        ),
        MapStyle(
            _tr("Poster"),
            MapEdits(
                styles=bold_dark
                | {
                    role_target("backbone"): Style(line=_INK, line_width=4.0),
                    role_target("scale"): Style(line=_INK, text_color=_INK),
                }
                | _hidden("orf"),
                canvas=_picture(Purpose.POSTER),
                max_cuts=1,
            ),
            description=_tr(
                "For a poster: large, bold names and strong dark lines, unique cutters only."
            ),
        ),
        MapStyle(
            _tr("Grayscale"),
            MapEdits(
                styles={class_target(cls.value): Style(fill=gray) for cls, gray in _GRAYS.items()}
                | {role_target("feature"): Style(line="#333333", line_width=1.0)}
            ),
            with_canvas=False,
            description=_tr(
                "For printing in black and white: each class of features in its own gray. "
                "Size and what is shown stay as they are."
            ),
        ),
        MapStyle(
            _tr("Overview"),
            MapEdits(styles=_hidden("enzyme", "primer", "orf")),
            with_canvas=False,
            description=_tr(
                "Only the features: hides enzymes, primers and ORFs. The size stays as it is."
            ),
        ),
        MapStyle(
            _tr("Cloning"),
            MapEdits(
                styles={role_target("enzyme"): Style(bold=True, text_color=_INK)} | _hidden("orf"),
                max_cuts=1,
            ),
            description=_tr(
                "For planning a cloning: unique cutters in bold, primers stay, the size as "
                "exported."
            ),
        ),
    ]


def default_styles_path() -> Path:
    base = QStandardPaths.writableLocation(QStandardPaths.StandardLocation.AppDataLocation)
    return Path(base) / "Map Styles.json"


class MapStyles(QObject):
    """The styles that come with the program plus those in the user's file."""

    changed = Signal()

    def __init__(self, path: Path, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._path = path
        self._own: list[MapStyle] | None = None
        self._problem = ""

    @property
    def path(self) -> Path:
        return self._path

    def set_path(self, path: Path) -> None:
        self._path = path
        self._own = None
        self.changed.emit()

    def built_in(self) -> list[MapStyle]:
        return built_in_styles()

    def own(self) -> list[MapStyle]:
        if self._own is None:
            self._problem = ""
            try:
                self._own = self._without_clashes(
                    _read_styles(self._path) if self._path.exists() else []
                )
            except EditsError as exc:
                self._own, self._problem = [], str(exc)
        return list(self._own)

    def reload(self) -> None:
        """Read the file again, for what was changed outside the program."""
        self._own = None
        self.changed.emit()

    def _without_clashes(self, styles: list[MapStyle]) -> list[MapStyle]:
        """Own styles with a name that came with the program later (or in another
        language) get the next free number, also as the style for new maps; else they could
        not be told apart. The numbers are written back at once, so that they stay when the
        language changes and the style for new maps moves only once."""
        built_in = {style.name.casefold() for style in self.built_in()}
        taken = {style.name.casefold(): style for style in self.built_in() + styles}
        result = []
        for style in styles:
            if style.name.casefold() in built_in:
                name = _free_name(style.name, taken)
                taken[name.casefold()] = style
                if map_style() == style.name:
                    save_map_style(name)
                style = dataclasses.replace(style, name=name)
            result.append(style)
        if result == styles:
            return styles
        result.sort(key=lambda style: style.name.casefold())
        # Not written (a file that cannot be changed), the same numbers come again at the
        # next start, as long as the language stays.
        with contextlib.suppress(EditsError):
            _write(self._path, _styles_data(result))
        return result

    def problem(self) -> str:
        """Why the file of styles could not be read, if it could not."""
        self.own()
        return self._problem

    def all(self) -> list[MapStyle]:
        return self.built_in() + self.own()

    def get(self, name: str) -> MapStyle | None:
        return next((style for style in self.all() if style.name == name), None)

    def is_own(self, name: str) -> bool:
        return any(style.name == name for style in self.own())

    # -- changes, each written at once

    def save(self, style: MapStyle) -> None:
        """Add a style, or replace the user's own of that name. Raises ``EditsError``."""
        name = self._new_name(style.name)
        own = [s for s in self.own() if s.name.casefold() != name.casefold()]
        own.append(MapStyle(name, style.edits.general(), style.with_canvas))
        self._write(own)

    def rename(self, old: str, new: str) -> str:
        """Give one of the user's styles another name, also as the style for new maps.
        Raises ``EditsError``; returns the new name."""
        new = self._new_name(new)
        own = self.own()
        if not self.is_own(old):
            raise EditsError(_tr("There is no style called {0}.").format(repr(old)))
        if any(s.name.casefold() == new.casefold() and s.name != old for s in own):
            raise EditsError(_tr("There is already a style called {0}.").format(repr(new)))
        self._write([dataclasses.replace(s, name=new) if s.name == old else s for s in own])
        if map_style() == old:
            save_map_style(new)
        return new

    def delete(self, name: str) -> None:
        self._write([style for style in self.own() if style.name != name])
        if map_style() == name:
            save_map_style("")

    def export(self, name: str, path: Path) -> None:
        """Write one style to a file of its own, to give it to someone. Raises
        ``EditsError``."""
        style = self.get(name)
        if style is None:
            raise EditsError(_tr("There is no style called {0}.").format(repr(name)))
        _write(path, _styles_data([style]))

    def import_file(self, path: Path) -> tuple[list[str], list[str]]:
        """Add the styles in a shared file, never replacing one: the names of those added
        and of those that were already there. Raises ``EditsError``."""
        incoming = _read_styles(path)
        own = self.own()
        if self._problem:
            raise EditsError(self._problem)
        taken = {style.name.casefold(): style for style in self.all()}
        added: list[str] = []
        present: list[str] = []
        for style in incoming:
            # A name from someone else's file goes into menus: one line, not too long.
            name = " ".join(style.name.split())[:_NAME_LENGTH].strip() or _tr("Imported style")
            # The same look under this name or a numbered one is there already.
            copy = re.compile(re.escape(name.casefold()) + r"(?: \(\d+\))?")
            same = next(
                (
                    other
                    for key, other in taken.items()
                    if copy.fullmatch(key)
                    and (other.edits, other.with_canvas) == (style.edits, style.with_canvas)
                ),
                None,
            )
            if same is not None:
                present.append(same.name)
                continue
            style = MapStyle(_free_name(name, taken), style.edits, style.with_canvas)
            taken[style.name.casefold()] = style
            own.append(style)
            added.append(style.name)
        if added:
            self._write(own)
        return added, present

    def _new_name(self, name: str) -> str:
        name = name.strip()
        if not name:
            raise EditsError(_tr("A style needs a name."))
        if name.casefold() in {s.name.casefold() for s in self.built_in()}:
            raise EditsError(_tr("There is already a style called {0}.").format(repr(name)))
        return name

    def _write(self, styles: list[MapStyle]) -> None:
        if self._problem:
            # Writing now would lose whatever is in a file that could not be read.
            raise EditsError(self._problem)
        styles = sorted(styles, key=lambda style: style.name.casefold())
        _write(self._path, _styles_data(styles))
        self._own = styles
        self.changed.emit()


def _free_name(name: str, taken: dict[str, MapStyle]) -> str:
    """The name, or the first of "name (2)", "name (3)", ... that is not taken."""
    free, number = name, 2
    while free.casefold() in taken:
        free, number = f"{name} ({number})", number + 1
    return free


def _styles_data(styles: list[MapStyle]) -> dict[str, Any]:
    return {
        "format": _STYLES_TAG,
        "version": _VERSION,
        "styles": [
            {
                "name": style.name,
                "with_canvas": style.with_canvas,
                "edits": edits_to_data(style.edits),
            }
            for style in styles
        ],
    }


def _read_styles(path: Path) -> list[MapStyle]:
    data = _read(path, _STYLES_TAG, _tr("a file of map styles"))
    entries = data.get("styles")
    if not isinstance(entries, list):
        raise EditsError(_tr("{0} is not {1}.").format(path.name, _tr("a file of map styles")))
    styles = []
    for entry in entries:
        if not isinstance(entry, dict):
            raise EditsError(_tr("{0} is damaged.").format(path.name))
        edits = edits_from_data(entry.get("edits")).general()
        if not entry.get("with_canvas", True):
            edits = dataclasses.replace(edits, canvas=Canvas())
        styles.append(
            MapStyle(str(entry.get("name", "")), edits, bool(entry.get("with_canvas", True)))
        )
    return styles
