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
"""

from __future__ import annotations

import dataclasses
import json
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
    Style,
    canvas_purpose,
    class_target,
    edits_from_data,
    edits_to_data,
    purpose_canvas,
    role_target,
)

EDITS_SUFFIX = ".kladosmap"
_EDITS_TAG = "klados-map-edits"
_STYLES_TAG = "klados-map-styles"
# The name before 04.12.2026 (the program was called Virga): files written then are still read.
_LEGACY_PREFIX = "virga-"
_VERSION = 1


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
    """A named look. ``with_canvas`` says whether it also sets size, font, background
    and resolution of the picture."""

    name: str
    edits: MapEdits
    with_canvas: bool = True

    def applied_to(self, edits: MapEdits, *, circular: bool) -> MapEdits:
        """Edits with this style; what was changed about single things stays."""
        result = edits.with_general(self.edits)
        if not self.with_canvas:
            return dataclasses.replace(result, canvas=edits.canvas)
        # A size that belongs to a purpose is the one for this kind of map.
        canvas = result.canvas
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


def built_in_styles() -> list[MapStyle]:
    return [
        MapStyle(
            _tr("Grayscale"),
            MapEdits(
                styles={class_target(cls.value): Style(fill=gray) for cls, gray in _GRAYS.items()}
                | {role_target("feature"): Style(line="#333333", line_width=1.0)}
            ),
            with_canvas=False,
        ),
        MapStyle(
            _tr("Poster"),
            MapEdits(
                styles={
                    role_target("feature"): Style(bold=True, leader="#0b0b0b"),
                    role_target("enzyme"): Style(text_color="#0b0b0b"),
                    role_target("backbone"): Style(line="#0b0b0b", line_width=4.0),
                    role_target("scale"): Style(line="#0b0b0b", text_color="#0b0b0b"),
                    role_target("title"): Style(bold=True),
                }
            ),
            with_canvas=False,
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
                self._own = _read_styles(self._path) if self._path.exists() else []
            except EditsError as exc:
                self._own, self._problem = [], str(exc)
        return list(self._own)

    def problem(self) -> str:
        """Why the file of styles could not be read, if it could not."""
        self.own()
        return self._problem

    def all(self) -> list[MapStyle]:
        return self.built_in() + self.own()

    def get(self, name: str) -> MapStyle | None:
        return next((style for style in self.all() if style.name == name), None)

    # -- changes, each written at once

    def save(self, style: MapStyle) -> None:
        """Add a style, or replace the user's own of that name. Raises ``EditsError``."""
        name = style.name.strip()
        if not name:
            raise EditsError(_tr("A style needs a name."))
        if name.casefold() in {s.name.casefold() for s in self.built_in()}:
            raise EditsError(_tr("There is already a style called {0}.").format(repr(name)))
        own = [s for s in self.own() if s.name.casefold() != name.casefold()]
        own.append(MapStyle(name, style.edits.general(), style.with_canvas))
        self._write(own)

    def delete(self, name: str) -> None:
        self._write([style for style in self.own() if style.name != name])

    def _write(self, styles: list[MapStyle]) -> None:
        if self._problem:
            # Writing now would lose whatever is in a file that could not be read.
            raise EditsError(self._problem)
        styles = sorted(styles, key=lambda style: style.name.casefold())
        _write(
            self._path,
            {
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
            },
        )
        self._own = styles
        self.changed.emit()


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
