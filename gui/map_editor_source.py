"""The map that is edited: its drawing at any size, and what its elements stand for.

This is the only part of the editor that knows a record. It gives the groups of a
drawing names that last: ``feature:3`` is another feature once one before it is deleted,
``cut:EcoRI:396`` another base once one is inserted. So a feature goes by its type and
label, a cut site by its enzyme, a primer site by its primer, each with which of how
many of that name it is: ``feature:CDS:bla#1/1``, ``cut:EcoRI#2/3``. Edits use these
names. When there are suddenly two ``bla``, neither is the one that was edited, so an
edit is left out and named rather than given to the wrong thing.

The record is never changed. What is hidden is kept out of the layout, if the edits say
so, by drawing a copy of the record without it.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Sequence

from PySide6.QtCore import QCoreApplication, QSizeF
from PySide6.QtGui import QFont

from core.analysis import CutSite
from core.analysis.orf import Orf
from core.model import SequenceRecord
from gui.feature_style import HIDDEN_TYPES, FeatureClass, class_label, class_of, is_displayed
from gui.map_drawing import MapDrawing, MapRole
from gui.map_editor_apply import Resolver
from gui.map_editor_edits import BASE_TEXT, NOTE_PREFIX, Canvas, MapEdits, Subject
from gui.map_view import MapMode, map_drawing
from gui.primer_style import PrimerSite, primer_site_label


def _tr(text: str) -> str:
    return QCoreApplication.translate("MapEditor", text)


def _numbered(names: list[str]) -> list[str]:
    """``name#1/2`` and ``name#2/2`` for a name that occurs twice, ``#1/1`` for one that
    occurs once."""
    totals: dict[str, int] = {}
    for name in names:
        totals[name] = totals.get(name, 0) + 1
    seen: dict[str, int] = {}
    result = []
    for name in names:
        seen[name] = seen.get(name, 0) + 1
        result.append(f"{name}#{seen[name]}/{totals[name]}")
    return result


class MapSource:
    """One map of one record. Make a new one whenever the record or its analysis changes."""

    def __init__(
        self,
        record: SequenceRecord,
        mode: MapMode,
        font: QFont,
        cuts: Sequence[CutSite] = (),
        orfs: Sequence[Orf] = (),
        primer_sites: Sequence[PrimerSite] = (),
    ) -> None:
        self.record = record
        self.mode = mode
        self._font = QFont(font)
        self._cuts = tuple(cuts)
        self._orfs = tuple(orfs)
        self._primer_sites = tuple(primer_sites)
        self._layout_key: tuple | None = None
        self._layout: MapDrawing | None = None
        self._layout_edits: MapEdits | None = None
        self._subjects: dict[str, Subject] = {}
        self._name_things()

    @property
    def is_circular(self) -> bool:
        return self.mode is MapMode.CIRCULAR

    @property
    def title(self) -> str:
        return self.record.name

    # ------------------------------------------------------------------ names

    def _name_things(self) -> None:
        features = [
            (i, feature) for i, feature in enumerate(self.record.features) if is_displayed(feature)
        ]
        ids = _numbered([f"feature:{feature.type}:{feature.label}" for _, feature in features])
        self._feature_ids = {}
        for (index, feature), name in zip(features, ids, strict=True):
            self._feature_ids[index] = name
            label = f"{feature.label} ({feature.type})" if feature.label else feature.type
            self._add(name, MapRole.FEATURE, label, class_of(feature).value)

        self._cut_ids = _numbered([f"cut:{cut.enzyme.name}" for cut in self._cuts])
        counts: dict[str, int] = {}
        for cut in self._cuts:
            counts[cut.enzyme.name] = counts.get(cut.enzyme.name, 0) + 1
        for cut, name in zip(self._cuts, self._cut_ids, strict=True):
            enzyme = cut.enzyme.name
            self._add(
                name, MapRole.ENZYME, f"{enzyme} ({self._cut_base(cut)})", cuts=counts[enzyme]
            )

        self._primer_ids = _numbered(
            [f"primer:{primer_site_label(site)}" for site in self._primer_sites]
        )
        for site, name in zip(self._primer_sites, self._primer_ids, strict=True):
            self._add(name, MapRole.PRIMER, primer_site_label(site))
        self._orf_ids = _numbered([f"orf:{orf.location.to_insdc()}" for orf in self._orfs])
        for orf, name in zip(self._orfs, self._orf_ids, strict=True):
            self._add(name, MapRole.ORF, _tr("ORF {0}").format(orf.location.to_insdc()))

        self._add("backbone", MapRole.BACKBONE, _tr("Backbone"))
        self._add("ruler", MapRole.SCALE, _tr("Ruler"))
        self._add("title", MapRole.TITLE, _tr("Name"))
        self._add("length", MapRole.TITLE, _tr("Length"))
        for cls in FeatureClass:
            name = _tr("Legend: {0}").format(class_label(cls))
            self._add(f"legend:{cls.value}", MapRole.LEGEND, name, cls.value)

    def _add(
        self, group: str, role: MapRole, name: str, category: str | None = None, cuts: int = 0
    ) -> None:
        self._subjects[group] = Subject(group, role.value, name, category, cuts)

    def _cut_base(self, cut: CutSite) -> int:
        return cut.top or len(self.record)

    def subject(self, group: str) -> Subject:
        """What a group stands for; groups come from the drawings made here, or are the
        notes of the user."""
        subject = self._subjects.get(group)
        if subject is not None:
            return subject
        if group.startswith(NOTE_PREFIX):
            return Subject(group, MapRole.NOTE.value, _tr("Note"))
        if group.startswith("tick:"):
            name = _tr("Position {0}").format(group.removeprefix("tick:"))
            return Subject(group, MapRole.SCALE.value, name)
        return Subject(group, MapRole.BACKBONE.value, group)

    def subjects(self, role: MapRole) -> list[Subject]:
        return [subject for subject in self._subjects.values() if subject.role == role.value]

    def missing(self, edits: MapEdits) -> list[str]:
        """The names of the things edits are about that this map does not have."""
        return sorted(
            _name_of(group)
            for group in edits.groups()
            if group not in self._subjects and not group.startswith("tick:")
        )

    # ----------------------------------------------------------------- drawing

    def font(self, canvas: Canvas) -> QFont:
        """The font of the map; that of the direct export unless the canvas has one."""
        font = QFont(self._font)
        if canvas.font_family:
            font.setFamily(canvas.font_family)
        font.setPixelSize(BASE_TEXT)
        return font

    def drawing(self, edits: MapEdits) -> MapDrawing:
        """The map as the edits want it laid out, before anything else of them is applied."""
        if edits is self._layout_edits and self._layout is not None:
            return self._layout
        canvas = edits.canvas
        hidden: frozenset[str] = frozenset()
        if edits.tidy:
            resolver = Resolver(edits, self.subject)
            hidden = frozenset(
                group
                for group, subject in self._subjects.items()
                if subject.role in _LEAVES_ROOM and resolver.is_hidden(subject.role, group)
            )
        key = (canvas.width, canvas.height, canvas.font_family, canvas.font_size, hidden)
        if key != self._layout_key or self._layout is None:
            self._layout = self._lay_out(canvas, hidden)
            self._layout_key = key
        self._layout_edits = edits
        return self._layout

    def _lay_out(self, canvas: Canvas, hidden: frozenset[str]) -> MapDrawing:
        record = self.record
        out = [i for i, name in self._feature_ids.items() if name in hidden]
        if out:
            # A feature of a type that is not drawn; the others keep their places.
            features = list(record.features)
            (undrawn, *_) = HIDDEN_TYPES
            for index in out:
                features[index] = dataclasses.replace(features[index], type=undrawn)
            record = dataclasses.replace(record, features=tuple(features))
        cuts = [(c, n) for c, n in zip(self._cuts, self._cut_ids, strict=True) if n not in hidden]
        orfs = [(o, n) for o, n in zip(self._orfs, self._orf_ids, strict=True) if n not in hidden]
        sites = [
            (s, n)
            for s, n in zip(self._primer_sites, self._primer_ids, strict=True)
            if n not in hidden
        ]
        size = None
        if canvas.width is not None and canvas.height is not None:
            size = QSizeF(canvas.width, canvas.height) / canvas.unit
        drawing = map_drawing(
            record,
            self.mode,
            self.font(canvas),
            tuple(cut for cut, _ in cuts),
            tuple(orf for orf, _ in orfs),
            tuple(site for site, _ in sites),
            size=size,
            font_pixels=BASE_TEXT,
        )
        names = {f"feature:{index}": name for index, name in self._feature_ids.items()}
        names.update((f"orf:{i}", name) for i, (_, name) in enumerate(orfs))
        names.update((f"primer:{i}", name) for i, (_, name) in enumerate(sites))
        seen: dict[str, int] = {}
        for cut, name in cuts:
            group = f"cut:{cut.enzyme.name}:{self._cut_base(cut)}"
            seen[group] = seen.get(group, 0) + 1
            names[group if seen[group] == 1 else f"{group}:{seen[group]}"] = name
        elements = []
        for element in drawing.elements:
            name = names.get(element.group)
            if name is not None:
                key = name + element.key.removeprefix(element.group)
                element = dataclasses.replace(element, key=key, group=name)
            elements.append(element)
        return dataclasses.replace(drawing, elements=tuple(elements))


#: What takes room from others while it is drawn.
_LEAVES_ROOM = frozenset(
    role.value for role in (MapRole.FEATURE, MapRole.ENZYME, MapRole.PRIMER, MapRole.ORF)
)


def _name_of(group: str) -> str:
    """A lasting name as a person would read it."""
    kind, _, rest = group.partition(":")
    name = rest.rpartition("#")[0] or rest
    if kind == "feature":
        feature_type, _, label = name.partition(":")
        return f"{label} ({feature_type})" if label else feature_type
    return name or group
