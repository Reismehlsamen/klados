"""Which enzymes the user interface works with: the built-in selections and the user's sets.

Every change to the user's sets is a plain method here and is written to disk at once;
the dialogs only collect input. The sets live in one file in the per-user application
data folder, on Windows ``%APPDATA%\\Klados\\Enzyme Sets.json``.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

from PySide6.QtCore import QCoreApplication, QObject, QStandardPaths, Signal

from core.analysis import (
    CutFilter,
    Enzyme,
    EnzymeSet,
    EnzymeSetError,
    read_enzyme_sets,
    rebase_enzymes,
    resolve_set,
    select_enzymes,
    write_enzyme_sets,
)


def default_enzyme_set_path() -> Path:
    base = QStandardPaths.writableLocation(QStandardPaths.StandardLocation.AppDataLocation)
    return Path(base) / "Enzyme Sets.json"


def _tr(text: str) -> str:
    return QCoreApplication.translate("EnzymeSets", text)


def cut_filter_label(cut_filter: CutFilter) -> str:
    """What the enzyme table offers a filter as."""
    return {
        CutFilter.UNIQUE: _tr("Unique cutters"),
        CutFilter.UP_TO_TWO: _tr("1-2 cuts"),
        CutFilter.UP_TO_THREE: _tr("1-3 cuts"),
        CutFilter.ALL: _tr("All that cut"),
        CutFilter.NONE: _tr("Non-cutters"),
    }[cut_filter]


@dataclass(frozen=True, slots=True)
class Choice:
    """One entry of the set chooser: a built-in selection or a set of the user."""

    key: str
    label: str
    built_in: bool
    description: str = ""


# Isoschizomers are named as New England Biolabs sells them, unless the user says otherwise.
DEFAULT_NAME_SUPPLIER = "N"
PROTOTYPE_NAMES = ""  # name them by the REBASE prototype instead

# Built-in selections: rules over the REBASE data, never lists of names. The last part
# takes the supplier whose names are preferred.
_BUILT_IN: dict[str, tuple[Callable[[], str], Callable[[], str], Callable[[str], list[Enzyme]]]] = {
    "builtin:six": (
        lambda: _tr("Commercial, 6+"),
        lambda: _tr(
            "Enzymes that can be bought and recognise at least six specific bases; "
            "one name per site and cut"
        ),
        lambda supplier: select_enzymes(
            rebase_enzymes().enzymes, min_specific_bases=6, preferred_supplier=supplier
        ),
    ),
    "builtin:commercial": (
        lambda: _tr("Commercial, all"),
        lambda: _tr("All enzymes that can be bought; one name per site and cut"),
        lambda supplier: select_enzymes(rebase_enzymes().enzymes, preferred_supplier=supplier),
    ),
    "builtin:all": (
        lambda: _tr("All in REBASE"),
        lambda: _tr("Every enzyme in REBASE with known cut positions, including isoschizomers"),
        lambda supplier: select_enzymes(
            rebase_enzymes().enzymes, commercial_only=False, one_name_per_site=False
        ),
    ),
}
DEFAULT_CHOICE = "builtin:six"


class EnzymeSets(QObject):
    """The built-in selections plus the sets in the user's file."""

    changed = Signal()

    def __init__(self, path: Path, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._path = path
        self._sets: list[EnzymeSet] | None = None
        self._problems: list[str] = []
        self._name_supplier = DEFAULT_NAME_SUPPLIER

    @property
    def path(self) -> Path:
        return self._path

    @property
    def name_supplier(self) -> str:
        """REBASE code of the supplier whose names isoschizomers get, or ``PROTOTYPE_NAMES``."""
        return self._name_supplier

    def set_name_supplier(self, code: str) -> None:
        """Name isoschizomers in the built-in selections as this supplier sells them.

        An unknown code means the prototype names.
        """
        code = code if code in rebase_enzymes().suppliers else PROTOTYPE_NAMES
        if code != self._name_supplier:
            self._name_supplier = code
            self.changed.emit()

    def set_path(self, path: Path) -> None:
        self._path = path
        self.reload()

    def reload(self) -> None:
        self._sets = None
        self.changed.emit()

    def user_sets(self) -> list[EnzymeSet]:
        if self._sets is None:
            try:
                self._sets = read_enzyme_sets(self._path)
                self._problems = []
            except EnzymeSetError as exc:
                self._sets = []
                self._problems = [str(exc)]
        return list(self._sets)

    def problems(self) -> list[str]:
        """Why the file of sets could not be read, if it could not."""
        self.user_sets()
        return list(self._problems)

    def choices(self) -> list[Choice]:
        built_in = [
            Choice(key, label(), True, description())
            for key, (label, description, _) in _BUILT_IN.items()
        ]
        own = [Choice(f"set:{s.name}", s.name, False) for s in self.user_sets()]
        return built_in + own

    def enzymes(self, key: str) -> tuple[list[Enzyme], list[str]]:
        """The enzymes of a choice and the names in it that the data do not know.

        An unknown key gives the default selection.
        """
        if key in _BUILT_IN:
            return _BUILT_IN[key][2](self._name_supplier), []
        if key.startswith("set:"):
            for enzyme_set in self.user_sets():
                if enzyme_set.name == key[4:]:
                    return resolve_set(enzyme_set, rebase_enzymes())
        return _BUILT_IN[DEFAULT_CHOICE][2](self._name_supplier), []

    # -- changes, each written at once

    def save_set(self, enzyme_set: EnzymeSet, *, replacing: str | None = None) -> None:
        """Add a set, or replace the set called ``replacing``. Raises ``EnzymeSetError``."""
        sets = self.user_sets()
        names = [s.name for s in sets]
        clash = [n for n in names if n.casefold() == enzyme_set.name.casefold() and n != replacing]
        if clash:
            raise EnzymeSetError(
                _tr("There is already a set called {0}.").format(repr(enzyme_set.name))
            )
        if replacing is not None and replacing in names:
            sets[names.index(replacing)] = enzyme_set
        else:
            sets.append(enzyme_set)
        sets.sort(key=lambda s: s.name.casefold())
        self._write(sets)

    def delete_set(self, name: str) -> None:
        self._write([s for s in self.user_sets() if s.name != name])

    def _write(self, sets: list[EnzymeSet]) -> None:
        write_enzyme_sets(sets, self._path)
        self._sets = list(sets)
        self._problems = []
        self.changed.emit()
