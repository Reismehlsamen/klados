"""The size ladders the user interface offers: those that come with the program and the
user's own.

Every change to the user's ladders is a plain method here and is written to disk at
once; the dialogs only collect input. The ladders live in one file in the per-user
application data folder, on Windows ``%APPDATA%\\Klados\\Ladders.json``.

A ladder is known by its name, so the user's ladders cannot take the name of one that
comes with the program.
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QCoreApplication, QObject, QStandardPaths, Signal

from core.analysis import Ladder, LadderError, read_ladders, standard_ladders, write_ladders


def default_ladder_path() -> Path:
    base = QStandardPaths.writableLocation(QStandardPaths.StandardLocation.AppDataLocation)
    return Path(base) / "Ladders.json"


def _tr(text: str) -> str:
    return QCoreApplication.translate("Ladders", text)


class Ladders(QObject):
    """The ladders that come with the program plus those in the user's file."""

    changed = Signal()

    def __init__(self, path: Path, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._path = path
        self._own: list[Ladder] | None = None
        self._problems: list[str] = []

    @property
    def path(self) -> Path:
        return self._path

    def set_path(self, path: Path) -> None:
        self._path = path
        self.reload()

    def reload(self) -> None:
        self._own = None
        self.changed.emit()

    def built_in(self) -> list[Ladder]:
        return list(standard_ladders())

    def own(self) -> list[Ladder]:
        if self._own is None:
            try:
                taken = {ladder.name.casefold() for ladder in standard_ladders()}
                self._own = [
                    ladder
                    for ladder in read_ladders(self._path)
                    if ladder.name.casefold() not in taken
                ]
                self._problems = []
            except LadderError as exc:
                self._own = []
                self._problems = [str(exc)]
        return list(self._own)

    def problems(self) -> list[str]:
        """Why the file of ladders could not be read, if it could not."""
        self.own()
        return list(self._problems)

    def all(self) -> list[Ladder]:
        """Every ladder on offer: the built-in ones first, then the user's by name."""
        return self.built_in() + self.own()

    def get(self, name: str | None) -> Ladder | None:
        """The ladder of that name, or ``None``."""
        if not name:
            return None
        return next((ladder for ladder in self.all() if ladder.name == name), None)

    def is_own(self, name: str) -> bool:
        return any(ladder.name == name for ladder in self.own())

    # -- changes, each written at once

    def save_ladder(self, ladder: Ladder, *, replacing: str | None = None) -> None:
        """Add a ladder, or replace the one called ``replacing``. Raises ``LadderError``."""
        own = self.own()
        names = [item.name for item in own]
        taken = [item.name for item in self.built_in()] + [n for n in names if n != replacing]
        if ladder.name.casefold() in {name.casefold() for name in taken}:
            raise LadderError(
                _tr("There is already a ladder called {0}.").format(repr(ladder.name))
            )
        if replacing is not None and replacing in names:
            own[names.index(replacing)] = ladder
        else:
            own.append(ladder)
        own.sort(key=lambda item: item.name.casefold())
        self._write(own)

    def delete_ladder(self, name: str) -> None:
        self._write([ladder for ladder in self.own() if ladder.name != name])

    def _write(self, ladders: list[Ladder]) -> None:
        write_ladders(ladders, self._path)
        self._own = list(ladders)
        self._problems = []
        self.changed.emit()
