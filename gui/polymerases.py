"""The polymerase profiles the user interface offers: those that come with the program and
the user's own.

Every change to the user's profiles is a plain method here and is written to disk at
once; the dialogs only collect input. The profiles live in one file in the per-user
application data folder, on Windows ``%APPDATA%\\Klados\\Polymerase Profiles.json``. A
profile is known by its name, so the user's profiles cannot take the name of one that
comes with the program. Which profile is in use is a setting (gui/settings.py).
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QCoreApplication, QObject, QStandardPaths, Signal

from core.analysis.polymerase import (
    STANDARD_PROFILE,
    PolymeraseProfile,
    ProfileError,
    built_in_profiles,
    read_profiles,
    write_profiles,
)


def default_profile_path() -> Path:
    base = QStandardPaths.writableLocation(QStandardPaths.StandardLocation.AppDataLocation)
    return Path(base) / "Polymerase Profiles.json"


def _tr(text: str) -> str:
    return QCoreApplication.translate("Polymerases", text)


class PolymeraseProfiles(QObject):
    """The profiles that come with the program plus those in the user's file."""

    changed = Signal()

    def __init__(self, path: Path, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._path = path
        self._own: list[PolymeraseProfile] | None = None
        self._problems: list[str] = []

    @property
    def path(self) -> Path:
        return self._path

    def set_path(self, path: Path) -> None:
        self._path = path
        self._own = None
        self.changed.emit()

    def built_in(self) -> list[PolymeraseProfile]:
        return list(built_in_profiles())

    def own(self) -> list[PolymeraseProfile]:
        if self._own is None:
            try:
                taken = {profile.name.casefold() for profile in built_in_profiles()}
                self._own = [p for p in read_profiles(self._path) if p.name.casefold() not in taken]
                self._problems = []
            except ProfileError as exc:
                self._own = []
                self._problems = [str(exc)]
        return list(self._own)

    def problems(self) -> list[str]:
        """Why the file of profiles could not be read, if it could not."""
        self.own()
        return list(self._problems)

    def all(self) -> list[PolymeraseProfile]:
        return self.built_in() + self.own()

    def get(self, name: str | None) -> PolymeraseProfile | None:
        return next((profile for profile in self.all() if profile.name == name), None)

    def get_or_standard(self, name: str | None) -> PolymeraseProfile:
        """The profile of that name, or the standard one if there is none."""
        found = self.get(name)
        return found if found is not None else self.built_in()[0]

    def is_own(self, name: str) -> bool:
        return any(profile.name == name for profile in self.own())

    # -- changes, each written at once

    def save_profile(self, profile: PolymeraseProfile, *, replacing: str | None = None) -> None:
        """Add a profile, or replace the one called ``replacing``. Raises ``ProfileError``."""
        own = self.own()
        names = [item.name for item in own]
        taken = [item.name for item in self.built_in()] + [n for n in names if n != replacing]
        if profile.name.casefold() in {name.casefold() for name in taken}:
            raise ProfileError(
                _tr("There is already a profile called {0}.").format(repr(profile.name))
            )
        if replacing is not None and replacing in names:
            own[names.index(replacing)] = profile
        else:
            own.append(profile)
        own.sort(key=lambda item: item.name.casefold())
        self._write(own)

    def delete_profile(self, name: str) -> None:
        self._write([profile for profile in self.own() if profile.name != name])

    def _write(self, profiles: list[PolymeraseProfile]) -> None:
        write_profiles(profiles, self._path)
        self._own = list(profiles)
        self._problems = []
        self.changed.emit()


__all__ = ["STANDARD_PROFILE", "PolymeraseProfiles", "default_profile_path"]
