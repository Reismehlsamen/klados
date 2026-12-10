"""Taking over what the program saved under its former name.

Until 04.12.2026 the program was called Virga, so its settings and the user's own data
(feature libraries, enzyme sets, markers, primers, polymerase profiles, map styles) lie in
folders of that name, on Windows ``%APPDATA%\\Virga``. On the first start under the new name
they are copied to the folders of the new one.

Copied, not moved: an older version that is still installed keeps working. Items that are
there already are never overwritten, and a marker file in the new folder makes sure it
happens once, so that something the user deletes later does not come back. Whatever cannot
be copied is reported; nothing here stops the program from starting.
"""

from __future__ import annotations

import shutil
from dataclasses import dataclass
from pathlib import Path

from PySide6.QtCore import QSettings, QStandardPaths

from gui.appinfo import APP_NAME

LEGACY_NAME = "Virga"
MARKER = ".taken-over-from-virga"


@dataclass(frozen=True, slots=True)
class Migration:
    """What a take-over did: the items copied and the ones that failed, with the reason."""

    copied: tuple[str, ...] = ()
    failed: tuple[tuple[str, str], ...] = ()


def migrate(old_folder: Path, new_folder: Path, *, old_ini: Path, new_ini: Path) -> Migration:
    """Copy the data folder and the INI file of the old name to those of the new one.

    ``old_ini`` may lie inside ``old_folder`` (Windows) or elsewhere (the configuration folder
    of other systems); it is copied to ``new_ini`` and never under its old name.
    """
    if (new_folder / MARKER).exists():
        return Migration()
    has_folder, has_ini = old_folder.is_dir(), old_ini.is_file()
    if not has_folder and not has_ini:
        return Migration()

    copied: list[str] = []
    failed: list[tuple[str, str]] = []

    def attempt(name: str, action) -> None:
        try:
            if action():
                copied.append(name)
        except OSError as error:
            failed.append((name, str(error)))

    try:
        new_folder.mkdir(parents=True, exist_ok=True)
    except OSError as error:
        return Migration(failed=((str(new_folder), str(error)),))
    if has_folder:
        for item in sorted(old_folder.iterdir()):
            if item == old_ini:
                continue
            attempt(item.name, lambda item=item: _copy_missing(item, new_folder / item.name))
    if has_ini:
        attempt(new_ini.name, lambda: _copy_missing(old_ini, new_ini))
    try:
        (new_folder / MARKER).write_text(
            f"Copied from the folder of {LEGACY_NAME}, the former name of {APP_NAME}.\n",
            encoding="utf-8",
        )
    except OSError as error:
        failed.append((MARKER, str(error)))
    return Migration(tuple(copied), tuple(failed))


def _copy_missing(source: Path, target: Path) -> bool:
    """Copy a file, or a folder with what is in it, leaving what exists. Whether anything
    was copied."""
    if source.is_dir():
        existed, before = target.exists(), _count(target)
        shutil.copytree(source, target, dirs_exist_ok=True, copy_function=_copy_file_if_missing)
        return not existed or _count(target) > before
    if target.exists():
        return False
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, target)
    return True


def _copy_file_if_missing(source: str, target: str) -> None:
    if not Path(target).exists():
        shutil.copy2(source, target)


def _count(folder: Path) -> int:
    return sum(1 for _ in folder.rglob("*")) if folder.is_dir() else 0


def take_over_old_data() -> Migration:
    """Run the take-over for this system's folders. Call it after the application name is
    set and before any setting is read."""
    data = Path(QStandardPaths.writableLocation(QStandardPaths.StandardLocation.AppDataLocation))
    if data.name != APP_NAME:  # an organisation folder or a test location: not ours to guess
        return Migration()
    current = QSettings(QSettings.Format.IniFormat, QSettings.Scope.UserScope, APP_NAME, APP_NAME)
    legacy = QSettings(
        QSettings.Format.IniFormat, QSettings.Scope.UserScope, LEGACY_NAME, LEGACY_NAME
    )
    new_ini, old_ini = Path(current.fileName()), Path(legacy.fileName())
    del current, legacy
    return migrate(data.with_name(LEGACY_NAME), data, old_ini=old_ini, new_ini=new_ini)


def failure_text(migration: Migration) -> str:
    """The failed items, one per line, for a message to the user."""
    return "\n".join(f"{name}: {reason}" for name, reason in migration.failed)
