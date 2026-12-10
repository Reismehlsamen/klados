"""The user's feature libraries, as the user interface works with them.

Every change to a library is a plain method here, like the actions of the main window;
the library dialogs only collect input and call these methods. Each change is written
to disk at once, so nothing is lost if the program is closed.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Iterable, Sequence
from pathlib import Path

from PySide6.QtCore import QFile, QObject, QStandardPaths, Signal

from core.annotation import (
    STANDARD_LIBRARY_NAME,
    FeatureLibrary,
    LibraryEntry,
    LibraryError,
    LibraryFolder,
    StoredLibrary,
    entries_from_records,
    read_library,
    standard_library,
    write_library,
)
from core.io import read_file


def default_library_directory() -> Path:
    """Where the libraries live: the per-user application data folder.

    On Windows that is ``%APPDATA%\\Klados\\Feature Libraries``.
    """
    base = QStandardPaths.writableLocation(QStandardPaths.StandardLocation.AppDataLocation)
    return Path(base) / "Feature Libraries"


def _move_to_trash(path: Path) -> bool:
    return QFile.moveToTrash(str(path))


class LibraryManager(QObject):
    """The standard library plus the libraries in the user's folder."""

    changed = Signal()

    def __init__(self, directory: Path, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self.folder = LibraryFolder(directory)
        self._stored: list[StoredLibrary] | None = None
        self._problems: list[str] = []

    @property
    def directory(self) -> Path:
        return self.folder.directory

    def set_directory(self, directory: Path) -> None:
        self.folder = LibraryFolder(directory)
        self.reload()

    # ------------------------------------------------------------------ reading

    def reload(self) -> None:
        self._stored, self._problems = self.folder.load()
        self.changed.emit()

    def user_libraries(self) -> list[StoredLibrary]:
        if self._stored is None:
            self._stored, self._problems = self.folder.load()
        return list(self._stored)

    def problems(self) -> list[str]:
        """Files in the folder that could not be read, fit to show to users."""
        self.user_libraries()
        return list(self._problems)

    def searchable(self) -> list[FeatureLibrary]:
        """Everything that can be searched: the standard library first."""
        return [standard_library(), *(item.library for item in self.user_libraries())]

    def library(self, path: Path) -> FeatureLibrary:
        for item in self.user_libraries():
            if item.path == path:
                return item.library
        raise LibraryError(f"There is no library in {path.name}.")

    # ------------------------------------------------------------------ libraries

    def create(self, name: str, description: str = "") -> StoredLibrary:
        """Make a new, empty library. Raises ``LibraryError``."""
        self._check_name(name)
        library = FeatureLibrary(name, (), description)
        path = self.folder.create(library)
        self.reload()
        return StoredLibrary(path, library)

    def rename(self, path: Path, name: str) -> None:
        """Give a library another name; its file keeps its name."""
        library = self.library(path)
        if name.strip().casefold() != library.name.casefold():
            self._check_name(name)
        self._save(path, dataclasses.replace(library, name=name))

    def delete(self, path: Path) -> None:
        """Move a library file to the recycle bin. Raises ``LibraryError``."""
        self.library(path)
        if not _move_to_trash(path):
            raise LibraryError(f"Could not move {path.name} to the recycle bin.")
        self.reload()

    def import_file(self, source: Path) -> StoredLibrary:
        """Copy a library file into the folder. Raises ``LibraryError``."""
        self._check_name(read_library(source).name)
        stored = self.folder.import_file(source)
        self.reload()
        return stored

    def export(self, path: Path | None, target: Path) -> None:
        """Write a library, or the standard library (``path`` ``None``), to a file."""
        library = standard_library() if path is None else self.library(path)
        write_library(library, target)

    # ------------------------------------------------------------------ entries

    def add_entries(self, path: Path, entries: Iterable[LibraryEntry]) -> tuple[int, int]:
        """Append entries; returns how many were added and how many were duplicates."""
        library, duplicates = self.library(path).with_entries(entries)
        added = len(library) - len(self.library(path))
        if added:
            self._save(path, library)
        return added, duplicates

    def entries_from_file(self, sequence_file: Path) -> tuple[list[LibraryEntry], list[str]]:
        """Candidate entries from a sequence file: its features, or its sequences.

        Raises:
            SequenceFileError: if the file cannot be read.
        """
        result = read_file(sequence_file)
        entries, messages = entries_from_records(result.records, sequence_file.name)
        return entries, [*result.warnings, *messages]

    def remove_entries(self, path: Path, rows: Sequence[int]) -> None:
        self._save(path, self.library(path).without(rows))

    def update_entry(self, path: Path, row: int, entry: LibraryEntry) -> None:
        self._save(path, self.library(path).with_entry(row, entry))

    # ------------------------------------------------------------------ helpers

    def _check_name(self, name: str) -> None:
        name = name.strip()
        if not name:
            raise LibraryError("Enter a name for the library.")
        taken = {item.library.name.casefold() for item in self.user_libraries()}
        taken.add(STANDARD_LIBRARY_NAME.casefold())
        if name.casefold() in taken:
            raise LibraryError(f"There is already a library called {name!r}.")

    def _save(self, path: Path, library: FeatureLibrary) -> None:
        self.folder.save(path, library)
        self.reload()
