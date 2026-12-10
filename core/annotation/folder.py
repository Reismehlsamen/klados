"""The folder that holds the user's own feature libraries, one JSON file each.

The folder is created when the first library is saved. Files that cannot be read are
reported, not dropped: a library that someone else edited by hand must not vanish
without a word.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

from core.annotation.library import FeatureLibrary, LibraryError, read_library, write_library

SUFFIX = ".json"

# Characters that Windows does not allow in file names, and control characters.
_UNSAFE = re.compile(r'[<>:"/\\|?*\x00-\x1f]')
# Names that Windows reserves for devices, with or without an extension.
_RESERVED = re.compile(r"^(con|prn|aux|nul|com[1-9]|lpt[1-9])(\..*)?$", re.IGNORECASE)


@dataclass(frozen=True, slots=True)
class StoredLibrary:
    path: Path
    library: FeatureLibrary


class LibraryFolder:
    def __init__(self, directory: Path | str) -> None:
        self.directory = Path(directory)

    def load(self) -> tuple[list[StoredLibrary], list[str]]:
        """All libraries in the folder, sorted by name, and what could not be read."""
        if not self.directory.is_dir():
            return [], []
        stored = []
        problems = []
        for path in sorted(self.directory.glob(f"*{SUFFIX}")):
            try:
                stored.append(StoredLibrary(path, read_library(path)))
            except LibraryError as exc:
                problems.append(str(exc))
        stored.sort(key=lambda item: item.library.name.casefold())
        return stored, problems

    def names(self) -> set[str]:
        """The names of the libraries in the folder, case-folded."""
        stored, _ = self.load()
        return {item.library.name.casefold() for item in stored}

    def create(self, library: FeatureLibrary) -> Path:
        """Save a new library under a file name derived from its name.

        Raises:
            LibraryError: if a library of that name exists already, or it cannot be
                written.
        """
        if library.name.casefold() in self.names():
            raise LibraryError(f"There is already a library called {library.name!r}.")
        path = self._free_path(library.name)
        self.save(path, library)
        return path

    def save(self, path: Path, library: FeatureLibrary) -> None:
        """Write a library back to its file. Raises ``LibraryError``."""
        try:
            self.directory.mkdir(parents=True, exist_ok=True)
        except OSError as exc:
            raise LibraryError(
                f"Cannot create the library folder {self.directory}: {exc.strerror or exc}."
            ) from exc
        write_library(library, path)

    def import_file(self, source: Path | str) -> StoredLibrary:
        """Copy a library file into the folder, for example one a colleague sent.

        Raises:
            LibraryError: if the file is not a library or one of that name exists.
        """
        library = read_library(source)
        return StoredLibrary(self.create(library), library)

    def _free_path(self, name: str) -> Path:
        stem = _UNSAFE.sub("_", name).strip(" .") or "library"
        if _RESERVED.match(stem):
            stem = f"_{stem}"
        stem = stem[:80]
        path = self.directory / f"{stem}{SUFFIX}"
        number = 2
        while path.exists():
            path = self.directory / f"{stem} ({number}){SUFFIX}"
            number += 1
        return path
