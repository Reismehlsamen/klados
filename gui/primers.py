"""The lab's primer list, as the user interface keeps it.

The list is one FASTA file in the per-user application data folder, on Windows
``%APPDATA%\\Klados\\Primers.fasta`` (format in core/io/primers.py). Every change is a
plain method here and is written to disk at once; the dialogs only collect input.
Primers are known by their position in the list, because names may repeat.
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

from PySide6.QtCore import QObject, QStandardPaths, Signal

from core.io import SequenceFileError
from core.io.primers import read_primer_list, write_primer_list
from core.model import Primer


def default_primer_list_path() -> Path:
    base = QStandardPaths.writableLocation(QStandardPaths.StandardLocation.AppDataLocation)
    return Path(base) / "Primers.fasta"


class PrimerLibrary(QObject):
    """The primers of the user's list, read once and written on every change."""

    changed = Signal()

    def __init__(self, path: Path, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._path = path
        self._primers: list[Primer] | None = None
        self._problems: list[str] = []

    @property
    def path(self) -> Path:
        return self._path

    def set_path(self, path: Path) -> None:
        self._path = path
        self.reload()

    def reload(self) -> None:
        self._primers = None
        self.changed.emit()

    def primers(self) -> list[Primer]:
        if self._primers is None:
            try:
                result = read_primer_list(self._path)
                self._primers = list(result.primers)
                self._problems = list(result.warnings)
            except SequenceFileError as exc:
                self._primers = []
                self._problems = [str(exc)]
        return list(self._primers)

    def problems(self) -> list[str]:
        """What could not be read from the file."""
        self.primers()
        return list(self._problems)

    def add(self, primers: Sequence[Primer]) -> None:
        """Add primers at the end. Raises ``SequenceFileError`` if the file cannot be
        written; then nothing changes."""
        self._write([*self.primers(), *primers])

    def replace(self, index: int, primer: Primer) -> None:
        primers = self.primers()
        primers[index] = primer
        self._write(primers)

    def remove(self, indices: Sequence[int]) -> None:
        drop = set(indices)
        self._write([p for i, p in enumerate(self.primers()) if i not in drop])

    def _write(self, primers: list[Primer]) -> None:
        write_primer_list(self._path, primers)
        self._primers = primers
        self.changed.emit()
