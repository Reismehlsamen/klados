"""The files open in the main window, one tab each, and what each of them remembers.

Every open file has its own :class:`~gui.document.Document` with its own undo stack, and
remembers how it was last shown: the record picked in its list of records, what the user
said its records are (overruling the guess of ``core.analysis.classify``), the selection,
the first base at the top of the sequence view, the map mode, the analysis of the
record shown and the messages about it, with whether their window was open, its Sanger
reads and the alignments made while it was shown. Only one file is current at a time;
the main window has one set of views, one selection and one analysis, and fills them
from the file whose tab is chosen.

Rules:

- A file is open at most once. Opening it again finds its tab (:meth:`OpenFiles.find`,
  by the resolved path).
- The files are in the order of their tabs, which the user can drag
  (:meth:`OpenFiles.reorder`).
- Undo and redo act on the current file only: the undo stacks are in one ``QUndoGroup``
  whose active stack is that of the current file, none while no file is current.
- What a file remembers lasts until it is closed. Nothing of it is kept for the next
  session: the program starts with no file open.

The state is plain data here; when to keep and when to restore what the views show is
the main window's (``MainWindow.show_file``).
"""

from __future__ import annotations

import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING

from PySide6.QtCore import QObject, Signal
from PySide6.QtGui import QUndoGroup

from core.analysis import RecordKind
from core.analysis.record_analysis import RecordAnalysis
from core.io import ImportResult
from core.model import Location
from gui.document import Document
from gui.map_view import MapMode

if TYPE_CHECKING:
    from gui.alignment_history import SavedAlignment


@dataclass(eq=False)
class OpenFile:
    """One open file and how it was last shown. Compared by identity."""

    document: Document
    # How the file was read: returned again when the open file is asked for once more.
    result: ImportResult
    record_index: int = 0
    # What the user said a record is, by its position in the file; overrules the guess.
    kind_overrides: dict[int, RecordKind] = field(default_factory=dict)
    selected: Location | None = None
    selected_feature: int | None = None
    # The first base of the top row of the sequence view.
    top_base: int = 0
    # The map mode chosen; None until the file has been shown (then by its topology).
    map_mode: MapMode | None = None
    # What the tab shows: "map", "sequence" or "both" (``gui/document_header.py``).
    view: str = "both"
    # The tab of panel C shown for this file (``gui/tool_panel.py``).
    tool_tab: str = "features"
    # The analysis of the record shown, so that coming back needs no new search.
    analysis: RecordAnalysis | None = None
    # The messages last shown about this file (import warnings, for example), and
    # whether their window was open when the file was left.
    messages: tuple[str, ...] = ()
    messages_shown: bool = False  # closed until the user opens it
    # The alignments made while this file was shown, newest first
    # (``gui/alignment_history.py``).
    alignments: list[SavedAlignment] = field(default_factory=list)

    @property
    def path(self) -> Path:
        return self.document.path

    @property
    def is_modified(self) -> bool:
        return self.document.is_modified


class OpenFiles(QObject):
    """The open files in the order of their tabs, and which of them is current."""

    added = Signal(int)  # position of the new file
    removed = Signal(int)  # position the file had
    current_changed = Signal()
    # A name, a path or the unsaved state of some file changed: tab texts may be stale.
    changed = Signal()

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._files: list[OpenFile] = []
        self._current: OpenFile | None = None
        self.undo_group = QUndoGroup(self)

    @property
    def files(self) -> tuple[OpenFile, ...]:
        return tuple(self._files)

    @property
    def current(self) -> OpenFile | None:
        return self._current

    def __len__(self) -> int:
        return len(self._files)

    def index(self, file: OpenFile) -> int:
        return self._files.index(file)

    def find(self, path: Path) -> OpenFile | None:
        """The open file at ``path``, if there is one."""
        wanted = _key(path)
        return next((file for file in self._files if _key(file.path) == wanted), None)

    def unsaved(self) -> list[OpenFile]:
        return [file for file in self._files if file.is_modified]

    def add(self, result: ImportResult) -> OpenFile:
        """Open a file that has been read, as the last tab. It does not become current."""
        document = Document(result, self)
        file = OpenFile(document, result, messages=tuple(result.warnings))
        self._files.append(file)
        self.undo_group.addStack(document.undo_stack)
        document.modified_changed.connect(lambda _modified: self.changed.emit())
        self.added.emit(len(self._files) - 1)
        self.changed.emit()
        return file

    def remove(self, file: OpenFile) -> None:
        """Close a file without asking; if it was current, no file is current."""
        index = self._files.index(file)
        if file is self._current:
            self.set_current(None)
        del self._files[index]
        self.undo_group.removeStack(file.document.undo_stack)
        file.document.deleteLater()
        self.removed.emit(index)
        self.changed.emit()

    def reorder(self, files: list[OpenFile]) -> None:
        """Put the files in a new order, that of their tabs after one was dragged."""
        if sorted(map(id, files)) != sorted(map(id, self._files)):
            raise ValueError("a new order must hold the same files")
        if files != self._files:
            self._files = list(files)
            self.changed.emit()

    def set_current(self, file: OpenFile | None) -> None:
        if file is self._current:
            return
        self._current = file
        self.undo_group.setActiveStack(file.document.undo_stack if file else None)
        self.current_changed.emit()

    def names(self) -> list[str]:
        """What the tabs say: the file name, and the folder where two names are alike."""
        counts: dict[str, int] = {}
        for file in self._files:
            counts[file.path.name.casefold()] = counts.get(file.path.name.casefold(), 0) + 1
        names = []
        for file in self._files:
            name = file.path.name
            if counts[name.casefold()] > 1 and file.path.parent.name:
                name = f"{name} ({file.path.parent.name})"
            names.append(name)
        return names

    def notify_changed(self) -> None:
        """Say that a file was saved under another name or format."""
        self.changed.emit()


def _key(path: Path) -> str:
    """Paths compare as the file system does: resolved, and without case on Windows."""
    try:
        resolved = path.resolve()
    except OSError:
        resolved = path.absolute()
    return str(resolved).casefold() if sys.platform in ("win32", "darwin") else str(resolved)
