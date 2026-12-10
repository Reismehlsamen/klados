"""The alignments made for a file, listed under its tab to be opened again.

Sanger reads and pairwise alignments are made in tabs of their own, each on the file it
was opened from (its source); multiple alignments in one tab, which shows one alignment
at a time and follows the file it was last opened from. So that an alignment made for a
plasmid is not lost once its tab is closed or the next one is made, it is noted in that
file (``OpenFile.alignments``): the source of the tab when the alignment was made. It is
listed in panel C beside map and sequence; opening an entry shows it in a new tab, or in
the multiple alignment tab, again. Nothing is written to the file itself; the list is
kept in a file beside it.

Rules:

- Sanger reads: adding or removing reads changes the entry that held the reads before;
  adding reads when there were none (in a new tab) makes a new entry.
- Pairwise: every alignment is an entry; aligning the same two sequences again replaces
  their entry.
- Multiple: every run of MAFFT and every alignment opened from a file is an entry; edits
  by hand (and undoing them) change the entry they were made in, wherever it is listed.
- Opening an entry makes no new entry (:meth:`AlignmentHistory.restoring`).
- Without such a file (a tab opened from the start page, or whose file was closed),
  nothing is noted.
- Every change of a file's list is kept beside the file (``core/align/companion.py``):
  :attr:`AlignmentHistory.stored_changed` names the file, the main window writes it with
  :meth:`AlignmentHistory.store`; opening the file puts the list back
  (:meth:`AlignmentHistory.load`).
"""

from __future__ import annotations

from collections.abc import Callable, Iterator
from contextlib import contextmanager
from dataclasses import dataclass, field
from enum import Enum

from PySide6.QtCore import QCoreApplication, QDateTime, QLocale, QObject, Qt, Signal
from PySide6.QtWidgets import QTableWidget, QTableWidgetItem, QWidget

from core.align import (
    MultipleAlignment,
    PairwiseRun,
    StoredAlignment,
    read_companion,
    write_companion,
)
from core.model import Trace
from gui.multiple import MultipleSession
from gui.open_files import OpenFile, OpenFiles
from gui.pairwise import PairwiseSession
from gui.sequencing import SequencingReads
from gui.table_style import size_columns, style_table


class AlignmentKind(Enum):
    SEQUENCING = "sequencing"
    PAIRWISE = "pairwise"
    MULTIPLE = "multiple"


def _tr(text: str) -> str:
    return QCoreApplication.translate("AlignmentHistory", text)


@dataclass(eq=False)
class SavedAlignment:
    """One alignment as it was last shown. Compared by identity."""

    kind: AlignmentKind
    content: tuple[Trace, ...] | PairwiseRun | MultipleAlignment
    # The multiple alignment the hand edits started from, so that undoing them finds the
    # entry again; otherwise the content itself.
    origin: object = None
    made: QDateTime = field(default_factory=QDateTime.currentDateTime)

    def kind_text(self) -> str:
        return {
            AlignmentKind.SEQUENCING: _tr("Sanger reads"),
            AlignmentKind.PAIRWISE: _tr("Pairwise"),
            AlignmentKind.MULTIPLE: _tr("Multiple"),
        }[self.kind]

    def names(self) -> tuple[str, ...]:
        content = self.content
        if isinstance(content, PairwiseRun):
            return (content.first.name, content.second.name)
        if isinstance(content, MultipleAlignment):
            return content.names
        return tuple(read.name for read in content)

    def title(self) -> str:
        """The names of the sequences aligned, a long list cut short."""
        names = self.names()
        separator = " / " if self.kind is AlignmentKind.PAIRWISE else ", "
        if len(names) <= 4:
            return separator.join(names)
        return _tr("{0} and {1} more").format(separator.join(names[:3]), len(names) - 3)

    def count_text(self) -> str:
        count = len(self.names())
        if self.kind is AlignmentKind.SEQUENCING:
            return _tr("1 read") if count == 1 else _tr("{0} reads").format(count)
        return _tr("{0} sequences").format(count)

    def made_text(self) -> str:
        return QLocale().toString(self.made.time(), QLocale.FormatType.ShortFormat)


def _same_pair(first: PairwiseRun, second: PairwiseRun) -> bool:
    return (
        first.first.name == second.first.name
        and first.second.name == second.second.name
        and first.first.sequence == second.first.sequence
        and first.second.original == second.second.original
    )


def _same_reads(content: tuple[Trace, ...], reads: tuple[Trace, ...]) -> bool:
    return (
        bool(reads)
        and len(content) == len(reads)
        and all(a is b for a, b in zip(content, reads, strict=True))
    )


def _saved(stored: StoredAlignment) -> SavedAlignment:
    content = stored.content
    made = QDateTime.fromString(stored.made, Qt.DateFormat.ISODate)
    if not made.isValid():
        made = QDateTime.currentDateTime()
    if isinstance(content, PairwiseRun):
        return SavedAlignment(AlignmentKind.PAIRWISE, content, made=made)
    if isinstance(content, MultipleAlignment):
        return SavedAlignment(AlignmentKind.MULTIPLE, content, origin=content, made=made)
    return SavedAlignment(AlignmentKind.SEQUENCING, content, made=made)


class AlignmentHistory(QObject):
    """Notes alignments in the file shown and lists them per file."""

    changed = Signal()  # the list of the file shown changed, or another file is shown
    stored_changed = Signal(object)  # the OpenFile whose list changed, to be kept

    def __init__(self, open_files: OpenFiles, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._files = open_files
        self._tracked: dict[AlignmentKind, SavedAlignment] = {}
        self._restoring = False
        open_files.current_changed.connect(self.changed)

    # ------------------------------------------------------------------ the list

    def entries(self) -> list[SavedAlignment]:
        """The alignments of the file shown, newest first; none on the start page."""
        file = self._files.current
        return list(file.alignments) if file is not None else []

    def holds(self, content: object) -> bool:
        """Whether an open file lists this alignment."""
        return any(entry.content is content for entry in self._all_entries())

    def remove(self, entry: SavedAlignment) -> None:
        files = self._files_of(entry)
        for file in files:
            file.alignments.remove(entry)
        if self._tracked.get(entry.kind) is entry:
            del self._tracked[entry.kind]
        self._edited(files)

    # ------------------------------------------------------------------ kept beside the file

    def load(self, file: OpenFile) -> list[str]:
        """Put back the alignments kept beside ``file``; the warnings to show."""
        stored, warnings = read_companion(file.path, file.document.records)
        file.alignments = [_saved(entry) for entry in stored]
        return warnings

    def store(self, file: OpenFile) -> None:
        """Keep the alignments of ``file`` beside it. Raises ``OSError``."""
        entries = [
            StoredAlignment(entry.content, entry.made.toString(Qt.DateFormat.ISODate))
            for entry in file.alignments
        ]
        write_companion(file.path, entries, file.document.records)

    def _files_of(self, entry: SavedAlignment) -> list[OpenFile]:
        return [file for file in self._files.files if entry in file.alignments]

    def _edited(self, files: list[OpenFile]) -> None:
        self.changed.emit()
        for file in files:
            self.stored_changed.emit(file)

    @contextmanager
    def restoring(self, entry: SavedAlignment) -> Iterator[None]:
        """While an entry is put back into its tab: what that tab shows then is
        the entry, not a new alignment."""
        self._restoring = True
        try:
            yield
        finally:
            self._restoring = False
            self._tracked[entry.kind] = entry

    # ------------------------------------------------------------------ watching tabs

    def watch_sequencing(self, reads: SequencingReads, file: OpenFile | None) -> None:
        """Note the reads of a tab in its source."""
        reads.edited.connect(lambda: self._on_reads_edited(reads, file))

    def watch_pairwise(self, session: PairwiseSession, file: OpenFile | None) -> None:
        """Note the alignments of a tab in its source."""
        session.changed.connect(lambda: self._on_pairwise(session, file))

    def watch_multiple(
        self, session: MultipleSession, file: Callable[[], OpenFile | None]
    ) -> None:
        """Note the alignments of the multiple alignment tab in its source at the time."""
        session.changed.connect(lambda: self._on_multiple(session, file()))

    def _all_entries(self) -> Iterator[SavedAlignment]:
        for file in self._files.files:
            yield from file.alignments

    def _add(self, entry: SavedAlignment, file: OpenFile | None) -> bool:
        if file not in self._files.files:
            return False
        file.alignments.insert(0, entry)
        self._tracked[entry.kind] = entry
        self._edited([file])
        return True

    @staticmethod
    def _move_to_front(entry: SavedAlignment, file: OpenFile) -> None:
        file.alignments.remove(entry)
        file.alignments.insert(0, entry)

    def _listed(self, file: OpenFile | None) -> list[SavedAlignment]:
        return list(file.alignments) if file in self._files.files else []

    def _on_reads_edited(self, sequencing: SequencingReads, file: OpenFile | None) -> None:
        reads = sequencing.reads
        if self._restoring or not reads:
            return  # removing the last read keeps the entry, to be opened again
        before = sequencing.before
        for entry in self._listed(file):
            if entry.kind is AlignmentKind.SEQUENCING and _same_reads(entry.content, before):
                entry.content = reads
                entry.made = QDateTime.currentDateTime()
                self._edited(self._files_of(entry))
                return
        self._add(SavedAlignment(AlignmentKind.SEQUENCING, reads), file)

    def _on_pairwise(self, session: PairwiseSession, file: OpenFile | None) -> None:
        run = session.run
        if self._restoring or run is None or self.holds(run):
            return
        for entry in self._listed(file):
            if entry.kind is AlignmentKind.PAIRWISE and _same_pair(entry.content, run):
                entry.content = run
                entry.made = QDateTime.currentDateTime()
                self._move_to_front(entry, file)
                self._edited(self._files_of(entry))
                return
        self._add(SavedAlignment(AlignmentKind.PAIRWISE, run), file)

    def _on_multiple(self, session: MultipleSession, file: OpenFile | None) -> None:
        result = session.result
        if self._restoring or result is None or session.running:
            return
        for entry in self._all_entries():
            if entry.content is result or entry.origin is result:
                # Undone or redone back to a state this entry had.
                self._tracked[AlignmentKind.MULTIPLE] = entry
                if entry.content is not result:
                    entry.content = result
                    self._edited(self._files_of(entry))
                return
        tracked = self._tracked.get(AlignmentKind.MULTIPLE)
        if session.has_unsaved_edits and tracked is not None:
            tracked.content = result
            self._edited(self._files_of(tracked))
        else:
            self._add(SavedAlignment(AlignmentKind.MULTIPLE, result, origin=result), file)


class AlignmentTable(QTableWidget):
    """The alignments of the file shown, one row each; a double click opens one."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(0, 4, parent)
        self._entries: list[SavedAlignment] = []
        self.setHorizontalHeaderLabels(
            [self.tr("Kind"), self.tr("Sequences"), self.tr("Count"), self.tr("Made")]
        )
        style_table(self)
        self.setToolTip(
            self.tr(
                "Alignments made while this file was shown. Double-click one to open it "
                "again; the list lasts until the file is closed."
            )
        )

    def show_entries(self, entries: list[SavedAlignment]) -> None:
        current = self.current_entry()
        self._entries = list(entries)
        self.setRowCount(len(entries))
        for row, entry in enumerate(entries):
            names = entry.names()
            cells = (entry.kind_text(), entry.title(), entry.count_text(), entry.made_text())
            for column, text in enumerate(cells):
                item = QTableWidgetItem(text)
                if column == 1:
                    item.setToolTip("\n".join(names))
                self.setItem(row, column, item)
        if current in self._entries:
            self.selectRow(self._entries.index(current))
        size_columns(self)

    def entry(self, row: int) -> SavedAlignment | None:
        return self._entries[row] if 0 <= row < len(self._entries) else None

    def current_entry(self) -> SavedAlignment | None:
        return self.entry(self.currentRow())
