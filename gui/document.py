"""The file being worked on: its records, its undo history and whether it has changes."""

from __future__ import annotations

import dataclasses
import datetime
from pathlib import Path

from PySide6.QtCore import QObject, Signal
from PySide6.QtGui import QUndoCommand, QUndoStack

from core.io import FileFormat, ImportResult
from core.model import SequenceRecord, merge_last_step


class Document(QObject):
    """Records are immutable, so an edit swaps one record for another.

    Undo and redo simply swap back and forth; nothing has to be recomputed, and the
    large sequence strings are shared between the versions.
    """

    record_changed = Signal(int)
    modified_changed = Signal(bool)

    def __init__(self, result: ImportResult, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self.path: Path = result.path
        self.format: FileFormat = result.format
        self._records = list(result.records)
        self._saved = tuple(result.records)
        self.undo_stack = QUndoStack(self)
        self.undo_stack.cleanChanged.connect(self._on_clean_changed)

    @property
    def records(self) -> tuple[SequenceRecord, ...]:
        return tuple(self._records)

    @property
    def is_modified(self) -> bool:
        return not self.undo_stack.isClean()

    def change(self, index: int, record: SequenceRecord, description: str) -> None:
        """Replace a record; ``description`` names the step in the Undo menu.

        Each edit stays one step in the Undo menu. In the history of the construct, a small
        edit right next to the one before joins it (``core.model.history``), but never a
        step that has been saved: what a file says about its history stays true.
        """
        before = self._records[index]
        if record is before or record == before:
            return
        if not self._last_step_saved(index, before):
            record = merge_last_step(before, record, self._origin(index, before))
        self.undo_stack.push(_ChangeRecord(self, index, before, record, description))

    def records_to_save(self, today: datetime.date | None = None) -> tuple[SequenceRecord, ...]:
        """The records as they should be written: changed ones carry today's date."""
        today = today or datetime.date.today()
        stamped = []
        for position, record in enumerate(self._records):
            unchanged = position < len(self._saved) and record is self._saved[position]
            if not unchanged and record.metadata.date != today:
                record = dataclasses.replace(
                    record, metadata=dataclasses.replace(record.metadata, date=today)
                )
            stamped.append(record)
        return tuple(stamped)

    def mark_saved(
        self, path: Path, file_format: FileFormat, records: tuple[SequenceRecord, ...]
    ) -> None:
        """Note that ``records`` are now what is on disk under ``path``."""
        self.path = path
        self.format = file_format
        self._records = list(records)
        self._saved = tuple(records)
        self.undo_stack.setClean()

    def _last_step_saved(self, index: int, record: SequenceRecord) -> bool:
        """Whether the newest step of ``record`` is in the file already.

        Compared by value: after undo and redo past a save, the record is an equal one,
        not the very object that was saved.
        """
        if not record.history or index >= len(self._saved):
            return False
        return record.history[-1] in self._saved[index].history

    def _origin(self, index: int, record: SequenceRecord) -> SequenceRecord | None:
        """The record from before the newest step of ``record``'s history.

        That step may have grown over several edits (typing), so the edits done are
        followed back, each from the record it made, until the one that started the step.
        ``None`` if the chain breaks first: then nothing is dropped as cancelled out.
        """
        wanted = record.history[:-1]
        current = record
        position = self.undo_stack.index() - 1
        while position >= 0:
            command = self.undo_stack.command(position)
            if not isinstance(command, _ChangeRecord) or not command.made(index, current):
                return None
            if command.before.history == wanted:
                return command.before
            current = command.before
            position -= 1
        return None

    def _set(self, index: int, record: SequenceRecord) -> None:
        self._records[index] = record
        self.record_changed.emit(index)

    def _on_clean_changed(self, clean: bool) -> None:
        self.modified_changed.emit(not clean)


class _ChangeRecord(QUndoCommand):
    def __init__(
        self,
        document: Document,
        index: int,
        before: SequenceRecord,
        after: SequenceRecord,
        description: str,
    ) -> None:
        super().__init__(description)
        self._document = document
        self._index = index
        self._before = before
        self._after = after

    @property
    def before(self) -> SequenceRecord:
        return self._before

    def made(self, index: int, record: SequenceRecord) -> bool:
        """Whether this edit turned the record at ``index`` into ``record``."""
        return index == self._index and record is self._after

    def redo(self) -> None:
        self._document._set(self._index, self._after)

    def undo(self) -> None:
        self._document._set(self._index, self._before)
