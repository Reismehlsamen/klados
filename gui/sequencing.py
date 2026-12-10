"""The Sanger reads of a sequencing alignment and how they lie on its record.

Each sequencing tab (``gui/tabs/sequencing.py``) has reads of its own, laid on the record
its file showed when it opened, so a read of one plasmid never lies on another by itself. Every read
added in this session, for any tab, stays in the one :class:`ReadSession`, from where it
can be added to another alignment, as with a stack of sequencing results checked against
one clone after another. Nothing is written to the record; the alignment is only shown.

Aligning takes some tens of milliseconds per read. It is done only when asked for
(:attr:`SequencingReads.alignments`), which the tab does while it is shown, so that
editing a large record stays fast meanwhile.
"""

from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path

from PySide6.QtCore import QObject, Signal

from core.align import ReadAlignment, align_read
from core.io import SequenceFileError, read_traces
from core.model import SequenceRecord, Trace


class ReadSession(QObject):
    """Every read added in this session, for any alignment, in the order they came."""

    changed = Signal()

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._reads: list[Trace] = []

    @property
    def reads(self) -> tuple[Trace, ...]:
        return tuple(self._reads)

    def remember(self, reads: Iterable[Trace]) -> None:
        known = {id(read) for read in self._reads}
        new = [read for read in reads if id(read) not in known]
        if new:
            self._reads.extend(new)
            self.changed.emit()


class SequencingReads(QObject):
    changed = Signal()  # reads or the reference changed; alignments may be stale
    edited = Signal()  # reads added or removed by the user (not an alignment put back)
    session_changed = Signal()  # a read was added to the session's list

    def __init__(self, session: ReadSession | None = None, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._reads: list[Trace] = []
        self._before: tuple[Trace, ...] = ()  # the reads before the last edit
        self._session = session if session is not None else ReadSession(self)
        self._session.changed.connect(self.session_changed)
        self._reference: SequenceRecord | None = None
        self._alignments: tuple[ReadAlignment, ...] | None = None

    @property
    def reads(self) -> tuple[Trace, ...]:
        return tuple(self._reads)

    @property
    def before(self) -> tuple[Trace, ...]:
        """The reads as they were before the last edit by the user."""
        return self._before

    @property
    def session_reads(self) -> tuple[Trace, ...]:
        """Every read added in this session, for any file, in the order they came."""
        return self._session.reads

    def set_reads(self, reads: Iterable[Trace]) -> None:
        """Put back the reads of an alignment kept before; no edit."""
        reads = list(reads)
        if len(reads) == len(self._reads) and all(
            a is b for a, b in zip(reads, self._reads, strict=True)
        ):
            return
        self._reads = reads
        self._alignments = None
        self._session.remember(reads)
        self.changed.emit()

    @property
    def reference(self) -> SequenceRecord | None:
        return self._reference

    def set_reference(self, record: SequenceRecord | None) -> None:
        """Align the reads to this record from now on."""
        old = self._reference
        if record is old:
            return
        self._reference = record
        same = (
            old is not None
            and record is not None
            and old.sequence == record.sequence
            and old.topology == record.topology
        )
        if not same:
            self._alignments = None
        self.changed.emit()

    @staticmethod
    def load_files(paths: Iterable[Path]) -> tuple[list[tuple[Path, tuple[Trace, ...]]], list[str]]:
        """Read the reads of these files without adding them: per file its reads, and the
        messages to show (files that could not be read, parts of files left out)."""
        loaded: list[tuple[Path, tuple[Trace, ...]]] = []
        messages: list[str] = []
        for path in paths:
            try:
                result = read_traces(path)
            except SequenceFileError as exc:
                messages.append(str(exc))
                continue
            messages.extend(result.warnings)
            if result.traces:
                loaded.append((path, tuple(result.traces)))
        return loaded, messages

    def add_files(self, paths: Iterable[Path]) -> list[str]:
        """Read the reads of these files and add them all; the messages to show."""
        loaded, messages = self.load_files(paths)
        self.add_traces(trace for _, traces in loaded for trace in traces)
        return messages

    def add_traces(self, traces: Iterable[Trace]) -> None:
        traces = list(traces)
        if traces:
            self._before = tuple(self._reads)
            self._reads.extend(traces)
            self._alignments = None
            self._session.remember(traces)
            self.changed.emit()
            self.edited.emit()

    def remove(self, index: int) -> None:
        if 0 <= index < len(self._reads):
            self._before = tuple(self._reads)
            del self._reads[index]
            self._alignments = None
            self.changed.emit()
            self.edited.emit()

    def clear(self) -> None:
        if self._reads:
            self._before = tuple(self._reads)
            self._reads.clear()
            self._alignments = None
            self.changed.emit()
            self.edited.emit()

    @property
    def alignments(self) -> tuple[ReadAlignment, ...]:
        """Each read laid onto the reference, in the order of the reads; empty without a
        reference."""
        record = self._reference
        if record is None:
            return ()
        if self._alignments is None:
            self._alignments = tuple(
                align_read(read, record.sequence, circular=record.is_circular)
                for read in self._reads
            )
        return self._alignments
