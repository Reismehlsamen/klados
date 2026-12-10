"""What the multiple alignment tab works with: the sequences chosen, the MAFFT to run,
the run itself, its result and what was changed in it by hand.

MAFFT is started with ``QProcess``, so that the window stays responsive and a run can be
cancelled; the call and the reading of the result are those of ``core/align/multiple.py``.
The sequences stay chosen while other records are shown; nothing is written to any record.
Every alignment shown after the first is a step on ``undo_stack``: an edit
(``core/align/edit.py``), a new run, a file that was opened. So neither a run nor a file
takes an edited alignment away for good, and a run that fails leaves it where it is.
Where MAFFT is: :func:`gui.settings.mafft_path` if the user chose one, else the package
next to the program (the installer puts it there), else the search path.
"""

from __future__ import annotations

import os
import sys
import tempfile
from collections.abc import Callable, Sequence
from pathlib import Path

from PySide6.QtCore import QObject, QProcess, QProcessEnvironment, Signal
from PySide6.QtGui import QUndoCommand, QUndoStack

from core.align import (
    AlignSource,
    MafftMethod,
    MafftProgram,
    MultipleAlignment,
    SequenceKind,
    find_mafft,
)
from core.align.multiple import (
    MultipleAlignmentError,
    mafft_arguments,
    parse_output,
    prepare_sources,
    write_input,
)
from gui import settings as stored
from gui.i18n import message_text


def bundled_folders() -> list[Path]:
    """Where the installer puts MAFFT: next to the program."""
    if getattr(sys, "frozen", False):
        return [Path(sys.executable).resolve().parent]
    return []


UNDO_LIMIT = 200


class _ShowAlignment(QUndoCommand):
    """Another alignment in place of the one shown; for a file, its sequences, too."""

    def __init__(
        self,
        session: MultipleSession,
        text: str,
        after: MultipleAlignment,
        sources: Sequence[AlignSource] | None = None,
    ) -> None:
        super().__init__(text)
        self._session = session
        self._before = session.result
        self._after = after
        self._opened = None if sources is None else list(sources)
        self._replaced = list(session.sources)

    def redo(self) -> None:
        if self._opened is not None:
            self._replaced = list(self._session.sources)
            self._session._sources = list(self._opened)
        self._session._set_result(self._after)

    def undo(self) -> None:
        if self._opened is not None:
            # What was added after the file was opened stays.
            opened = {id(source) for source in self._opened}
            added = [s for s in self._session.sources if id(s) not in opened]
            self._session._sources = [*self._replaced, *added]
        self._session._set_result(self._before)


class MultipleSession(QObject):
    changed = Signal()  # sequences, result, problem or running state changed

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._sources: list[AlignSource] = []
        self.kind = SequenceKind.DNA
        self.method = MafftMethod.AUTO
        self.match_origins = True
        self.adjust_direction = True
        self._result: MultipleAlignment | None = None
        # As MAFFT made them, or as they are in a file.
        self._unedited: list[MultipleAlignment] = []
        self.undo_stack = QUndoStack(self)
        self.undo_stack.setUndoLimit(UNDO_LIMIT)
        self._problem = ""
        self._process: QProcess | None = None
        self._folder: tempfile.TemporaryDirectory | None = None
        self._prepared: list[AlignSource] = []
        self._notes: list[str] = []

    # ------------------------------------------------------------------ sequences

    @property
    def sources(self) -> tuple[AlignSource, ...]:
        return tuple(self._sources)

    def add(self, sources: Sequence[AlignSource]) -> None:
        if sources:
            self._sources.extend(sources)
            self.changed.emit()

    def remove(self, index: int) -> None:
        if 0 <= index < len(self._sources):
            del self._sources[index]
            self.changed.emit()

    def clear(self) -> None:
        self._sources.clear()
        self._result = None
        self._unedited.clear()
        self.undo_stack.clear()
        self._problem = ""
        self.changed.emit()

    # ------------------------------------------------------------------ the alignment shown

    def _set_result(self, result: MultipleAlignment | None) -> None:
        if self._result is not None and self._result is not result:
            self._result.forget()
        self._result = result
        self._problem = ""
        self.changed.emit()

    def _show_next(
        self,
        text: str,
        result: MultipleAlignment,
        sources: Sequence[AlignSource] | None = None,
    ) -> None:
        if self._result is None:
            if sources is not None:
                self._sources = list(sources)
            self.undo_stack.clear()
            self._set_result(result)
        else:
            self.undo_stack.push(_ShowAlignment(self, text, result, sources))

    def edit(self, text: str, change: Callable[[MultipleAlignment], MultipleAlignment]) -> bool:
        """Change the alignment shown, as a step that can be undone; False if nothing
        changed.

        Raises:
            AlignmentEditError: if the change is refused.
        """
        if self._result is None or self.running:
            return False
        changed = change(self._result)
        if changed.rows == self._result.rows and changed.sources == self._result.sources:
            return False
        self._show_next(text, changed)
        return True

    def open_alignment(self, alignment: MultipleAlignment) -> None:
        """Show an alignment from a file; its sequences become the chosen ones."""
        self.kind = alignment.kind
        self._unedited.append(alignment)
        self._show_next(self.tr("Open Alignment"), alignment, alignment.sources)

    def mark_saved(self) -> None:
        """The alignment shown is in a file now."""
        if self._result is not None:
            self._unedited.append(self._result)

    @property
    def has_unsaved_edits(self) -> bool:
        """Whether the alignment shown was changed by hand since MAFFT made it or it was
        read from or written to a file."""
        return self._result is not None and self._result not in self._unedited

    # ------------------------------------------------------------------ MAFFT

    def program(self) -> MafftProgram | None:
        configured = stored.mafft_path()
        return find_mafft(Path(configured) if configured else None, bundled_folders())

    def set_program_path(self, path: str) -> None:
        stored.save_mafft_path(path)
        self.changed.emit()

    @property
    def result(self) -> MultipleAlignment | None:
        return self._result

    @property
    def problem(self) -> str:
        return self._problem

    @property
    def running(self) -> bool:
        return self._process is not None

    def start(self) -> bool:
        """Start MAFFT on the chosen sequences; False (with ``problem`` set) if it cannot
        start. The result arrives with ``changed``."""
        if self.running:
            return False
        self._problem = ""
        try:
            self._prepared, self._notes = prepare_sources(
                self._sources, self.kind, match_origins=self.match_origins
            )
        except ValueError as error:
            return self._fail(message_text(error))
        program = self.program()
        if program is None:
            return self._fail(
                self.tr(
                    "MAFFT was not found. It comes with the Windows setup of Klados; elsewhere "
                    "install it, or choose the program with “MAFFT Program...”."
                )
            )
        self._folder = tempfile.TemporaryDirectory(prefix="klados-mafft-")
        write_input(Path(self._folder.name), self._prepared)
        if self.method is not MafftMethod.AUTO:
            self._notes.append(self.tr("Aligned with MAFFT, {0}").format(self.method.value))
        command = program.command(
            mafft_arguments(self.kind, self.method, adjust_direction=self.adjust_direction)
        )
        process = QProcess(self)
        process.setWorkingDirectory(self._folder.name)
        environment = QProcessEnvironment()
        for key, value in program.environment(os.environ).items():
            environment.insert(key, value)
        process.setProcessEnvironment(environment)
        process.finished.connect(self._on_finished)
        process.errorOccurred.connect(self._on_error)
        self._process = process
        self.changed.emit()
        process.start(command[0], command[1:])
        return True

    def cancel(self) -> None:
        if self._process is not None:
            process = self._process
            self._process = None
            process.kill()
            process.waitForFinished(3000)
            process.deleteLater()
            self._cleanup()
            self._problem = self.tr("The alignment was cancelled.")
            self.changed.emit()

    def wait(self, milliseconds: int = 60000) -> bool:
        """Wait for a running MAFFT; for tests and scripts."""
        if self._process is None:
            return True
        return self._process.waitForFinished(milliseconds)

    def _on_finished(self, code: int, status: QProcess.ExitStatus) -> None:
        process = self._process
        if process is None or process is not self.sender():
            return
        self._process = None
        output = bytes(process.readAllStandardOutput()).decode("utf-8", errors="replace")
        errors = bytes(process.readAllStandardError()).decode("utf-8", errors="replace")
        process.deleteLater()
        self._cleanup()
        if status != QProcess.ExitStatus.NormalExit or code != 0 or not output.strip():
            last = errors.strip().splitlines()[-1:] if errors.strip() else []
            self._fail(
                self.tr("MAFFT stopped (exit {0}){1}").format(code, f": {last[0]}" if last else "")
            )
            return
        try:
            result = parse_output(output, self._prepared, self.kind, self._notes)
        except MultipleAlignmentError as error:
            self._fail(message_text(error))
            return
        self._unedited.append(result)
        self._show_next(self.tr("Align"), result)

    def _on_error(self, error: QProcess.ProcessError) -> None:
        if error != QProcess.ProcessError.FailedToStart or self._process is not self.sender():
            return
        process = self._process
        self._process = None
        message = process.errorString()
        process.deleteLater()
        self._cleanup()
        self._fail(self.tr("MAFFT could not be started: {0}").format(message))

    def _fail(self, message: str) -> bool:
        self._problem = message
        self.changed.emit()
        return False

    def _cleanup(self) -> None:
        if self._folder is not None:
            self._folder.cleanup()
            self._folder = None
