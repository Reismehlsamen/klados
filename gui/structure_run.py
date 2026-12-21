"""Folding a secondary structure without freezing the window.

ViennaRNA holds Python's interpreter lock while it folds, so a thread would not help. The
fold runs as a separate process instead, started with ``QProcess`` like MAFFT, which also
lets a run be cancelled: during development ``python -m core.analysis.structure IN OUT``,
in the packaged program the fold program next to it (``installer/build.py``), because
ViennaRNA's licence does not fit the GPL. Request and answer are JSON files in a temporary folder
(``core.analysis.structure.main``), not standard input and output, which a windowed
program on Windows may not have.

Before a fold the window says how long it will take: the measured table of
``core/analysis/structure.py``, scaled by how fast this computer folds a short test
sequence (measured once per session), plus the start of the process.
"""

from __future__ import annotations

import json
import sys
import tempfile
from pathlib import Path

from PySide6.QtCore import QCoreApplication, QObject, QProcess, Signal

from core.analysis import structure
from core.analysis.structure import (
    CALIBRATION_SECONDS,
    CALIBRATION_SEQUENCE,
    DEFAULT_TEMPERATURE,
    STANDARD_SODIUM_MM,
    Fold,
    StructureError,
    check_conditions,
    estimate_seconds,
    prepare,
)
from gui.appinfo import FOLD_PROGRAM

WORKER_START_SECONDS = 0.5
_REQUEST = "request.json"
_ANSWER = "answer.json"

_speed: float | None = None


def _tr(text: str) -> str:
    return QCoreApplication.translate("StructureRun", text)


def _fold_program() -> Path:
    """Where the installer puts the fold program: in a folder next to the packaged Klados, on
    macOS in the resources of the app."""
    folder = Path(sys.executable).resolve().parent
    if sys.platform == "darwin":
        folder = folder.parent / "Resources"
    suffix = ".exe" if sys.platform == "win32" else ""
    return folder / FOLD_PROGRAM / f"{FOLD_PROGRAM}{suffix}"


def is_available() -> bool:
    """Whether secondary structures can be folded here."""
    if getattr(sys, "frozen", False):
        return _fold_program().is_file()
    return structure.is_available()


def worker_command(input_path: Path, output_path: Path) -> tuple[str, list[str], Path | None]:
    """Program, arguments and working folder (``None``: any) of the fold process."""
    files = [str(input_path), str(output_path)]
    if getattr(sys, "frozen", False):
        return str(_fold_program()), files, None
    project = Path(__file__).resolve().parent.parent
    return sys.executable, ["-m", "core.analysis.structure", *files], project


def speed_factor() -> float:
    """How many times as long folding takes here as where the table was measured; 1 if the
    test fold fails."""
    global _speed
    if _speed is None:
        run = FoldRun()
        run.start(
            CALIBRATION_SEQUENCE,
            is_rna=True,
            temperature=DEFAULT_TEMPERATURE,
            sodium_mm=STANDARD_SODIUM_MM,
        )
        run.wait(20_000)
        run.cancel()
        _speed = run.seconds / CALIBRATION_SECONDS if run.seconds else 1.0
    return _speed


def estimate(length: int, is_rna: bool) -> float:
    """Expected seconds until a fold of ``length`` bases is shown."""
    return WORKER_START_SECONDS + estimate_seconds(length, is_rna=is_rna, speed=speed_factor())


def duration_text(seconds: float) -> str:
    """A rough duration: below ten seconds to the second, then to five seconds, from a
    minute and a half on in minutes."""
    if seconds < 1:
        return _tr("less than a second")
    if seconds < 10:
        whole = round(seconds)
        return _tr("about 1 second") if whole == 1 else _tr("about {0} seconds").format(whole)
    if seconds < 90:
        return _tr("about {0} seconds").format(5 * round(seconds / 5))
    return _tr("about {0} minutes").format(round(seconds / 60))


class FoldRun(QObject):
    """One fold at a time in its own process. Emits ``finished`` with the :class:`Fold` or
    ``failed`` with a message fit to show; after :meth:`cancel` neither."""

    finished = Signal(object)
    failed = Signal(str)

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._process: QProcess | None = None
        self._folder: tempfile.TemporaryDirectory | None = None
        self.seconds = 0.0  # the last fold took, without the start of the process

    @property
    def is_running(self) -> bool:
        return self._process is not None

    def start(self, sequence: str, *, is_rna: bool, temperature: float, sodium_mm: float) -> None:
        """Start folding; a fold still running is cancelled first."""
        self.cancel()
        try:
            check_conditions(is_rna=is_rna, temperature=temperature, sodium_mm=sodium_mm)
            prepare(sequence, is_rna=is_rna)
        except StructureError as error:
            self.failed.emit(str(error))
            return
        self._folder = tempfile.TemporaryDirectory(prefix="klados-fold-")
        folder = Path(self._folder.name)
        request = {
            "sequence": sequence,
            "is_rna": is_rna,
            "temperature": temperature,
            "sodium_mm": sodium_mm,
        }
        (folder / _REQUEST).write_text(json.dumps(request), encoding="utf-8")
        program, arguments, working = worker_command(folder / _REQUEST, folder / _ANSWER)
        process = QProcess(self)
        if working is not None:
            process.setWorkingDirectory(str(working))
        process.finished.connect(self._on_finished)
        process.errorOccurred.connect(self._on_error)
        self._process = process
        process.start(program, arguments)

    def cancel(self) -> None:
        """Stop a running fold; nothing is emitted for it."""
        process = self._process
        if process is None:
            return
        self._process = None
        process.kill()
        process.waitForFinished(3000)
        process.deleteLater()
        self._cleanup()

    def wait(self, milliseconds: int = 60_000) -> bool:
        """Wait for a running fold; for tests and the smoke test."""
        if self._process is None:
            return True
        return self._process.waitForFinished(milliseconds)

    def _on_finished(self, code: int, status: QProcess.ExitStatus) -> None:
        process = self._process
        if process is None or process is not self.sender():
            return
        self._process = None
        errors = bytes(process.readAllStandardError()).decode("utf-8", errors="replace")
        process.deleteLater()
        answer_path = Path(self._folder.name) / _ANSWER if self._folder else None
        try:
            answer = json.loads(answer_path.read_text(encoding="utf-8")) if answer_path else {}
        except (OSError, ValueError):
            answer = {}
        self._cleanup()
        if "fold" in answer:
            self.seconds = float(answer["seconds"])
            self.finished.emit(Fold.from_json(answer["fold"]))
        elif "error" in answer:
            self.failed.emit(str(answer["error"]))
        else:
            last = errors.strip().splitlines()[-1:] if errors.strip() else []
            detail = f": {last[0]}" if last else ""
            self.failed.emit(_tr("The fold stopped (exit {0}){1}").format(code, detail))

    def _on_error(self, error: QProcess.ProcessError) -> None:
        if error != QProcess.ProcessError.FailedToStart or self._process is not self.sender():
            return
        process = self._process
        self._process = None
        message = process.errorString()
        process.deleteLater()
        self._cleanup()
        self.failed.emit(_tr("The fold could not be started: {0}").format(message))

    def _cleanup(self) -> None:
        if self._folder is not None:
            self._folder.cleanup()
            self._folder = None
