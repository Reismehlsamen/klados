"""Folding in a separate process: the run, cancelling it, and the estimate shown first."""

from __future__ import annotations

import random
import sys
import time
from pathlib import Path

import pytest

from core.analysis.structure import Fold, estimate_seconds, fold
from gui import structure_run
from gui.structure_run import (
    WORKER_START_SECONDS,
    FoldRun,
    duration_text,
    estimate,
    worker_command,
)

# These tests fold through ViennaRNA, which Klados does not bring (test_structure_optional.py covers
# its absence).
pytest.importorskip("RNA")

README_DNA = "GGGAGGTCGTTACATCTGGGTAACACCGGTACTGATCCGGTGACCTCCC"


def test_a_run_delivers_the_fold(qapp) -> None:
    run = FoldRun()
    folds: list[Fold] = []
    problems: list[str] = []
    run.finished.connect(folds.append)
    run.failed.connect(problems.append)
    run.start(README_DNA, is_rna=False, temperature=37.0, sodium_mm=50.0)
    assert run.is_running
    assert run.wait(60_000)
    assert problems == []
    assert len(folds) == 1
    assert folds[0] == fold(README_DNA, is_rna=False, temperature=37.0, sodium_mm=50.0)
    assert not run.is_running


def test_a_sequence_that_cannot_be_folded_fails_with_the_reason(qapp) -> None:
    run = FoldRun()
    problems: list[str] = []
    run.failed.connect(problems.append)
    run.start("ACGN", is_rna=True, temperature=37.0, sodium_mm=1021.0)
    assert run.wait(10_000)
    assert len(problems) == 1 and "N" in problems[0]
    assert not run.is_running


def test_cancel_stops_a_long_fold_without_an_answer(qapp) -> None:
    run = FoldRun()
    answers: list[object] = []
    run.finished.connect(answers.append)
    run.failed.connect(answers.append)
    run.start(
        "".join(random.Random(9).choices("ACGU", k=3000)),
        is_rna=True,
        temperature=37.0,
        sodium_mm=1021.0,
    )
    assert run.is_running
    started = time.perf_counter()
    run.cancel()
    assert time.perf_counter() - started < 3
    assert not run.is_running
    qapp.processEvents()
    assert answers == []


def test_worker_command_runs_the_module_during_development(tmp_path: Path) -> None:
    program, arguments, folder = worker_command(tmp_path / "in.json", tmp_path / "out.json")
    assert program == sys.executable
    assert arguments == [
        "-m",
        "core.analysis.structure",
        str(tmp_path / "in.json"),
        str(tmp_path / "out.json"),
    ]
    assert folder is not None and (folder / "core" / "analysis" / "structure.py").is_file()


def test_the_packaged_klados_runs_the_fold_program_next_to_it(monkeypatch, tmp_path: Path) -> None:
    suffix = ".exe" if sys.platform == "win32" else ""
    folder = tmp_path.resolve() / ("Resources" if sys.platform == "darwin" else "MacOS")
    beside = folder / "klados-fold" / f"klados-fold{suffix}"
    monkeypatch.setattr(sys, "frozen", True, raising=False)
    monkeypatch.setattr(sys, "executable", str(tmp_path / "MacOS" / "Klados"))
    program, arguments, folder = worker_command(tmp_path / "in.json", tmp_path / "out.json")
    assert program == str(beside)
    assert arguments == [str(tmp_path / "in.json"), str(tmp_path / "out.json")]
    assert folder is None
    assert not structure_run.is_available()
    beside.parent.mkdir(parents=True)
    beside.touch()
    assert structure_run.is_available()


def test_estimate_adds_the_start_of_the_process(monkeypatch) -> None:
    monkeypatch.setattr(structure_run, "speed_factor", lambda: 2.0)
    assert estimate(500, is_rna=True) == pytest.approx(
        WORKER_START_SECONDS + estimate_seconds(500, is_rna=True, speed=2.0)
    )


def test_speed_is_measured_once(qapp, monkeypatch) -> None:
    monkeypatch.setattr(structure_run, "_speed", None)
    speed = structure_run.speed_factor()
    assert 0 < speed < 100 and speed != 1.0
    monkeypatch.setattr(structure_run, "FoldRun", None)
    assert structure_run.speed_factor() == speed


def test_speed_is_one_when_the_test_fold_fails(qapp, monkeypatch, tmp_path: Path) -> None:
    monkeypatch.setattr(structure_run, "_speed", None)
    monkeypatch.setattr(
        structure_run, "worker_command", lambda *_: (str(tmp_path / "missing"), [], None)
    )
    assert structure_run.speed_factor() == 1.0


@pytest.mark.parametrize(
    ("seconds", "text"),
    [
        (0.3, "less than a second"),
        (1.2, "about 1 second"),
        (4.2, "about 4 seconds"),
        (12.0, "about 10 seconds"),
        (47.0, "about 45 seconds"),
        (130.0, "about 2 minutes"),
    ],
)
def test_duration_text(qapp, seconds: float, text: str) -> None:
    assert duration_text(seconds) == text


def test_the_fold_program_needs_nothing_else_from_klados(tmp_path: Path) -> None:
    """The packaged fold program is structure.py alone, apart from the GPL of primer3;
    -I keeps Klados off its path."""
    import json
    import subprocess

    source, target = tmp_path / "in.json", tmp_path / "out.json"
    source.write_text(
        json.dumps(
            {"sequence": README_DNA, "is_rna": False, "temperature": 37.0, "sodium_mm": 1021.0}
        ),
        encoding="utf-8",
    )
    module = Path(__file__).parent.parent / "core" / "analysis" / "structure.py"
    completed = subprocess.run(
        [sys.executable, "-I", str(module), str(source), str(target)],
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
        cwd=tmp_path,
    )
    assert completed.returncode == 0, completed.stderr
    answer = json.loads(target.read_text(encoding="utf-8"))
    assert Fold.from_json(answer["fold"]) == fold(README_DNA, is_rna=False)


def test_conditions_outside_the_model_fail_without_a_process(qapp) -> None:
    run = FoldRun()
    problems: list[str] = []
    run.failed.connect(problems.append)
    run.start(README_DNA, is_rna=False, temperature=60.0, sodium_mm=1021.0)
    assert not run.is_running
    assert len(problems) == 1 and "DNA" in problems[0]
