"""Secondary structures without ViennaRNA, which Klados does not ask for: nothing else may break.

These tests run with and without the library, so they take it away themselves.
"""

from __future__ import annotations

import pytest

from core.analysis import structure
from core.analysis.structure import StructureError, StructureUnavailable, fold, is_available


@pytest.fixture
def without_viennarna(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(structure, "RNA", None)


def test_the_extra_is_reported_by_is_available(without_viennarna: None) -> None:
    assert not is_available()


def test_folding_without_the_library_says_what_is_missing(without_viennarna: None) -> None:
    with pytest.raises(StructureUnavailable, match="ViennaRNA"):
        fold("GGGGAAACCCC", is_rna=True)


def test_the_missing_library_is_a_structure_error_the_worker_reports(
    without_viennarna: None, tmp_path
) -> None:
    """The worker answers every StructureError with an error text instead of crashing."""
    assert issubclass(StructureUnavailable, StructureError)
    request, answer = tmp_path / "in.json", tmp_path / "out.json"
    request.write_text(
        '{"sequence": "GGGGAAACCCC", "is_rna": true, "temperature": 37, "sodium_mm": 1021}',
        encoding="utf-8",
    )
    assert structure.main([str(request), str(answer)]) == 1
    assert "ViennaRNA" in answer.read_text(encoding="utf-8")


def test_the_checks_that_need_no_library_still_work(without_viennarna: None) -> None:
    """prepare() and check_conditions() are plain Python; the window asks them first."""
    assert structure.prepare("ggaucc", is_rna=True) == "GGAUCC"
    with pytest.raises(StructureError, match="too many"):
        structure.prepare("A" * (structure.MAX_LENGTH + 1), is_rna=True)


def test_the_window_leaves_its_commands_out(qapp, monkeypatch: pytest.MonkeyPatch) -> None:
    import gui.structure_commands as commands
    from gui.main_window import MainWindow

    monkeypatch.setattr(commands, "is_available", lambda: False)
    window = MainWindow()
    paths = [entry.path for entry in window.commands.entries()]
    assert paths
    assert not [path for path in paths if "Secondary Structure" in path]
    window.close()


def test_the_about_text_does_not_credit_a_library_that_is_missing(
    window, monkeypatch: pytest.MonkeyPatch
) -> None:
    from PySide6.QtWidgets import QMessageBox

    import gui.main_window as main_window

    shown: list[str] = []
    monkeypatch.setattr(main_window, "structure_is_available", lambda: False)
    monkeypatch.setattr(
        QMessageBox, "about", lambda _parent, _title, text, *a, **k: shown.append(text)
    )
    window._show_about()
    assert "ViennaRNA" not in shown[0]
    assert "University of Vienna" not in shown[0]
