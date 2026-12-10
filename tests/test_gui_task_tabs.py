"""Task tabs open beside the file tabs, follow their source and outlive it."""

from __future__ import annotations

from pathlib import Path

import pytest
from PySide6.QtWidgets import QMessageBox

import gui.tabs
from core.io import FileFormat
from gui.main_window import MainWindow
from gui.open_files import OpenFile
from gui.tabs.base import TaskTab, TaskTabKind


class _Counting(TaskTab):
    def __init__(self, window: MainWindow, source: OpenFile | None) -> None:
        super().__init__(window, source, lambda: "Test")
        self.refreshed = 0
        self.closable = True

    def refresh(self) -> None:
        self.refreshed += 1

    def may_close(self) -> bool:
        return self.closable


@pytest.fixture(autouse=True)
def _test_kind(monkeypatch) -> None:
    monkeypatch.setattr(gui.tabs, "KINDS", (TaskTabKind("test", lambda: "Test", "gel", _Counting),))


def _open(window: MainWindow, path: Path) -> OpenFile:
    window.load_file(path)
    return window.open_files.current


def _edit(window: MainWindow, file: OpenFile) -> None:
    window.show_file(file)
    window.selection.select_range(2, 5)
    window.delete_selection()


def test_task_tab_follows_its_source(window: MainWindow, reference_dir: Path) -> None:
    source = _open(window, reference_dir / "synthetic_circular.gb")
    tab = window.open_task("test", source)
    assert window.pages.currentWidget() is tab
    assert window.file_tabs.tabData(window.file_tabs.currentIndex()) is tab
    assert tab.title() == "Test · synthetic_circular"

    _edit(window, source)
    assert tab.refreshed == 1  # the edit, not showing the file again
    window.set_methylation(frozenset() if window.methylation else frozenset({"Dam"}))
    assert tab.refreshed == 2

    window.show_start_page()
    window.show_source(tab)
    assert window.open_files.current is source


def test_task_tab_ignores_other_files(window: MainWindow, reference_dir: Path) -> None:
    source = _open(window, reference_dir / "synthetic_circular.gb")
    other = _open(window, reference_dir / "pUC19_L09137.2.gb")
    tab = window.open_task("test", source)
    _edit(window, other)
    assert tab.refreshed == 0


def test_task_tab_stays_when_source_closes(window: MainWindow, reference_dir: Path) -> None:
    source = _open(window, reference_dir / "synthetic_circular.gb")
    tab = window.open_task("test", source)
    assert not tab.notice.isVisibleTo(tab)
    assert window.close_file(source)
    assert tab in window.task_tabs
    assert any(window.file_tabs.tabData(i) is tab for i in range(window.file_tabs.count()))
    assert tab.notice.isVisibleTo(tab)
    assert "Not updated any more" in tab.notice.text()
    window.set_methylation(frozenset() if window.methylation else frozenset({"Dam"}))
    assert tab.refreshed == 0


def test_two_task_tabs_of_one_kind(window: MainWindow, reference_dir: Path) -> None:
    source = _open(window, reference_dir / "synthetic_circular.gb")
    first = window.open_task("test", source)
    second = window.open_task("test", source)
    assert first is not second
    assert window.task_tabs == [first, second]
    assert window.file_tabs.count() == 4  # start page, the file, two tasks
    window.file_tabs.setCurrentIndex(window.file_tabs.count() - 2)
    assert window.pages.currentWidget() is first
    assert window.document is None  # a task tab is not a file


def test_closing_asks_when_may_close_is_false(
    window: MainWindow, reference_dir: Path, monkeypatch
) -> None:
    tab = window.open_task("test", _open(window, reference_dir / "synthetic_circular.gb"))
    tab.closable = False
    answers = [QMessageBox.StandardButton.Cancel, QMessageBox.StandardButton.Discard]
    asked = []
    monkeypatch.setattr(
        QMessageBox, "question", lambda *args, **kwargs: asked.append(args) or answers.pop(0)
    )
    assert not window.close_task(tab)
    assert tab in window.task_tabs
    assert window.close_task(tab)
    assert tab not in window.task_tabs
    assert len(asked) == 2
    assert all(window.file_tabs.tabData(i) is not tab for i in range(window.file_tabs.count()))


def test_task_tab_title_follows_save_as(
    window: MainWindow, reference_dir: Path, tmp_path: Path
) -> None:
    source = _open(window, reference_dir / "synthetic_circular.gb")
    tab = window.open_task("test", source)
    window.show_source(tab)
    window.save_as(tmp_path / "renamed.gb", FileFormat.GENBANK)
    assert window.file_tabs.tabText(window.file_tabs.tab_of(tab)) == "Test · renamed"
