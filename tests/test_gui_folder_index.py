"""The folder tab: reading a folder into the index, searching it and opening a hit."""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest
from PySide6.QtCore import QLocale

import gui.tabs.folder as folder_module
from gui.main_window import MainWindow
from gui.tabs.folder import FolderTab

FILES = ("pUC19_L09137.2.gb", "pBR322_J01749.1.gb", "synthetic_circular.gb")


@pytest.fixture(autouse=True)
def _index_in_tmp(monkeypatch, tmp_path: Path) -> None:
    """Each test gets its own index file, not the one of whoever runs the tests."""
    monkeypatch.setattr(folder_module, "index_path", lambda: tmp_path / "folder-index.sqlite3")


@pytest.fixture
def folder(reference_dir: Path, tmp_path: Path) -> Path:
    plasmids = tmp_path / "plasmids"
    plasmids.mkdir()
    for name in FILES:
        shutil.copy(reference_dir / name, plasmids / name)
    return plasmids


def _search(tab: FolderTab, text: str, *, bases: bool = False) -> None:
    tab.mode.buttons[1 if bases else 0].setChecked(True)
    tab.query.setText(text)
    tab.search()


def test_the_command_opens_one_tab(window: MainWindow) -> None:
    tab = window.search_folder()

    assert isinstance(tab, FolderTab)
    assert window.search_folder() is tab  # at most once, like Manage and Settings
    assert window.search_folder_action.isEnabled()  # also on the start page, without a file


def test_reading_a_folder_lists_what_is_in_it(window: MainWindow, folder: Path) -> None:
    tab = window.search_folder()

    tab.use_folder(folder)

    assert tab.index.folder == folder
    assert "3" in tab.status.text()  # three files read


def test_text_search_shows_the_facts_of_a_hit(window: MainWindow, folder: Path) -> None:
    tab = window.search_folder()
    tab.use_folder(folder)

    _search(tab, "SYNPBR322")

    model = tab.hits.model()
    assert model.rowCount() == 1
    row = [model.index(0, column).data() for column in range(model.columnCount())]
    assert row[0] == "pBR322_J01749.1.gb"
    assert row[1] == "SYNPBR322"
    assert row[2] == QLocale().toString(4361)  # the length, grouped by the locale
    assert row[3] == "circular"
    assert "SYNPBR322" in row[4]


def test_base_search_shows_where_the_pattern_sits(window: MainWindow, folder: Path) -> None:
    tab = window.search_folder()
    tab.use_folder(folder)

    _search(tab, "GAATTC", bases=True)

    model = tab.hits.model()
    assert model.rowCount() == 3
    assert all(model.index(row, 4).data() for row in range(3))


def test_a_pattern_that_is_no_sequence_is_reported(window: MainWindow, folder: Path) -> None:
    tab = window.search_folder()
    tab.use_folder(folder)

    _search(tab, "not a sequence", bases=True)

    assert tab.hits.model().rowCount() == 0
    assert tab.status.text()


def test_nothing_found_says_so(window: MainWindow, folder: Path) -> None:
    tab = window.search_folder()
    tab.use_folder(folder)

    _search(tab, "elephant")

    assert tab.hits.model().rowCount() == 0
    assert tab.status.text()


def test_a_double_click_opens_the_file(window: MainWindow, folder: Path, qapp) -> None:
    tab = window.search_folder()
    tab.use_folder(folder)
    _search(tab, "SYNPBR322")

    tab.hits.doubleClicked.emit(tab.hits.model().index(0, 0))
    qapp.processEvents()

    assert window.open_files.current is not None
    assert window.open_files.current.path.name == "pBR322_J01749.1.gb"


def test_a_file_that_cannot_be_read_is_shown_as_a_problem(window: MainWindow, folder: Path) -> None:
    (folder / "broken.gb").write_text("LOCUS this is not a GenBank file\n", encoding="utf-8")
    tab = window.search_folder()

    tab.use_folder(folder)

    assert "broken.gb" in tab.problems.text()
    assert tab.problems.isVisible()


def test_the_tab_keeps_its_folder_when_it_is_opened_again(window: MainWindow, folder: Path) -> None:
    tab = window.search_folder()
    tab.use_folder(folder)
    window.close_task(tab)

    reopened = window.search_folder()

    assert reopened is not tab
    assert reopened.index.folder == folder
    assert str(folder) in reopened.folder_label.text()


def test_more_hits_than_are_shown_are_not_counted_exactly(
    window: MainWindow, folder: Path, monkeypatch
) -> None:
    """A silent cap printed as an exact number is worse than no number."""
    monkeypatch.setattr(folder_module, "DEFAULT_LIMIT", 1)
    tab = window.search_folder()
    tab.use_folder(folder)

    _search(tab, "cloning")  # the two reference vectors hold the word

    assert tab.hits.model().rowCount() == 1
    assert "more" in tab.status.text()


def test_more_problems_than_are_shown_are_counted(window: MainWindow, folder: Path) -> None:
    for number in range(folder_module.MOST_PLACES + 2):
        (folder / f"broken{number}.gb").write_text("LOCUS not GenBank\n", encoding="utf-8")
    tab = window.search_folder()

    tab.use_folder(folder)

    assert "2" in tab.problems.text().splitlines()[-1]
