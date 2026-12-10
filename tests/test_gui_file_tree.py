"""The file tree: the readable files of the folder used last, beside the work area."""

from __future__ import annotations

import shutil
from pathlib import Path

from PySide6.QtTest import QTest

from gui.main_window import MainWindow
from tests.conftest import wait_for


def _shown_names(window: MainWindow) -> list[str]:
    tree = window.file_tree
    root = tree.rootIndex()
    return sorted(
        tree.model().index(row, 0, root).data() for row in range(tree.model().rowCount(root))
    )


def _folder(reference_dir: Path, tmp_path: Path) -> None:
    for name in ("a.gb", "b.gb"):
        shutil.copy(reference_dir / "synthetic_circular.gb", tmp_path / name)
    (tmp_path / "notes.txt").write_text("not a sequence", encoding="utf-8")
    (tmp_path / "sub").mkdir()


def test_files_opens_a_tree_of_readable_files(
    window: MainWindow, reference_dir: Path, tmp_path: Path
) -> None:
    _folder(reference_dir, tmp_path)
    window.load_file(tmp_path / "a.gb")  # the folder used last is the tree's root
    tree = window.file_tree
    assert tree.isHidden()
    window.tabs_row.files.click()  # the folder left of the tabs
    assert tree.isVisible()
    assert window.files_action.isChecked()
    assert wait_for(lambda: len(_shown_names(window)) >= 3, 5000)
    QTest.qWait(50)
    assert _shown_names(window) == ["a.gb", "b.gb", "sub"]
    window.files_action.trigger()  # "Show Files" in the View menu
    assert tree.isHidden()
    assert not window.tabs_row.files.isChecked()


def test_double_click_opens_the_file(
    window: MainWindow, reference_dir: Path, tmp_path: Path
) -> None:
    _folder(reference_dir, tmp_path)
    window.load_file(tmp_path / "a.gb")
    window.tabs_row.files.click()
    assert wait_for(lambda: "b.gb" in _shown_names(window), 5000)
    tree = window.file_tree
    index = tree.model().index(str(tmp_path / "b.gb"))
    tree.doubleClicked.emit(index)
    assert window.document.path == tmp_path / "b.gb"
