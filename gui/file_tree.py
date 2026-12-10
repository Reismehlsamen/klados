"""The files of the folder used last, in a graphite column left of the work area.

It shows only files Klados can read; a double click opens one. "Show Files" in the View
menu and the folder button left of the tabs show and hide it.
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

from PySide6.QtCore import QModelIndex, Signal
from PySide6.QtWidgets import QFileSystemModel, QTreeView, QWidget

from core.io import CLONE_MANAGER_ALIGNMENT_SUFFIX, readable_formats
from gui.theme import paint_as_shell

TREE_WIDTH = 260


class FileTree(QTreeView):
    open_requested = Signal(object)  # the Path of a file to open

    def __init__(self, folder: Callable[[], Path], parent: QWidget | None = None) -> None:
        super().__init__(parent)
        paint_as_shell(self)
        self._folder = folder
        self._model = QFileSystemModel(self)
        patterns = [f"*{ext}" for fmt in readable_formats() for ext in fmt.extensions]
        self._model.setNameFilters([*patterns, f"*{CLONE_MANAGER_ALIGNMENT_SUFFIX}"])
        self._model.setNameFilterDisables(False)  # hide what does not match, not grey it
        self.setModel(self._model)
        self.setHeaderHidden(True)
        for column_index in (1, 2, 3):  # size, type, date
            self.hideColumn(column_index)
        self.setFixedWidth(TREE_WIDTH)
        self.doubleClicked.connect(self._on_double_click)
        self.hide()

    def set_shown(self, shown: bool) -> None:
        if shown:
            folder = str(self._folder())
            self._model.setRootPath(folder)
            self.setRootIndex(self._model.index(folder))
        self.setVisible(shown)

    def _on_double_click(self, index: QModelIndex) -> None:
        if not self._model.isDir(index):
            self.open_requested.emit(Path(self._model.filePath(index)))
