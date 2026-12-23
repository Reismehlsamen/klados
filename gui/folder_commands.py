"""Searching a folder of sequence files: the folder tab and its actions.

A part of the main window (``MainWindow`` inherits it); its methods use the window's
state as ``self``. The buttons of the tab are these actions, so the command palette
lists them once (``gui/tabs/folder.py``).
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtGui import QAction
from PySide6.QtWidgets import QFileDialog, QMessageBox

from core.index import FolderIndexError
from gui.i18n import message_text
from gui.icons import icon
from gui.tabs.folder import FolderTab


class FolderCommands:
    """The folder tab: read a folder into the index and search it."""

    def _build_folder_actions(self) -> None:
        self.search_folder_action = self._action(self.tr("Searc&h Folder..."), self._search_folder)
        self.search_folder_action.setToolTip(self.tr("Search the files of a folder"))
        self.search_folder_action.setIcon(icon("find"))
        self.choose_folder_action = self._action(
            self.tr("&Choose Folder to Search..."), self._choose_folder_to_search
        )
        self.choose_folder_action.setIcon(icon("folder"))
        self.read_folder_again_action = self._action(
            self.tr("&Read Folder Again"), self._read_folder_again
        )
        self.read_folder_again_action.setIcon(icon("redo"))
        self.read_folder_again_action.setToolTip(self.tr("Read what has changed in the folder"))
        for action in (self.choose_folder_action, self.read_folder_again_action):
            action.setEnabled(False)  # only while the folder tab is shown

    def _folder_menu_items(self) -> list[tuple[str, QAction | None]]:
        """Only the way in stands in a menu; the tab's own actions are in the palette."""
        return [("file", None), ("file", self.search_folder_action)]

    def update_folder_actions(self) -> None:
        """The tab's own actions work while it is shown, like those of other tabs."""
        tab = self.folder_tab()
        shown = tab is not None and self.pages.currentWidget() is tab
        self.choose_folder_action.setEnabled(shown)
        self.read_folder_again_action.setEnabled(shown and tab.index.folder is not None)

    def folder_tab(self) -> FolderTab | None:
        return next((tab for tab in self.task_tabs if isinstance(tab, FolderTab)), None)

    def search_folder(self) -> FolderTab | None:
        """Show the folder tab, opening it if needed; ``None`` if there can be none."""
        try:
            tab = self._only_tab(FolderTab, "folder")
        except FolderIndexError as exc:
            QMessageBox.critical(self, self.tr("Cannot search a folder"), message_text(exc.args[0]))
            return None
        self.update_folder_actions()
        return tab

    def _search_folder(self) -> None:
        tab = self.search_folder()
        if tab is not None and tab.index.folder is None:
            self._choose_folder_to_search()

    def _choose_folder_to_search(self) -> None:
        tab = self.folder_tab()
        if tab is None:
            return
        chosen = QFileDialog.getExistingDirectory(
            self, self.tr("Choose Folder to Search"), str(tab.index.folder or self._last_directory)
        )
        if chosen:
            tab.use_folder(Path(chosen))
            self.update_folder_actions()

    def _read_folder_again(self) -> None:
        tab = self.folder_tab()
        if tab is not None and tab.index.folder is not None:
            tab.use_folder(tab.index.folder)
