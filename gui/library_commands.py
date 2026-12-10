"""Enzyme sets, ladders, feature libraries and the settings, each a tab of its own kind
that is open at most once (``gui/tabs/manage.py``, ``gui/tabs/settings.py``).

A part of the main window (``MainWindow`` inherits it); its methods use the window's
state as ``self``.
"""

from __future__ import annotations

from PySide6.QtGui import QAction

from gui.icons import icon
from gui.manage_frame import ManageDialog
from gui.tabs.base import TaskTab
from gui.tabs.manage import ManageTab
from gui.tabs.settings import SettingsTab


class LibraryCommands:
    """Enzyme sets, ladders, feature libraries and the settings."""

    def _build_library_actions(self) -> None:
        self.manage_libraries_action = self._action(
            self.tr("Feature L&ibraries..."), self._manage_libraries
        )
        self.enzyme_sets_action = self._action(self.tr("Enzyme Se&ts..."), self._manage_enzyme_sets)
        self.enzyme_sets_action.setToolTip(self.tr("Make and change your own enzyme sets"))
        self.ladders_action = self._action(self.tr("&Ladders..."), self._manage_ladders)
        self.ladders_action.setToolTip(self.tr("Look at the ladders and add your own"))
        self.settings_action = self._action(self.tr("Se&ttings..."), self._edit_settings)
        self.settings_action.setMenuRole(QAction.MenuRole.PreferencesRole)
        self.enzyme_sets_action.setIcon(icon("sets"))
        self.ladders_action.setIcon(icon("ladder"))
        self.manage_libraries_action.setIcon(icon("library"))
        self.settings_action.setIcon(icon("settings"))

    def _library_menu_items(self) -> list[tuple[str, QAction | None]]:
        return [
            ("edit", None),
            ("edit", self.settings_action),
            ("sequence", None),
            ("sequence", self.enzyme_sets_action),
            ("sequence", self.ladders_action),
            ("sequence", self.manage_libraries_action),
        ]

    def _only_tab(self, kind: type[TaskTab], key: str) -> TaskTab:
        """Show the tab of a kind that is open at most once, opening it if needed."""
        tab = next((tab for tab in self.task_tabs if isinstance(tab, kind)), None)
        if tab is None:
            return self.open_task(key, None)
        self.show_task(tab)
        return tab

    def show_manage(self, category: str) -> ManageDialog:
        """Show the management tab at a category (see ``ManageTab.show_category``)."""
        return self._only_tab(ManageTab, "manage").show_category(category)

    def show_settings(self) -> SettingsTab:
        return self._only_tab(SettingsTab, "settings")

    def _manage_enzyme_sets(self) -> None:
        self.enzyme_sets.reload()
        self.show_manage("enzyme_sets")
        problems = self.enzyme_sets.problems()
        if problems:
            self._show_messages(tuple(problems))

    def _manage_libraries(self) -> None:
        self.libraries.reload()
        self.show_manage("libraries")

    def _manage_ladders(self) -> None:
        self.ladders.reload()
        self.show_manage("ladders")
        problems = self.ladders.problems()
        if problems:
            self._show_messages(tuple(problems))

    def _edit_settings(self) -> None:
        self.show_settings()
