"""The map editor for export.

A part of the main window (``MainWindow`` inherits it); its methods use the window's
state as ``self``. The editor itself is a task tab (``gui/tabs/map_editor.py``).
"""

from __future__ import annotations

from PySide6.QtGui import QAction

from gui.icons import icon
from gui.map_editor_styles import MapStylesDialog
from gui.tabs.map_editor import MapEditorTab, ShownMap


class MapEditorCommands:
    """The map editor for export."""

    def _build_map_editor_actions(self) -> None:
        self.edit_map_action = self._action(
            self.tr("E&dit Map for Export..."), self.show_map_editor
        )
        self.edit_map_action.setToolTip(
            self.tr("Change colors, labels and more in the picture of the map, then export it")
        )
        self.edit_map_action.setIcon(icon("edit"))
        self.map_styles_action = self._action(self.tr("Map St&yles..."), self.show_map_styles)
        self.map_styles_action.setToolTip(
            self.tr("Share, import and rename the styles of the map editor")
        )
        self.map_styles_action.setIcon(icon("style"))

    def _map_editor_menu_items(self) -> list[tuple[str, QAction | None]]:
        return [("file", None), ("file", self.edit_map_action), ("file", self.map_styles_action)]

    def show_map_styles(self) -> MapStylesDialog:
        """Show the styles of the map editor in the Manage tab, read anew."""
        self.map_styles.reload()
        return self.show_manage("map_styles")

    def show_map_editor(self) -> MapEditorTab | None:
        """Show the tab that edits the picture of the current file's map, opened the
        first time; ``None`` without a file."""
        file = self.open_files.current
        if file is None:
            return None
        for tab in self.task_tabs:
            if isinstance(tab, MapEditorTab) and tab.source is file:
                self.show_task(tab)
                return tab
        return self.open_task("map_editor", file)

    def _refresh_map_editor(self) -> None:
        for tab in self.task_tabs:
            if isinstance(tab, MapEditorTab):
                tab.refresh()

    def _shown_map(self) -> ShownMap | None:
        view = self.map_view
        if self.document is None or view.record is None or view.record is not self.current_record:
            return None
        return ShownMap(
            self.document,
            self.current_index,
            view.record,
            view.mode,
            view.cut_sites,
            view.orfs,
            view.primer_sites,
            view.font(),
        )
