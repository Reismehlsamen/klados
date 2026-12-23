"""The management tab: enzyme sets, ladders, feature libraries, the primer list,
polymerase profiles and the styles of the map editor on one page, the category chosen on
the left as in the settings.

Each category is the management window it was before (``gui/manage_frame.py``), shown as
a page of the tab. Every change there is saved at once, so the tab holds nothing unsaved.
It works on no file and is open at most once (``LibraryCommands.show_manage``).
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6.QtCore import QCoreApplication
from PySide6.QtWidgets import QStackedWidget

from core.analysis import rebase_enzymes
from gui.enzyme_dialogs import EnzymeSetsDialog
from gui.ladder_dialogs import LaddersDialog
from gui.library_dialogs import LibraryDialog
from gui.manage_frame import ManageDialog, embed
from gui.map_editor_styles import MapStylesDialog
from gui.polymerase_dialogs import ProfilesDialog
from gui.primer_manage import PrimersDialog
from gui.settings_dialog import add_category, category_list
from gui.tabs.base import TaskTab

if TYPE_CHECKING:
    from gui.main_window import MainWindow
    from gui.open_files import OpenFile


def title() -> str:
    return QCoreApplication.translate("ManageTab", "Manage")


class ManageTab(TaskTab):
    """The management pages, one in front; :meth:`show_category` picks it."""

    def __init__(self, window: MainWindow, source: OpenFile | None) -> None:
        super().__init__(window, source, title)
        self.pages: dict[str, ManageDialog] = {
            "enzyme_sets": EnzymeSetsDialog(window.enzyme_sets, rebase_enzymes().enzymes, self),
            "ladders": LaddersDialog(window.ladders, self),
            "libraries": LibraryDialog(window.libraries, self),
            "primers": PrimersDialog(window, self),
            "profiles": ProfilesDialog(window.polymerases, self),
            "map_styles": MapStylesDialog(window.map_styles, self),
        }
        self.categories = category_list()
        self.stack = QStackedWidget()
        for page in self.pages.values():
            add_category(self.categories, page.windowTitle())
            self.stack.addWidget(embed(page))
        self.categories.currentRowChanged.connect(self._show_row)
        self.categories.setCurrentRow(0)
        self.content_layout.addWidget(self.stack)

    def _show_row(self, row: int) -> None:
        # One list of categories, on the sheet of the page in front as in the settings.
        # Moving hides it for a moment, which hands its focus on: take it back.
        focused = self.categories.hasFocus()
        page = self.stack.widget(row)
        page.put_left(self.categories)
        self.stack.setCurrentWidget(page)
        if focused:
            self.categories.setFocus()

    def show_category(self, key: str) -> ManageDialog:
        """Bring a category to the front: ``enzyme_sets``, ``ladders``, ``libraries``,
        ``primers``, ``profiles`` or ``map_styles``."""
        self.categories.setCurrentRow(list(self.pages).index(key))
        return self.pages[key]
