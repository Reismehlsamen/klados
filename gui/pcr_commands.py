"""The PCR simulation: the command that opens its dialog, and the gel lane for a primer pair.

A part of the main window (``MainWindow`` inherits it); its methods use the window's state
as ``self``. The dialog is ``gui/pcr_dialog.py``, the lanes belong to the digest tab.
"""

from __future__ import annotations

from PySide6.QtGui import QAction, QKeySequence

from core.model import Primer
from gui.pcr_dialog import PcrDialog
from gui.tabs.digest import DigestTab


class PcrCommands:
    """Simulate a PCR of two primers on the record shown."""

    def _build_pcr_actions(self) -> None:
        self.pcr_action = self._action(
            self.tr("Simulate PC&R..."), self._open_pcr, QKeySequence("Ctrl+Shift+R")
        )
        self.pcr_action.setToolTip(
            self.tr("See the products two primers make, overhangs included, and run them on a gel")
        )

    def _pcr_menu_items(self) -> list[tuple[str, QAction | None]]:
        return [("cloning", self.pcr_action)]

    def _open_pcr(self) -> None:
        if self.current_record is None:
            return
        dialog = PcrDialog(self)
        dialog.exec()
        dialog.deleteLater()

    def add_pcr_lane(self, first: Primer, second: Primer) -> None:
        """Run the products of two primers on the record shown next to its digests, in the
        digest tab of this record (opened without lanes if there is none)."""
        file = self.open_files.current
        if file is None:
            self.statusBar().showMessage(self.tr("Show a file first."), 10_000)
            return
        tab = next(
            (
                tab
                for tab in self.task_tabs
                if isinstance(tab, DigestTab)
                and tab.source is file
                and tab.index == self.current_index
            ),
            None,
        )
        if tab is None:
            tab = self.open_task("digest", file)
            tab.set_lanes([])
        else:
            self.show_task(tab)
        tab.add_pcr_lane(first, second)
