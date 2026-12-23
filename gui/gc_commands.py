"""The GC curve: the command that opens the GC content tab (``gui/tabs/gc.py``).

A part of the main window (``MainWindow`` inherits it); its methods use the window's
state as ``self``. A file may have one curve per record, and asking again for a record
that has one shows that tab instead of opening a second: the window and the step are in
the tab itself, so a second curve of the same record would only be the same thing twice.
"""

from __future__ import annotations

from PySide6.QtCore import QLocale
from PySide6.QtGui import QAction

from core.analysis.gc import MIN_WINDOW
from gui.icons import icon
from gui.tabs.gc import GcTab


class GcCommands:
    """GC content along the sequence."""

    def _build_gc_actions(self) -> None:
        self.gc_action = self._action(self.tr("GC &Curve..."), self.show_gc_content)
        self.gc_action.setToolTip(
            self.tr("Show the GC content along the molecule in a sliding window")
        )
        self.gc_action.setIcon(icon("curve"))

    def _gc_menu_items(self) -> list[tuple[str, QAction | None]]:
        return [("sequence", self.gc_action)]

    def why_no_gc_curve(self) -> str | None:
        """Why the command cannot run: no file, or a record too short to measure.

        It reads the records itself, since the window asks while it is still bringing
        itself in line with the file, where ``current_record`` may not hold yet.
        """
        file = self.open_files.current
        records = file.document.records if file is not None else ()
        if not records:
            return self.tr("Open a file first.")
        record = records[min(self.current_index, len(records) - 1)]
        if len(record) < MIN_WINDOW:
            return self.tr("The record is shorter than {0} bases.").format(
                QLocale().toString(MIN_WINDOW)
            )
        return None

    def show_gc_content(self) -> GcTab | None:
        """Open a GC curve on the record shown, or show the one that is already open on it."""
        file = self.open_files.current
        if file is None or self.why_no_gc_curve() is not None:
            return None
        index = self.current_index
        for tab in self.task_tabs:
            if isinstance(tab, GcTab) and tab.source is file and tab.index == index:
                self.show_task(tab)
                return tab
        return self.open_task("gc", file)
