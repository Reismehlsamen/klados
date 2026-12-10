"""The multiple alignment: the command that opens its tab, and the commands that act on
that tab while it is shown (``gui/tabs/multiple.py``), so that the palette lists them.

A part of the main window (``MainWindow`` inherits it); its methods use the window's
state as ``self``.
"""

from __future__ import annotations

from collections.abc import Callable

from PySide6.QtGui import QAction, QKeySequence

from gui.commands import SEPARATOR
from gui.icons import icon
from gui.tabs.multiple import MultipleTab, title


class MultipleCommands:
    """The multiple alignment."""

    def _build_multiple_actions(self) -> None:
        self.multiple_action = self._action(
            self.tr("&Multiple Alignment..."),
            self.show_multiple_alignment,
            QKeySequence("Ctrl+Shift+M"),
        )
        self.multiple_action.setToolTip(self.tr("Align many sequences with MAFFT"))
        self.multiple_align_action = self._action(
            self.tr("&Align"),
            lambda: self._with_shown_multiple(MultipleTab.align),
            QKeySequence("Ctrl+Return"),
        )
        self.multiple_align_action.setToolTip(self.tr("Align the sequences with MAFFT"))
        self.multiple_open_action = self._action(
            self.tr("&Open Alignment..."),
            lambda: self._with_shown_multiple(MultipleTab.choose_and_open),
        )
        self.multiple_open_action.setToolTip(
            self.tr("Show an alignment from a FASTA or Clustal file, with its gaps")
        )
        self.multiple_export_action = self._action(
            self.tr("&Export Alignment..."),
            lambda: self._with_shown_multiple(MultipleTab.choose_and_export),
        )
        self.multiple_export_action.setToolTip(
            self.tr("Save as FASTA or Clustal, or what is in view as PNG, SVG or PDF")
        )
        self.mafft_program_action = self._action(
            self.tr("MAFFT &Program..."),
            lambda: self._with_shown_multiple(MultipleTab.choose_program),
        )
        self.mafft_program_action.setToolTip(self.tr("Choose the MAFFT program to align with"))
        for action, name in (
            (self.multiple_align_action, "next"),
            (self.multiple_open_action, "open"),
            (self.multiple_export_action, "export"),
        ):
            action.setIcon(icon(name))
        self.update_multiple_actions()

    def _multiple_menu_items(self) -> list[tuple[str, QAction | None]]:
        return [("alignment", self.multiple_action)]

    def show_multiple_alignment(self) -> MultipleTab:
        """Show the multiple alignment, open at most once, on the file shown if there is
        one: the tab follows the file it was last opened from, as the window it replaces
        followed the file shown."""
        file = self.current_file
        tab = next((tab for tab in self.task_tabs if isinstance(tab, MultipleTab)), None)
        if tab is None:
            return self.open_task("multiple", file)
        if file is not None:
            tab.follow(file)
        self.show_task(tab)
        return tab

    def _register_multiple_commands(self) -> None:
        """Put the commands of the tab in the palette, under "Multiple Alignment"."""
        for action in self._multiple_tab_actions():
            self.commands.register(
                action, f"{title()}{SEPARATOR}{action.iconText()}", self._why_no_multiple
            )

    def _multiple_tab_actions(self) -> tuple[QAction, ...]:
        return (
            self.multiple_align_action,
            self.multiple_open_action,
            self.multiple_export_action,
            self.mafft_program_action,
        )

    def _why_no_multiple(self) -> str | None:
        if isinstance(self._shown_task, MultipleTab):
            return None
        return self.tr("Show the multiple alignment first.")

    def _with_shown_multiple(self, method: Callable[[MultipleTab], object]) -> None:
        if isinstance(self._shown_task, MultipleTab):
            method(self._shown_task)

    def update_multiple_actions(self) -> None:
        """The commands act on the multiple alignment in front; without it, or while MAFFT
        runs, they are off."""
        tab = self._shown_task
        shown = isinstance(tab, MultipleTab)
        idle = shown and not tab.session.running
        self.multiple_align_action.setEnabled(idle)
        self.multiple_open_action.setEnabled(idle)
        self.multiple_export_action.setEnabled(idle and tab.session.result is not None)
        self.mafft_program_action.setEnabled(shown)
