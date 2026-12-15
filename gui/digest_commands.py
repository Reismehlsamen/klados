"""The virtual digest: the command that opens a digest tab, the gel's export and print and
the ladders the gel loads by itself.

A part of the main window (``MainWindow`` inherits it); its methods use the window's
state as ``self``. The digest itself, its lanes and its ladder, is a task tab
(``gui/tabs/digest.py``).
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

from PySide6.QtGui import QAction, QKeySequence
from PySide6.QtWidgets import QFileDialog, QMessageBox

from core.analysis import LadderDefaults
from gui.commands import SEPARATOR
from gui.icons import icon
from gui.settings import ladder_defaults, save_ladder_defaults
from gui.tabs.digest import DigestTab, ask_for_lanes, digest_title


class DigestCommands:
    """The virtual digest: opening it, exporting and printing the gel."""

    def _build_digest_actions(self) -> None:
        self.digest_action = self._action(
            self.tr("Virtual &Digest..."), self._open_digest, QKeySequence("Ctrl+Shift+D")
        )
        self.digest_action.setToolTip(self.tr("Cut with enzymes of your choice and show the gel"))
        self.export_gel_action = self._action(
            self.tr("Export &Gel..."), self._choose_and_export_gel
        )
        self.export_gel_action.setToolTip(self.tr("Export the gel as PNG, SVG or PDF"))
        # Ctrl+P prints the gel while a digest tab is shown (TaskTab.print_contents).
        self.print_gel_action = self._action(self.tr("Print &Gel..."), self._choose_and_print_gel)
        self.print_gel_action.setToolTip(self.tr("Print the gel with its legend"))
        self.print_gel_action.setIcon(icon("print"))
        self.digest_action.setIcon(icon("gel"))
        self.export_gel_action.setIcon(icon("export"))
        # The buttons of a digest tab's lanes: they act on the digest tab in front.
        self.digest_enzymes_action = self._action(
            self.tr("Choose &Enzymes..."), lambda: self._with_shown_digest(DigestTab.choose_enzymes)
        )
        self.digest_enzymes_action.setToolTip(
            self.tr("Pick enzymes; the gel gets a lane for each and one for all together")
        )
        self.add_lane_action = self._action(
            self.tr("&Add Lane..."), lambda: self._with_shown_digest(DigestTab.ask_for_lane)
        )
        self.add_lane_action.setToolTip(self.tr("Add a lane with its own enzymes"))
        self.edit_lane_action = self._action(
            self.tr("&Edit Lane..."), lambda: self._with_shown_digest(DigestTab.edit_current_lane)
        )
        self.edit_lane_action.setToolTip(self.tr("Change the enzymes of the selected lane"))
        self.remove_lane_action = self._action(
            self.tr("&Remove Lane"), lambda: self._with_shown_digest(DigestTab.remove_current_lane)
        )
        self.remove_lane_action.setToolTip(self.tr("Remove the selected lane"))
        self.add_lane_action.setIcon(icon("add"))
        self.edit_lane_action.setIcon(icon("edit"))
        self.remove_lane_action.setIcon(icon("delete"))
        self.update_digest_actions()

    def _digest_menu_items(self) -> list[tuple[str, QAction | None]]:
        return [
            ("file", None),
            ("file", self.export_gel_action),
            ("file", self.print_gel_action),
            ("sequence", None),
            ("sequence", self.digest_action),
        ]

    def ladder_defaults(self) -> LadderDefaults:
        """Which ladders the gel loads by itself, by the size of the fragments on it."""
        return ladder_defaults()

    def set_ladder_defaults(self, defaults: LadderDefaults) -> None:
        """Change which ladders the gel loads by itself. Kept for the next session."""
        save_ladder_defaults(defaults)
        for tab in self.task_tabs:
            if isinstance(tab, DigestTab):
                tab.show_gel()

    def _register_digest_commands(self) -> None:
        """Put the lane commands in the palette, under "Digest"."""
        for action in self._lane_actions():
            self.commands.register(
                action, f"{digest_title()}{SEPARATOR}{action.iconText()}", self._why_no_digest
            )

    def _lane_actions(self) -> tuple[QAction, ...]:
        return (
            self.digest_enzymes_action,
            self.add_lane_action,
            self.edit_lane_action,
            self.remove_lane_action,
        )

    def _why_no_digest(self) -> str | None:
        if isinstance(self._shown_task, DigestTab):
            return None
        return self.tr("Show a digest first.")

    def _with_shown_digest(self, method: Callable[[DigestTab], object]) -> None:
        if isinstance(self._shown_task, DigestTab):
            method(self._shown_task)

    def update_digest_actions(self) -> None:
        """The gel and lane commands act on the digest tab in front; without one, or
        without what they need there, they are off."""
        tab = self._shown_task
        shown = isinstance(tab, DigestTab)
        has_gel = shown and bool(tab.gel.lanes)
        can_cut = shown and tab.cuts_apply
        has_lane = can_cut and tab.current_lane() is not None
        can_remove = has_lane or (can_cut and tab.current_pcr_lane() is not None)
        self.export_gel_action.setEnabled(has_gel)
        self.print_gel_action.setEnabled(has_gel)
        self.digest_enzymes_action.setEnabled(can_cut)
        self.add_lane_action.setEnabled(can_cut)
        self.edit_lane_action.setEnabled(has_lane)
        self.remove_lane_action.setEnabled(can_remove)

    def _open_digest(self) -> None:
        """Show the digest tab of the record shown; without one, ask for the enzymes and
        open one. A record that cannot be cut gets a tab that says why."""
        file = self.open_files.current
        if file is None:
            return
        for tab in self.task_tabs:
            if (
                isinstance(tab, DigestTab)
                and tab.source is file
                and tab.index == self.current_index
            ):
                self.show_task(tab)
                return
        lanes = []
        if self.analysis.cuts_apply:
            row = self.enzyme_view.currentIndex().row()
            chosen = []
            if 0 <= row < self.enzyme_model.rowCount():
                chosen = [self.enzyme_model.enzyme(row).name]
            lanes = ask_for_lanes(
                self,
                self.enzyme_cut_counts(),
                self.tr("Choose Enzymes"),
                chosen,
                propose=True,
                action=self.tr("Digest"),
            )
            if lanes is None:
                return
        self.open_task("digest", file).set_lanes(lanes)

    def _choose_and_export_gel(self) -> None:
        tab = self._shown_task
        if not isinstance(tab, DigestTab) or not tab.gel.lanes:
            return
        filters = {
            self.tr("PNG image (*.png)"): ".png",
            self.tr("SVG drawing (*.svg)"): ".svg",
            self.tr("PDF document (*.pdf)"): ".pdf",
        }
        name = "_".join(tab.record.name.split()) or "digest"
        suggestion = self._last_directory / f"{name}_gel.png"
        name, chosen = QFileDialog.getSaveFileName(
            self, self.tr("Export gel"), str(suggestion), ";;".join(filters)
        )
        if not name:
            return
        path = Path(name)
        if path.suffix.lower() not in filters.values():
            path = path.with_name(path.name + filters.get(chosen, ".png"))
        try:
            tab.gel.export(path)
        except OSError as exc:
            QMessageBox.critical(self, self.tr("Cannot export gel"), str(exc))
            return
        self._last_directory = path.parent
        self.statusBar().showMessage(self.tr("Exported {0}").format(str(path)), 10_000)

    def _choose_and_print_gel(self) -> None:
        self._with_shown_digest(DigestTab.print_contents)
