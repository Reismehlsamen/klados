"""Sanger reads of the file and the list of its alignments.

A part of the main window (``MainWindow`` inherits it); its methods use the window's
state as ``self``.
"""

from __future__ import annotations

from PySide6.QtCore import QLocale
from PySide6.QtGui import QAction, QKeySequence

from gui.alignment_history import AlignmentKind, AlignmentTable, SavedAlignment
from gui.icons import icon
from gui.open_files import OpenFile
from gui.panel import EmptyHint, Panel, tool_button
from gui.tabs.sequencing import SequencingTab


class SequencingCommands:
    """Sanger reads of the file and the list of its alignments."""

    def _build_sequencing_actions(self) -> None:
        self.sequencing_action = self._action(
            self.tr("&Sequencing Alignment..."),
            self.show_sequencing_alignment,
            QKeySequence("Ctrl+Shift+L"),
        )
        self.sequencing_action.setToolTip(
            self.tr("Align Sanger reads to this record and show their chromatograms")
        )

    def _sequencing_menu_items(self) -> list[tuple[str, QAction | None]]:
        return [("alignment", self.sequencing_action)]

    def _build_alignments_panel(self) -> None:
        self.alignment_table = AlignmentTable()
        self.alignment_table.doubleClicked.connect(
            lambda index: self.open_saved_alignment(self.alignment_table.entry(index.row()))
        )
        self.open_alignment_action = self._action(
            self.tr("&Open Alignment"),
            lambda: self.open_saved_alignment(self.alignment_table.current_entry()),
        )
        self.open_alignment_action.setIcon(icon("view"))
        self.open_alignment_action.setToolTip(self.tr("Show the chosen alignment again"))
        self.remove_alignment_action = self._action(
            self.tr("&Remove from List"), self._remove_saved_alignment
        )
        self.remove_alignment_action.setIcon(icon("delete"))
        self.remove_alignment_action.setToolTip(self.tr("Take the chosen alignment off the list"))
        self.alignment_table.itemSelectionChanged.connect(self._update_alignment_actions)
        self.alignments_panel = Panel(self.tr("Alignments"), self.alignment_table)
        EmptyHint(
            self.alignment_table,
            self.tr("No alignment made yet while this file was shown."),
            (self.sequencing_action, self.pairwise_action, self.multiple_action),
        )
        self.alignments_panel.add_tool(tool_button(self.open_alignment_action, text=True))
        self.alignments_panel.add_tool(tool_button(self.remove_alignment_action))
        self.alignment_history.changed.connect(self._show_saved_alignments)
        self._show_saved_alignments()

    def _show_saved_alignments(self) -> None:
        entries = self.alignment_history.entries()
        self.alignment_table.show_entries(entries)
        self.alignments_panel.set_info(QLocale().toString(len(entries)))
        self._update_alignment_actions()

    def _update_alignment_actions(self) -> None:
        chosen = self.alignment_table.current_entry() is not None
        self.open_alignment_action.setEnabled(chosen)
        self.remove_alignment_action.setEnabled(chosen)

    def _store_alignments(self, file: OpenFile) -> None:
        try:
            self.alignment_history.store(file)
        except OSError as exc:
            self.statusBar().showMessage(
                self.tr("The alignments could not be kept beside {0}: {1}").format(
                    file.path.name, exc.strerror or str(exc)
                ),
                15_000,
            )

    def _remove_saved_alignment(self) -> None:
        entry = self.alignment_table.current_entry()
        if entry is not None:
            self.alignment_history.remove(entry)

    def open_saved_alignment(self, entry: SavedAlignment | None) -> bool:
        """Show an alignment from the list of the file shown again, in a new tab or its
        window."""
        if entry is None:
            return False
        history = self.alignment_history
        if entry.kind is AlignmentKind.SEQUENCING:
            tab = self.show_sequencing_alignment()
            with history.restoring(entry):
                tab.reads.set_reads(entry.content)
            return True
        if entry.kind is AlignmentKind.PAIRWISE:
            tab = self.show_pairwise_alignment()
            with history.restoring(entry):
                tab.session.show_run(entry.content)
            return True
        window = self.show_multiple_alignment()
        if window.session.running:
            self.statusBar().showMessage(
                self.tr("MAFFT is still running; open the alignment when it is done."), 10_000
            )
            return False
        with history.restoring(entry):
            window.session.open_alignment(entry.content)
        return True

    def show_sequencing_alignment(self) -> SequencingTab:
        """Open a tab that aligns Sanger reads to the record of the file shown."""
        return self.open_task("sequencing", self.current_file)
