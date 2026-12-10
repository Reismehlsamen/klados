"""The pairwise alignment.

A part of the main window (``MainWindow`` inherits it); its methods use the window's
state as ``self``.
"""

from __future__ import annotations

from PySide6.QtGui import QAction, QKeySequence

from gui.tabs.pairwise import PairwiseTab


class PairwiseCommands:
    """The pairwise alignment."""

    def _build_pairwise_actions(self) -> None:
        self.pairwise_action = self._action(
            self.tr("&Pairwise Alignment..."),
            self.show_pairwise_alignment,
            QKeySequence("Ctrl+Shift+W"),
        )
        self.pairwise_action.setToolTip(
            self.tr("Align two sequences, DNA or protein: records, features, files")
        )

    def _pairwise_menu_items(self) -> list[tuple[str, QAction | None]]:
        return [("alignment", self.pairwise_action)]

    def show_pairwise_alignment(self) -> PairwiseTab:
        """Open a tab that aligns two sequences, on the file shown (or none)."""
        return self.open_task("pairwise", self.current_file)
