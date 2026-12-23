"""Codon optimisation: the command that opens its dialog.

A part of the main window (``MainWindow`` inherits it); its methods use the window's state
as ``self``. The dialog itself is ``gui/codon_dialog.py``, and the proposal becomes a file
through ``open_new_file``.
"""

from __future__ import annotations

from PySide6.QtGui import QAction

try:
    from gui.codon_dialog import CodonDialog
except ModuleNotFoundError:  # left out of the public release while its patent status is open
    CodonDialog = None


class CodonCommands:
    """Rewrite the codons of a coding sequence of the record shown for an expression host."""

    def _build_codon_actions(self) -> None:
        self.codon_action = self._action(self.tr("&Optimise Codons..."), self._open_codon)
        self.codon_action.setToolTip(
            self.tr("Rewrite a coding sequence for an expression host, protein unchanged")
        )
        self.codon_action.setEnabled(False)
        self.codon_action.setVisible(CodonDialog is not None)

    def _codon_menu_items(self) -> list[tuple[str, QAction | None]]:
        return [("cloning", self.codon_action)]

    def _why_no_codons(self) -> str:
        if self.current_record is None:
            return self.tr("Open a file first.")
        return self.tr("This record has no coding sequence to rewrite.")

    def _open_codon(self) -> None:
        if self.current_record is None or CodonDialog is None:
            return
        dialog = CodonDialog(self)
        dialog.exec()
        dialog.deleteLater()
