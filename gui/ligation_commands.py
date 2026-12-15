"""The classical ligation: the command that opens its dialog, and the way a new construct
becomes a file.

A part of the main window (``MainWindow`` inherits it); its methods use the window's state
as ``self``. The dialog itself is ``gui/ligation_dialog.py``.
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtGui import QAction
from PySide6.QtWidgets import QFileDialog, QMessageBox

from core.io import FileFormat, SequenceFileError, write_file
from core.model import SequenceRecord
from gui.ligation_dialog import LigationDialog


class LigationCommands:
    """Ligate a vector and inserts of the open files to a new construct."""

    def _build_ligation_actions(self) -> None:
        self.ligation_action = self._action(self.tr("&Ligation..."), self._open_ligation)
        self.ligation_action.setToolTip(
            self.tr("Join a cut vector and cut inserts, see the products and the amounts")
        )

    def _ligation_menu_items(self) -> list[tuple[str, QAction | None]]:
        return [("cloning", None), ("cloning", self.ligation_action)]

    def _open_ligation(self) -> None:
        dialog = LigationDialog(self)
        dialog.exec()
        dialog.deleteLater()

    def open_construct(self, record: SequenceRecord) -> bool:
        """Ask where to save a new construct, write it as GenBank and show it in a tab of its
        own. ``False`` if the user cancelled or the file could not be written or read."""
        suggestion = self._last_directory / f"{'_'.join(record.name.split()) or 'construct'}.gb"
        name, _ = QFileDialog.getSaveFileName(
            self,
            self.tr("Save construct as"),
            str(suggestion),
            f"{FileFormat.GENBANK.label} (*{FileFormat.GENBANK.extensions[0]})",
        )
        if not name:
            return False
        path = Path(name)
        if not path.suffix:
            path = path.with_suffix(FileFormat.GENBANK.extensions[0])
        if self.open_files.find(path) is not None:
            QMessageBox.critical(
                self,
                self.tr("Cannot save construct"),
                self.tr(
                    "{0} is open in another tab. Close it there first, then save again."
                ).format(path.name),
            )
            return False
        try:
            result = write_file([record], path, FileFormat.GENBANK)
        except SequenceFileError as error:
            QMessageBox.critical(self, self.tr("Cannot save construct"), str(error))
            return False
        if not self.open_path(result.path):
            return False
        if result.warnings:
            self._show_messages(tuple(result.warnings))
        return True
