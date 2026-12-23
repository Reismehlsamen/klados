"""Annotating and converting a whole folder: the command that opens its dialog.

A part of the main window (``MainWindow`` inherits it); its methods use the window's state
as ``self``. The dialog is ``gui/batch_dialog.py``, the run itself ``core/batch.py``.
"""

from __future__ import annotations

from PySide6.QtGui import QAction

from gui.batch_dialog import BatchDialog


class BatchCommands:
    """Work through every sequence file of a folder at once."""

    def _build_batch_actions(self) -> None:
        self.batch_action = self._action(
            self.tr("Annotate or Convert Fol&der..."), self._annotate_batch
        )
        self.batch_action.setToolTip(
            self.tr(
                "Annotate every sequence file of a folder from your libraries, or write "
                "them all in one format"
            )
        )

    def _batch_menu_items(self) -> list[tuple[str, QAction | None]]:
        return [("file", None), ("file", self.batch_action)]

    def _annotate_batch(self) -> None:
        """Ask for a folder and what to do with it; no file has to be open for that."""
        problems = self.libraries.problems()
        if problems:
            self._show_messages(tuple(problems))
        dialog = BatchDialog(
            self.libraries.searchable(),
            start=self._last_directory,
            open_paths=[file.document.path for file in self.open_files.files],
            unsaved_paths=[
                file.document.path for file in self.open_files.files if file.document.is_modified()
            ],
            parent=self,
        )
        dialog.exec()
        folder = dialog.folder()
        if folder is not None:
            self._last_directory = folder
        written = [outcome for outcome in dialog.outcomes() if outcome.written is not None]
        if written:
            self.statusBar().showMessage(self.tr("%n file(s) written", "", len(written)), 10_000)
        dialog.deleteLater()
