"""The page of the primer list under Manage: every primer of the lab's list, what it is,
and where it binds in the files that are open.

The list and every change to it belong to ``PrimerLibrary`` (``gui/primers.py``) and to
the actions of the main window, which this page calls: there is no second way of making,
changing or deleting a primer. Import and export are a CSV of the whole list
(``core/io/primers.py``).

The table of panel C answers "which primers bind in the record on screen"; this page
answers it the other way round, one primer across all open files. It does so only when it
is asked to, because every open file is indexed for it, and it drops the answer as soon as
anything it was read off changes: the list, the open files, or the record one of them
shows.
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import TYPE_CHECKING

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication, QFileDialog, QLabel, QPushButton, QWidget

from core.analysis import RecordKind
from core.analysis.primer import BindingSite, is_degenerate, melting_temperature
from core.io import SequenceFileError
from gui.dialog_frame import hint, section
from gui.i18n import message_text
from gui.manage_frame import ManageDialog
from gui.primer_style import sites_text, tm_text
from gui.primers import binding_in_records
from gui.sequence_paint import sequence_font
from gui.spacing import SPACE_S

if TYPE_CHECKING:
    from gui.main_window import MainWindow


class PrimersDialog(ManageDialog):
    """The lab's primer list: all primers, with where each binds in the open files."""

    def __init__(self, window: MainWindow, parent: QWidget | None = None) -> None:
        super().__init__(
            self.tr("Primers"),
            parent,
            help=self.tr(
                "The lab's primer list, a FASTA file that every change is written to at "
                "once. Import and export read and write a CSV with the columns name, "
                "sequence and description; a row that is no primer is left out with a "
                "note; a row that is one is added to the list, which import never "
                "replaces. Check Open Files looks for every primer of the list in the "
                "record each open file shows."
            ),
            folder=window.primer_library.path.parent,
            size=(820, 520),
        )
        self._window = window
        #: Per primer the open files it binds in, None while nothing has been checked.
        self._binding: list[list[tuple[str, tuple[BindingSite, ...]]]] | None = None
        self._files_checked = 0

        self.new_button = self.tool("add", self.tr("New Primer"), window.new_primer)
        self.edit_button = self.tool("edit", self.tr("Edit"), self._edit)
        self.delete_button = self.tool("delete", self.tr("Delete"), self._delete)
        self.tool_gap()
        self.import_button = self.tool("open", self.tr("Import CSV"), self._import)
        self.export_button = self.tool("export", self.tr("Export CSV"), self._export)

        self.description_label = hint()
        self.description_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.sequence_label = _plain_label()
        self.sequence_label.setFont(sequence_font())
        self.check_button = QPushButton(self.tr("Check Open Files"))
        self.check_button.setToolTip(
            self.tr("Look for every primer of the list in the open files")
        )
        self.check_button.clicked.connect(self.check_open_files)
        self.binding_label = _plain_label()
        self.details_layout.addWidget(self.description_label)
        self.details_layout.addSpacing(SPACE_S)
        self.details_layout.addWidget(self.sequence_label)
        self.details_layout.addWidget(section(self.tr("Where it binds")))
        self.details_layout.addWidget(self.check_button, alignment=Qt.AlignmentFlag.AlignLeft)
        self.details_layout.addWidget(self.binding_label)
        self.details_layout.addStretch(1)

        self.list.itemDoubleClicked.connect(lambda _item: self._edit())
        window.primer_library.changed.connect(self._fill)
        window.open_files.changed.connect(self._forget_binding)
        # Another record of the same file is no change to the open files, but to what was
        # looked in; the analysis is re-run for every record shown.
        window.analysis.changed.connect(self._forget_binding)
        self._fill()

    # ------------------------------------------------------------------ the list

    def current_index(self) -> int | None:
        """Where the primer chosen stands in the primer list, or None."""
        data = self.current_data()
        return data if isinstance(data, int) else None

    def select_index(self, index: int) -> bool:
        return self.select_data(index)

    def _fill(self) -> None:
        primers = self._window.primer_list()
        self._binding = None  # the places in the list have moved
        self.fill_list((primer.name, index) for index, primer in enumerate(primers))

    def show_current(self) -> None:
        primers = self._window.primer_list()
        index = self.current_index()
        if index is None or index >= len(primers):
            self.show_heading("")
            self.description_label.setText(
                self.tr("No primer in the list yet.") if not primers else ""
            )
            self.sequence_label.clear()
            self.binding_label.clear()
            self.edit_button.setEnabled(False)
            self.delete_button.setEnabled(False)
            return
        primer = primers[index]
        tm = (
            None
            if is_degenerate(primer.sequence)
            else melting_temperature(primer.sequence, self._window.primer_conditions)
        )
        self.show_heading(primer.name, [self.tr("{0} nt").format(len(primer)), tm_text(tm)])
        self.description_label.setText(primer.description)
        self.sequence_label.setText(primer.sequence)
        self.binding_label.setText(self._binding_text(index))
        self.edit_button.setEnabled(True)
        self.delete_button.setEnabled(True)

    # ------------------------------------------------------------------ the primers

    def _edit(self) -> None:
        index = self.current_index()
        if index is not None:
            self._window.edit_primer(index)

    def _delete(self) -> None:
        index = self.current_index()
        if index is not None:
            self._window.delete_primer(index)

    def _import(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self, self.tr("Import Primers"), "", self.tr("CSV files (*.csv);;All files (*)")
        )
        if path:
            added = self._try(lambda: self._window.import_primers_csv(Path(path)))
            if added is not None:
                # Import adds; without a word, a list imported twice just looks doubled.
                self.set_message(self.tr("%n primer(s) added to the list.", "", added))

    def _export(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, self.tr("Export Primers"), "Primers.csv", self.tr("CSV files (*.csv)")
        )
        if path:
            self._try(lambda: self._window.export_primers_csv(Path(path)))

    def _try(self, change: Callable[[], int | None]) -> int | None:
        """Run a change on the list; None if it failed, with the reason in the footer."""
        self.set_message("")
        try:
            return change()
        except SequenceFileError as exc:
            self.set_message(message_text(exc), warning=True)
            return None

    # ------------------------------------------------------------------ binding sites

    def check_open_files(self) -> None:
        """Where every primer of the list binds in the record each open file shows."""
        window = self._window
        records = []
        current = window.open_files.current
        for file in window.open_files.files:
            # A file notes which record it shows only when it is left: ask the window
            # itself for the one in front, or a record just picked would not be the one.
            index = window.current_index if file is current else file.record_index
            if window.record_kind_of(file, index).kind is RecordKind.SEQUENCE:
                record = file.document.records[index]
                records.append((file.path.name or record.name, record))
        self._files_checked = len(records)
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            self._binding = binding_in_records(records, window.primer_list(), window.binding_rules)
        finally:
            QApplication.restoreOverrideCursor()
        self.show_current()

    def _binding_text(self, index: int) -> str:
        if self._binding is None:
            return ""
        if not self._files_checked:
            return self.tr("No file to look in.")
        hits = self._binding[index] if index < len(self._binding) else []
        if not hits:
            return self.tr("Binds in none of the open files.")
        return "\n".join(f"{label}: {sites_text(sites)}" for label, sites in hits)

    def _forget_binding(self) -> None:
        # Another file, another record or an edit: what was found no longer holds.
        if self._binding is not None:
            self._binding = None
            self.show_current()


def _plain_label() -> QLabel:
    label = QLabel()
    label.setTextFormat(Qt.TextFormat.PlainText)
    label.setWordWrap(True)
    label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
    return label
