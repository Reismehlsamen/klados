"""Annotating and converting a whole folder of sequence files.

Four steps: the folder, what to do, where the result goes, and the report. The work is
``core.batch.process_files``; this dialog collects the settings, drives its generator so
that progress shows and Cancel works, and lists what happened to each file.

Where the result goes is a decision of its own step, and the footer says which it will be
before the run starts: writing back into the files cannot be undone.
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

from PySide6.QtCore import QLocale, Qt
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QComboBox,
    QFileDialog,
    QHBoxLayout,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QProgressDialog,
    QPushButton,
    QRadioButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QWidget,
)

from core.annotation import (
    DEFAULT_MIN_COVERAGE,
    DEFAULT_MIN_IDENTITY,
    LOWEST_MIN_IDENTITY,
    FeatureLibrary,
)
from core.batch import FileOutcome, process_files, readable_files, target_path
from core.io import FileFormat, format_for_suffix, writable_formats
from gui.dialog_frame import StepDialog, form_layout, hint, page, section
from gui.i18n import message_text
from gui.settings import remember_size
from gui.spacing import SPACE_S
from gui.table_style import size_columns, style_table

# How many skipped file names the line under the list spells out (lupdate reads "#:").
NAMED_SKIPPED = 6


def _table(columns: Sequence[str]) -> QTableWidget:
    table = QTableWidget(0, len(columns))
    table.setHorizontalHeaderLabels(list(columns))
    style_table(table)
    return table


def _row(table: QTableWidget, texts: Sequence[str], *, numbers: Sequence[int] = ()) -> None:
    row = table.rowCount()
    table.insertRow(row)
    for column, text in enumerate(texts):
        item = QTableWidgetItem(text)
        item.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable)
        if column in numbers:
            item.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        table.setItem(row, column, item)


def _browse_row(field: QLineEdit, button: QPushButton) -> QHBoxLayout:
    row = QHBoxLayout()
    row.setSpacing(SPACE_S)
    row.addWidget(field, 1)
    row.addWidget(button)
    return row


def _exists(path: Path) -> bool:
    """Whether a file is there; a folder that cannot be looked into counts as empty."""
    try:
        return path.exists()
    except OSError:  # the run names the reason per file
        return False


class BatchDialog(StepDialog):
    """Annotate and convert every sequence file of a folder.

    ``libraries`` are the libraries to offer, ``open_paths`` the files open in Klados:
    they are left out of a run that writes back into the files, because the tab would
    still hold the older version and overwrite the result when it is saved.
    """

    FOLDER, WHAT, WHERE, REPORT = range(4)

    def __init__(
        self,
        libraries: Sequence[FeatureLibrary],
        *,
        start: Path,
        open_paths: Sequence[Path] = (),
        unsaved_paths: Sequence[Path] = (),
        parent: QWidget | None = None,
    ) -> None:
        super().__init__(self.tr("Annotate or Convert a Folder"), parent)
        self._libraries = list(libraries)
        self._open_paths = {path.resolve() for path in open_paths}
        self._unsaved_paths = {path.resolve() for path in unsaved_paths}
        self._folder: Path | None = None
        self._files: list[Path] = []
        self._outcomes: list[FileOutcome] = []
        self._formats = list(writable_formats())

        self._build_folder_step(start)
        self._build_what_step()
        self._build_where_step()
        self._build_report_step()
        self.resize(820, 560)
        remember_size(self)

    # ------------------------------------------------------------------ the pages

    def _build_folder_step(self, start: Path) -> None:
        self.folder_field = QLineEdit(str(start))
        self.folder_field.setReadOnly(True)
        browse = QPushButton(self.tr("Browse..."))
        browse.setAutoDefault(False)
        browse.clicked.connect(self._choose_folder)
        self.file_table = _table([self.tr("File"), self.tr("Format")])
        self.skipped_label = hint()
        self.skipped_label.setWordWrap(True)

        folder_page, layout = page(section(self.tr("Folder")))
        layout.addLayout(_browse_row(self.folder_field, browse))
        layout.addWidget(self.file_table, 1)
        layout.addWidget(self.skipped_label)
        self.add_step(
            self.tr("Folder"),
            folder_page,
            help=self.tr(
                "Every file of the folder whose name ends in a format Klados reads is listed: "
                "GenBank, FASTA, EMBL, SnapGene, Clone Manager, ABI chromatograms and plain "
                "sequence text. Files in subfolders are not touched."
            ),
        )

    def _build_what_step(self) -> None:
        self.annotate_box = QCheckBox(self.tr("Annotate from feature libraries"))
        self.annotate_box.setChecked(True)
        self.annotate_box.toggled.connect(self._update_what)
        self.library_list = QListWidget()
        locale = QLocale()
        for library in self._libraries:
            item = QListWidgetItem(
                self.tr("{0} ({1} entries)").format(library.name, locale.toString(len(library)))
            )
            item.setFlags(item.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            item.setCheckState(Qt.CheckState.Checked)
            self.library_list.addItem(item)
        self.library_list.setMaximumWidth(420)
        rows = min(max(self.library_list.count(), 3), 6)
        self.library_list.setFixedHeight(
            rows * max(self.library_list.sizeHintForRow(0), 1)
            + 2 * self.library_list.frameWidth()
            + 4
        )

        self.identity_spin = QSpinBox()
        self.identity_spin.setRange(round(LOWEST_MIN_IDENTITY * 100), 100)
        self.identity_spin.setValue(round(DEFAULT_MIN_IDENTITY * 100))
        self.identity_spin.setSuffix(" %")
        self.coverage_spin = QSpinBox()
        self.coverage_spin.setRange(50, 100)
        self.coverage_spin.setValue(round(DEFAULT_MIN_COVERAGE * 100))
        self.coverage_spin.setSuffix(" %")
        thresholds = form_layout()
        thresholds.addRow(self.tr("Minimum identity"), self.identity_spin)
        thresholds.addRow(self.tr("Minimum coverage"), self.coverage_spin)

        self.convert_box = QCheckBox(self.tr("Write every file as"))
        self.convert_box.toggled.connect(self._update_what)
        self.format_combo = QComboBox()
        for file_format in self._formats:
            self.format_combo.addItem(file_format.label)
        self.format_combo.currentIndexChanged.connect(self._update_what)
        convert_row = QHBoxLayout()
        convert_row.setSpacing(SPACE_S)
        convert_row.addWidget(self.convert_box)
        convert_row.addWidget(self.format_combo)
        convert_row.addStretch(1)

        what_page, layout = page(self.annotate_box, self.library_list)
        layout.addLayout(thresholds)
        layout.addWidget(section(self.tr("Format")))
        layout.addLayout(convert_row)
        layout.addStretch(1)
        self.add_step(
            self.tr("What to do"),
            what_page,
            help=self.tr(
                "Annotating adds every hit above the thresholds that is not annotated already; "
                "single files let you pick the hits, a folder does not. Without a format each "
                "file keeps its own, and only a file that gained a feature is written at all; "
                "formats Klados cannot write are reported. FASTA stores no features."
            ),
        )
        self._update_what()

    def _build_where_step(self) -> None:
        self.other_folder_button = QRadioButton(self.tr("Into another folder"))
        self.other_folder_button.setChecked(True)
        self.other_folder_button.toggled.connect(self._update_where)
        self.target_field = QLineEdit()
        self.target_field.setReadOnly(True)
        self.target_browse = QPushButton(self.tr("Browse..."))
        self.target_browse.setAutoDefault(False)
        self.target_browse.clicked.connect(self._choose_target)
        self.same_files_button = QRadioButton(self.tr("Back into the same files"))

        where_page, layout = page(self.other_folder_button)
        layout.addLayout(_browse_row(self.target_field, self.target_browse))
        layout.addWidget(self.same_files_button)
        layout.addStretch(1)
        self.add_step(
            self.tr("Where it goes"),
            where_page,
            help=self.tr(
                "Into another folder the files of the chosen folder stay as they are, and a "
                "file of the same name in the target folder is replaced. Back into the same "
                "files there is no way back: what is written over is gone. Files open in "
                "Klados are left out of that, because saving their tab would undo the result."
            ),
            next_text=self.tr("Run"),
        )

    def _build_report_step(self) -> None:
        self.report_table = _table(
            [
                self.tr("File"),
                self.tr("Records"),
                self.tr("Features"),
                self.tr("Written as"),
                self.tr("Problem"),
            ]
        )
        self.summary_label = hint()
        self.summary_label.setWordWrap(True)
        self.summary_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        report_page, layout = page(self.report_table, self.summary_label)
        layout.setStretch(0, 1)
        self.add_step(
            self.tr("Report"),
            report_page,
            help=self.tr(
                "One line per file: how many records it holds, how many features were added "
                "and what it was written as. A file that could not be read or written says why "
                "and was left as it is."
            ),
            next_text=self.tr("Close"),
        )

    # ------------------------------------------------------------------ what was chosen

    def folder(self) -> Path | None:
        return self._folder

    def selected_libraries(self) -> list[FeatureLibrary]:
        if not self.annotate_box.isChecked():
            return []
        return [
            library
            for row, library in enumerate(self._libraries)
            if self.library_list.item(row).checkState() == Qt.CheckState.Checked
        ]

    def write_format(self) -> FileFormat | None:
        if not self.convert_box.isChecked():
            return None
        return self._formats[self.format_combo.currentIndex()]

    def writes_back(self) -> bool:
        """Whether the run writes over the files of the folder itself."""
        return self.same_files_button.isChecked()

    def destination(self) -> Path | None:
        """The folder the results go into; ``None`` writes back into the same files.

        ``None`` while another folder is chosen means no folder has been picked yet, which
        ``leave_step`` refuses: only :meth:`writes_back` says what the run will do.
        """
        if self.writes_back():
            return None
        text = self.target_field.text().strip()
        return Path(text) if text else None

    def outcomes(self) -> list[FileOutcome]:
        """What happened to each file of the last run."""
        return list(self._outcomes)

    # ------------------------------------------------------------------ moving on

    def leave_step(self, step: int) -> bool:
        if step == self.FOLDER and not self._files:
            self.set_message(self.tr("Choose a folder with sequence files."), warning=True)
            return False
        if step == self.WHAT:
            if not self.annotate_box.isChecked() and not self.convert_box.isChecked():
                self.set_message(self.tr("Choose annotating, a format, or both."), warning=True)
                return False
            if self.annotate_box.isChecked() and not self.selected_libraries():
                self.set_message(self.tr("Tick at least one library."), warning=True)
                return False
        if step == self.WHERE:
            if self.other_folder_button.isChecked():
                target = self.destination()
                if target is None:
                    self.set_message(self.tr("Choose the folder to write into."), warning=True)
                    return False
                if self._folder is not None and target.resolve() == self._folder.resolve():
                    self.set_message(
                        self.tr(
                            "That is the folder you chose. Pick another one, or choose "
                            "writing back into the same files."
                        ),
                        warning=True,
                    )
                    return False
            self.run()
        return True

    def enter_step(self, step: int) -> None:
        if step == self.WHERE:
            self._update_where()

    # ------------------------------------------------------------------ the run

    def run(self) -> None:
        """Work through the files, showing progress, and fill the report."""
        files = self._files_to_run()
        self._outcomes = [
            FileOutcome(path, error=self.tr("Open in Klados; annotate it in its tab."))
            for path in self._files
            if path not in files
        ]
        left_out = len(self._outcomes)
        progress = QProgressDialog(
            self.tr("Reading..."), self.tr("Cancel"), 0, max(len(files), 1), self
        )
        progress.setWindowModality(Qt.WindowModality.WindowModal)
        progress.setMinimumDuration(500)
        # Reaching the maximum, and closing, would set the dialog's cancelled flag.
        progress.setAutoReset(False)
        progress.setAutoClose(False)

        def cancelled() -> bool:
            # Only setValue pumps the event loop, and that happens between files: without
            # this the button would be dead while one big file is searched.
            QApplication.processEvents()
            return progress.wasCanceled()

        if files:
            progress.setLabelText(files[0].name)
        stopped = False
        try:
            for done, outcome in enumerate(
                process_files(
                    files,
                    libraries=self.selected_libraries(),
                    min_identity=self.identity_spin.value() / 100,
                    min_coverage=self.coverage_spin.value() / 100,
                    write_format=self.write_format(),
                    destination=self.destination(),
                    cancelled=cancelled,
                ),
                start=1,
            ):
                self._outcomes.append(outcome)
                progress.setValue(done)
                if done < len(files):  # the name of the file now being read, not the last
                    progress.setLabelText(files[done].name)
            stopped = progress.wasCanceled()
        finally:
            progress.close()
        self._fill_report(len(self._outcomes) - left_out, len(files), stopped)

    def _files_to_run(self) -> list[Path]:
        if not self.writes_back():
            return list(self._files)
        return [path for path in self._files if path.resolve() not in self._open_paths]

    def _fill_report(self, done: int, planned: int, cancelled: bool) -> None:
        locale = QLocale()
        self.report_table.setRowCount(0)
        written = 0
        added = 0
        failed = 0
        for outcome in sorted(self._outcomes, key=lambda o: o.source.name.lower()):
            if outcome.written is not None:
                written += 1
            added += outcome.added
            if outcome.error is not None:
                failed += 1
            problems = [message_text(outcome.error)] if outcome.error is not None else []
            problems.extend(message_text(warning) for warning in outcome.warnings)
            if outcome.error is None and outcome.source.resolve() in self._unsaved_paths:
                # Read from disk: what the tab has not saved yet is not in this result.
                problems.append(self.tr("Unsaved changes of its tab are not included."))
            _row(
                self.report_table,
                [
                    outcome.source.name,
                    locale.toString(outcome.records) if outcome.records else "",
                    locale.toString(outcome.added) if outcome.written is not None else "",
                    outcome.written_as.label if outcome.written_as is not None else "",
                    " ".join(problems),
                ],
                numbers=(1, 2),
            )
            if problems:  # the column is capped: the whole text has to stay reachable
                self.report_table.item(self.report_table.rowCount() - 1, 4).setToolTip(
                    "\n".join(problems)
                )
        size_columns(self.report_table)
        counted = [
            self.tr("%n file(s) written", "", written),
            self.tr("%n feature(s) added", "", added),
        ]
        if failed:
            counted.append(self.tr("%n file(s) with a problem", "", failed))
        text = ", ".join(counted) + "."
        if cancelled:
            text += " " + self.tr("Stopped after {0} of {1} files.").format(
                locale.toString(done), locale.toString(planned)
            )
        self.summary_label.setText(text)

    # ------------------------------------------------------------------ the fields

    def _choose_folder(self) -> None:
        chosen = QFileDialog.getExistingDirectory(
            self, self.tr("Folder of sequence files"), self.folder_field.text()
        )
        if chosen:
            self.set_folder(Path(chosen))

    def set_folder(self, folder: Path) -> None:
        """Show ``folder`` and list what it holds."""
        self._folder = folder
        self.folder_field.setText(str(folder))
        try:
            self._files, skipped = readable_files(folder)
        except OSError as exc:  # gone or not readable between choosing it and now
            self._files, skipped = [], []
            self.file_table.setRowCount(0)
            self.skipped_label.setText("")
            self.set_facts("")
            self.set_message(str(exc.strerror or exc), warning=True)
            return
        self.file_table.setRowCount(0)
        for path in self._files:
            file_format = format_for_suffix(path)
            _row(self.file_table, [path.name, file_format.label if file_format else ""])
        size_columns(self.file_table)
        self.set_facts(self.tr("%n file(s)", "", len(self._files)))
        if skipped:
            names = ", ".join(path.name for path in skipped[:NAMED_SKIPPED])
            if len(skipped) > NAMED_SKIPPED:
                names = self.tr("{0} and {1} more").format(
                    names, QLocale().toString(len(skipped) - NAMED_SKIPPED)
                )
            self.skipped_label.setText(self.tr("Not a sequence file: {0}").format(names))
        else:
            self.skipped_label.setText("")
        self.set_message("")

    def _choose_target(self) -> None:
        start = self.target_field.text() or self.folder_field.text()
        chosen = QFileDialog.getExistingDirectory(self, self.tr("Folder to write into"), start)
        if chosen:
            self.target_field.setText(chosen)
            self.other_folder_button.setChecked(True)
            self._update_where()

    def _update_what(self) -> None:
        annotating = self.annotate_box.isChecked()
        self.library_list.setEnabled(annotating)
        self.identity_spin.setEnabled(annotating)
        self.coverage_spin.setEnabled(annotating)
        self.format_combo.setEnabled(self.convert_box.isChecked())

    def _update_where(self) -> None:
        self.target_field.setEnabled(self.other_folder_button.isChecked())
        self.target_browse.setEnabled(self.other_folder_button.isChecked())
        if self.current_step() == self.WHERE:
            self.set_message(self._what_will_happen())

    def _what_will_happen(self) -> str:
        """The line in the footer: how many files go where, before anything is written.

        The count of what gets replaced comes from ``target_path``, the rule the run
        itself follows: a chosen format changes the suffix, so neither the file that is
        replaced nor the one that is left alone is the one the folder listed.
        """
        files = self._files_to_run()
        destination = self.destination()
        if destination is None and not self.writes_back():
            return self.tr("Choose the folder to write into.")
        write_format = self.write_format()
        replaced = sum(1 for path in files if _exists(target_path(path, write_format, destination)))
        if self.writes_back():
            text = self.tr("%n file(s) will be written in the folder you chose.", "", len(files))
        else:
            text = self.tr("%n file(s) will be written to {0}.", "", len(files)).format(
                destination.name
            )
        if replaced:
            text += " " + self.tr("%n file(s) there will be replaced.", "", replaced)
        return text
