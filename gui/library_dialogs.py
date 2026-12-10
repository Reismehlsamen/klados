"""Dialogs for feature libraries: annotating from them, adding to them, managing them.

They only collect input. Searching is done by the function the main window hands in,
and every change to a library goes through ``LibraryManager``.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Callable, Sequence
from pathlib import Path

from PySide6.QtCore import QLocale, Qt, QTimer
from PySide6.QtGui import QGuiApplication
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QComboBox,
    QFileDialog,
    QHBoxLayout,
    QInputDialog,
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QWidget,
)

from core.annotation import (
    DEFAULT_MIN_COVERAGE,
    DEFAULT_MIN_IDENTITY,
    LOWEST_MIN_IDENTITY,
    Detection,
    FeatureLibrary,
    LibraryEntry,
    LibraryError,
)
from core.io import SequenceFileError
from core.model import Strand
from gui.dialog_frame import StepDialog, form_layout, hint, page, section
from gui.i18n import message_text
from gui.libraries import LibraryManager
from gui.manage_frame import ManageDialog
from gui.panel import EmptyHint
from gui.spacing import SPACE_S
from gui.table_style import style_table

Search = Callable[[list[FeatureLibrary], float, float], list[Detection]]


def _table(columns: Sequence[str], parent: QWidget | None = None) -> QTableWidget:
    table = QTableWidget(0, len(columns), parent)
    table.setHorizontalHeaderLabels(list(columns))
    style_table(table)
    return table


def _item(text: str, *, checked: bool | None = None, number: bool = False) -> QTableWidgetItem:
    item = QTableWidgetItem(text)
    item.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable)
    if checked is not None:
        item.setFlags(item.flags() | Qt.ItemFlag.ItemIsUserCheckable)
        item.setCheckState(Qt.CheckState.Checked if checked else Qt.CheckState.Unchecked)
    if number:
        item.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
    return item


def _checked_rows(table: QTableWidget) -> list[int]:
    return [
        row
        for row in range(table.rowCount())
        if table.item(row, 0).checkState() == Qt.CheckState.Checked
    ]


def _strand_symbol(strand: Strand | None) -> str:
    return {Strand.FORWARD: "+", Strand.REVERSE: "-"}.get(strand, "+/-")


class AnnotateDialog(StepDialog):
    """Search libraries in the current sequence and pick the hits to add as features.
    Two steps: what to search with, then the matches; it opens on the matches of a
    search with the usual settings."""

    SEARCH, MATCHES = range(2)

    def __init__(
        self, libraries: Sequence[FeatureLibrary], search: Search, parent: QWidget | None = None
    ) -> None:
        super().__init__(self.tr("Annotate from Libraries"), parent)
        self._libraries = list(libraries)
        self._search = search
        self._detections: list[Detection] = []
        locale = QLocale()

        self.library_list = QListWidget()
        for library in self._libraries:
            item = QListWidgetItem(
                self.tr("{0} ({1} entries)").format(library.name, locale.toString(len(library)))
            )
            item.setFlags(item.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            item.setCheckState(Qt.CheckState.Checked)
            self.library_list.addItem(item)
        self.library_list.setMaximumWidth(420)

        self.identity_spin = QSpinBox()
        self.identity_spin.setRange(round(LOWEST_MIN_IDENTITY * 100), 100)
        self.identity_spin.setValue(round(DEFAULT_MIN_IDENTITY * 100))
        self.identity_spin.setSuffix(" %")
        self.identity_spin.setToolTip(
            self.tr("Share of matching bases, gaps included, that a hit needs at least")
        )
        self.coverage_spin = QSpinBox()
        self.coverage_spin.setRange(50, 100)
        self.coverage_spin.setValue(round(DEFAULT_MIN_COVERAGE * 100))
        self.coverage_spin.setSuffix(" %")
        self.coverage_spin.setToolTip(
            self.tr("Share of a library entry that has to be found; lower it to see partial copies")
        )
        settings = form_layout()
        settings.addRow(self.tr("Minimum identity"), self.identity_spin)
        settings.addRow(self.tr("Minimum coverage"), self.coverage_spin)
        rows = min(max(self.library_list.count(), 3), 8)
        self.library_list.setFixedHeight(
            rows * self.library_list.sizeHintForRow(0) + 2 * self.library_list.frameWidth() + 4
        )
        search_page, search_layout = page(section(self.tr("Libraries")), self.library_list)
        search_layout.addWidget(section(self.tr("Thresholds")))
        search_layout.addLayout(settings)
        search_layout.addStretch(1)
        self.add_step(
            self.tr("Search"),
            search_page,
            help=self.tr(
                "Identity is the share of matching bases, gaps included; coverage the share "
                "of a library entry that has to be found. Lower the coverage to see partial "
                "copies; below 85 % identity nothing is offered."
            ),
            next_text=self.tr("Search"),
        )

        self.table = _table(
            [
                self.tr("Name"),
                self.tr("Type"),
                self.tr("Location"),
                self.tr("Strand"),
                self.tr("Identity"),
                self.tr("Coverage"),
                self.tr("Library"),
            ]
        )
        self.table.itemChanged.connect(self._update_ok_button)
        EmptyHint(self.table, self.tr("Nothing found."))
        self.summary = hint()
        matches_page, matches_layout = page(self.table, self.summary)
        matches_layout.setStretch(0, 1)
        self.add_step(
            self.tr("Matches"),
            matches_page,
            help=self.tr(
                "Hits are suggestions. What is already annotated in this sequence is shown "
                "but not ticked; adding is one step to undo."
            ),
            next_text=self.tr("Add Features"),
        )
        self.step_changed.connect(lambda _step: self._update_ok_button())
        self.resize(860, 560)
        self.run_search()

    def selected_libraries(self) -> list[FeatureLibrary]:
        return [
            library
            for row, library in enumerate(self._libraries)
            if self.library_list.item(row).checkState() == Qt.CheckState.Checked
        ]

    def leave_step(self, step: int) -> bool:
        if step == self.SEARCH and not self.selected_libraries():
            self.set_message(self.tr("Tick at least one library."), warning=True)
            return False
        if step == self.SEARCH:
            self.run_search()
        return True

    def run_search(self) -> None:
        """Search with the settings entered and show the matches."""
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            self._detections = self._search(
                self.selected_libraries(),
                self.identity_spin.value() / 100,
                self.coverage_spin.value() / 100,
            )
        finally:
            QApplication.restoreOverrideCursor()
        self._fill_table()
        if self.current_step() != self.MATCHES:
            self._show(self.MATCHES)

    def detections(self) -> list[Detection]:
        """Everything the last search found."""
        return list(self._detections)

    def chosen(self) -> list[Detection]:
        """The hits that are ticked."""
        return [self._detections[row] for row in _checked_rows(self.table)]

    def _fill_table(self) -> None:
        self.table.blockSignals(True)
        self.table.setRowCount(0)
        locale = QLocale()
        muted = QGuiApplication.palette().placeholderText()
        for row, detection in enumerate(self._detections):
            self.table.insertRow(row)
            name = _item(detection.entry.name, checked=not detection.already_annotated)
            if detection.already_annotated:
                name.setToolTip(self.tr("Already annotated in this sequence"))
            items = [
                name,
                _item(detection.entry.type),
                _item(detection.location.to_insdc()),
                _item(_strand_symbol(detection.location.strand)),
                _item(locale.toString(detection.identity * 100, "f", 1) + " %", number=True),
                _item(locale.toString(detection.coverage * 100, "f", 1) + " %", number=True),
                _item(detection.library),
            ]
            for column, item in enumerate(items):
                if detection.already_annotated:
                    item.setForeground(muted)
                self.table.setItem(row, column, item)
        self.table.blockSignals(False)

        total = len(self._detections)
        known = sum(detection.already_annotated for detection in self._detections)
        if total == 0:
            text = self.tr("Nothing found.")
        else:
            text = self.tr("{0} found.").format(locale.toString(total))
            if known:
                text += " " + self.tr("{0} of them are already annotated and not ticked.").format(
                    locale.toString(known)
                )
        self.summary.setText(text)
        self.summary.setVisible(total > 0)
        self._update_ok_button()

    def _update_ok_button(self) -> None:
        self.next_button.setEnabled(
            self.current_step() != self.MATCHES or bool(_checked_rows(self.table))
        )


class AddToLibraryDialog(StepDialog):
    """Pick entries and the library they go into; a new library can be made here. With
    ``target`` the library is fixed and named in the header."""

    def __init__(
        self,
        manager: LibraryManager,
        entries: Sequence[LibraryEntry],
        *,
        preselected: set[int] | None = None,
        target: Path | None = None,
        messages: Sequence[str] = (),
        parent: QWidget | None = None,
    ) -> None:
        super().__init__(self.tr("Add to Library"), parent)
        self._manager = manager
        self._entries = list(entries)

        self.table = _table([self.tr("Name"), self.tr("Type"), self.tr("Length")])
        locale = QLocale()
        for row, entry in enumerate(self._entries):
            self.table.insertRow(row)
            ticked = preselected is None or row in preselected
            self.table.setItem(row, 0, _item(entry.name, checked=ticked))
            self.table.setItem(row, 1, _item(entry.type))
            self.table.setItem(row, 2, _item(locale.toString(len(entry)), number=True))
            self.table.item(row, 0).setToolTip(entry.source)
        self.table.itemChanged.connect(self._update_ok_button)

        self.messages = hint("\n".join(map(message_text, messages)))
        self.messages.setVisible(bool(messages))

        self.library_combo = QComboBox()
        self.library_combo.setPlaceholderText(self.tr("No library yet"))
        self.library_combo.setMinimumWidth(240)
        self.new_button = QPushButton(self.tr("New Library..."))
        self.new_button.setAutoDefault(False)
        self.new_button.clicked.connect(self._new_library)
        library_row = QHBoxLayout()
        library_row.addWidget(self.library_combo)
        library_row.addWidget(self.new_button)
        library_form = form_layout()
        library_form.addRow(self.tr("Library"), library_row)

        body, layout = page(self.table, self.messages)
        layout.setStretch(0, 1)
        if target is None:
            layout.addSpacing(SPACE_S)
            layout.addLayout(library_form)
        else:
            for widget in (self.library_combo, self.new_button):
                widget.hide()
        self.add_step(
            self.tr("Add to Library"),
            body,
            help=self.tr(
                "Ticked features go into the library with their sequence; an entry that is "
                "there already is not added twice."
            ),
            next_text=self.tr("Add"),
        )
        self._fill_libraries(target)
        if target is not None:
            self.set_facts(self.library_combo.currentText())
        self.library_combo.currentIndexChanged.connect(self._update_ok_button)
        self.resize(620, 480)

    def target(self) -> Path | None:
        data = self.library_combo.currentData()
        return Path(data) if data else None

    def chosen_rows(self) -> list[int]:
        return _checked_rows(self.table)

    def chosen(self) -> list[LibraryEntry]:
        return [self._entries[row] for row in self.chosen_rows()]

    def create_library(self, name: str) -> None:
        """Make a new library and choose it as the target. Raises ``LibraryError``."""
        stored = self._manager.create(name)
        self._fill_libraries(stored.path)

    def _fill_libraries(self, current: Path | None) -> None:
        self.library_combo.blockSignals(True)
        self.library_combo.clear()
        for item in self._manager.user_libraries():
            # As text: the combo box cannot compare Path objects when looking them up.
            self.library_combo.addItem(item.library.name, str(item.path))
        # With a placeholder the combo box chooses nothing by itself; the first library is
        # what it chose before.
        index = self.library_combo.findData(str(current)) if current is not None else 0
        self.library_combo.setCurrentIndex(index if self.library_combo.count() else -1)
        self.library_combo.blockSignals(False)
        self._update_ok_button()

    def _new_library(self) -> None:
        name, ok = QInputDialog.getText(self, self.tr("New Library"), self.tr("Name"))
        if not ok:
            return
        try:
            self.create_library(name)
        except LibraryError as exc:
            self.set_message(str(exc), warning=True)

    def _update_ok_button(self) -> None:
        self.set_message("")
        self.next_button.setEnabled(self.target() is not None and bool(_checked_rows(self.table)))


class LibraryDialog(ManageDialog):
    """Lists the libraries and their entries; makes, renames, deletes and fills them."""

    def __init__(self, manager: LibraryManager, parent: QWidget | None = None) -> None:
        super().__init__(
            self.tr("Feature Libraries"),
            parent,
            help=self.tr(
                "Libraries hold features to find again in other sequences (Annotate from "
                "Libraries). The built-in library cannot be changed; in your own, double-click "
                "a name or type to change it. Every change is saved at once; a deleted library "
                "goes to the recycle bin."
            ),
            folder=manager.directory,
            size=(980, 580),
        )
        self._manager = manager
        self._filling = False

        self.library_list = self.list
        self.new_button = self.tool("add", self.tr("New Library"), self._new_library)
        self.rename_button = self.tool("edit", self.tr("Rename"), self._rename_library)
        self.delete_button = self.tool("delete", self.tr("Delete"), self._delete_library)
        self.tool_gap()
        self.import_button = self.tool("open", self.tr("Import"), self._import_library)
        self.export_button = self.tool("export", self.tr("Export"), self._export_library)

        self.description = hint()
        self.entry_table = _table(
            [self.tr("Name"), self.tr("Type"), self.tr("Length"), self.tr("Source")]
        )
        self.entry_table.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.entry_table.itemChanged.connect(self._entry_edited)
        self.add_button = QPushButton(self.tr("Add from File..."))
        self.add_button.setToolTip(
            self.tr("Take the features of a sequence file, or its sequences if it has none")
        )
        self.add_button.setAutoDefault(False)
        self.add_button.clicked.connect(self._add_from_file)
        self.remove_button = QPushButton(self.tr("Remove Entries"))
        self.remove_button.setAutoDefault(False)
        self.remove_button.clicked.connect(self._remove_entries)
        entry_buttons = QHBoxLayout()
        entry_buttons.addWidget(self.add_button)
        entry_buttons.addWidget(self.remove_button)
        entry_buttons.addStretch(1)
        self.details_layout.addWidget(self.description)
        self.details_layout.addWidget(self.entry_table, stretch=1)
        self.details_layout.addLayout(entry_buttons)

        manager.changed.connect(self.refresh)
        self.refresh()

    # ------------------------------------------------------------------ state

    def current_path(self) -> Path | None:
        """File of the library shown; ``None`` for the standard library or nothing."""
        return self.current_data()

    def current_library(self) -> FeatureLibrary | None:
        path = self.current_path()
        if path is not None:
            return self._manager.library(path)
        if self.library_list.currentRow() == 0:
            return self._manager.searchable()[0]
        return None

    def select_library(self, path: Path | None) -> None:
        self.select_data(path)

    def refresh(self) -> None:
        standard = self._manager.searchable()[0]
        self.fill_list(
            [(standard.name, None)]
            + [(stored.library.name, stored.path) for stored in self._manager.user_libraries()]
        )
        problems = self._manager.problems()
        self.set_message(
            self.tr("Could not be read: {0}").format("; ".join(problems)) if problems else "",
            warning=bool(problems),
        )

    # ------------------------------------------------------------------ display

    def show_current(self) -> None:
        library = self.current_library()
        editable = self.current_path() is not None
        for button in (self.rename_button, self.delete_button, self.add_button):
            button.setEnabled(editable)
        self.remove_button.setEnabled(editable)
        self.export_button.setEnabled(library is not None)

        self._filling = True
        self.entry_table.setRowCount(0)
        entries = library.entries if library is not None else ()
        locale = QLocale()
        for row, entry in enumerate(entries):
            self.entry_table.insertRow(row)
            name = _item(entry.name)
            feature_type = _item(entry.type)
            if editable:
                for item in (name, feature_type):
                    item.setFlags(item.flags() | Qt.ItemFlag.ItemIsEditable)
            self.entry_table.setItem(row, 0, name)
            self.entry_table.setItem(row, 1, feature_type)
            self.entry_table.setItem(row, 2, _item(locale.toString(len(entry)), number=True))
            source = _item(entry.source)
            source.setToolTip(entry.source)
            self.entry_table.setItem(row, 3, source)
        self._filling = False
        if editable:
            self.entry_table.setEditTriggers(
                QAbstractItemView.EditTrigger.DoubleClicked
                | QAbstractItemView.EditTrigger.EditKeyPressed
            )
        else:
            self.entry_table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)

        if library is None:
            self.show_heading("")
            self.description.clear()
            return
        count = self.tr("{0} entries").format(locale.toString(len(library)))
        self.show_heading(library.name, [count] if editable else [self.tr("Built in"), count])
        self.description.setText(library.description)
        self.description.setVisible(bool(library.description))

    # ------------------------------------------------------------------ actions

    def _warn(self, title: str, error: Exception) -> None:
        self.set_message(f"{title}: {error}", warning=True)

    def _new_library(self) -> None:
        name, ok = QInputDialog.getText(self, self.tr("New Library"), self.tr("Name"))
        if not ok:
            return
        try:
            stored = self._manager.create(name)
        except LibraryError as exc:
            self._warn(self.tr("Cannot create library"), exc)
            return
        self.select_library(stored.path)

    def _rename_library(self) -> None:
        path = self.current_path()
        if path is None:
            return
        old = self._manager.library(path).name
        name, ok = QInputDialog.getText(self, self.tr("Rename Library"), self.tr("Name"), text=old)
        if not ok:
            return
        try:
            self._manager.rename(path, name)
        except LibraryError as exc:
            self._warn(self.tr("Cannot rename library"), exc)

    def _delete_library(self) -> None:
        path = self.current_path()
        if path is None:
            return
        library = self._manager.library(path)
        if not self.confirm(
            self.tr("Delete Library"),
            self.tr(
                "Move the library {0} with {1} entries to the recycle bin?\n\n"
                "Features already added to sequences stay where they are."
            ).format(library.name, QLocale().toString(len(library))),
        ):
            return
        try:
            self._manager.delete(path)
        except LibraryError as exc:
            self._warn(self.tr("Cannot delete library"), exc)

    def _import_library(self) -> None:
        name, _ = QFileDialog.getOpenFileName(
            self,
            self.tr("Import feature library"),
            str(Path.home()),
            self.tr("Feature libraries (*.json)"),
        )
        if not name:
            return
        try:
            stored = self._manager.import_file(Path(name))
        except LibraryError as exc:
            self._warn(self.tr("Cannot import library"), exc)
            return
        self.select_library(stored.path)

    def _export_library(self) -> None:
        library = self.current_library()
        if library is None:
            return
        name, _ = QFileDialog.getSaveFileName(
            self,
            self.tr("Export feature library"),
            str(Path.home() / f"{library.name}.json"),
            self.tr("Feature libraries (*.json)"),
        )
        if not name:
            return
        try:
            self._manager.export(self.current_path(), Path(name))
        except LibraryError as exc:
            self._warn(self.tr("Cannot export library"), exc)

    def _add_from_file(self) -> None:
        path = self.current_path()
        if path is None:
            return
        name, _ = QFileDialog.getOpenFileName(
            self, self.tr("Add entries from a sequence file"), str(Path.home())
        )
        if not name:
            return
        try:
            entries, messages = self._manager.entries_from_file(Path(name))
        except SequenceFileError as exc:
            self._warn(self.tr("Cannot read file"), exc)
            return
        if not entries:
            self.set_message(
                "\n".join(messages) or self.tr("The file holds nothing to add."), warning=True
            )
            return
        dialog = AddToLibraryDialog(
            self._manager, entries, target=path, messages=messages, parent=self
        )
        if dialog.exec() == AddToLibraryDialog.DialogCode.Accepted:
            try:
                self._manager.add_entries(path, dialog.chosen())
            except LibraryError as exc:
                self._warn(self.tr("Cannot add entries"), exc)
        dialog.deleteLater()

    def _remove_entries(self) -> None:
        path = self.current_path()
        rows = sorted({index.row() for index in self.entry_table.selectedIndexes()})
        if path is None or not rows:
            return
        if not self.confirm(
            self.tr("Remove Entries"),
            self.tr("Remove {0} entries from the library?").format(QLocale().toString(len(rows))),
        ):
            return
        try:
            self._manager.remove_entries(path, rows)
        except LibraryError as exc:
            self._warn(self.tr("Cannot remove entries"), exc)

    def _entry_edited(self, item: QTableWidgetItem) -> None:
        path = self.current_path()
        if self._filling or path is None or item.column() not in (0, 1):
            return
        row = item.row()
        entry = self._manager.library(path).entries[row]
        field = "name" if item.column() == 0 else "type"
        # Saving rebuilds the table, which must not happen while it reports the edit.
        QTimer.singleShot(0, lambda: self._change_entry(path, row, entry, field, item.text()))

    def _change_entry(
        self, path: Path, row: int, entry: LibraryEntry, field: str, value: str
    ) -> None:
        try:
            self._manager.update_entry(path, row, dataclasses.replace(entry, **{field: value}))
        except LibraryError as exc:
            self._warn(self.tr("Cannot change entry"), exc)
            self.show_current()
