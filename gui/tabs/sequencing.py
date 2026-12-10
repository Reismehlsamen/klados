"""The sequencing tab: Sanger reads laid onto a record of its file.

The reads live in a :class:`gui.sequencing.SequencingReads` of the tab's own; the tab
shows how they lie on the record its source showed when the tab opened, follows that
record as it is edited, and changes nothing in it. It has its own actions (adding and
removing reads, going from difference to difference, export), so that the main window
only opens it. A click in the alignment, a difference or a read selects that stretch,
which the file's tab shows when it comes back (``gui/tabs/linked.py``). Closing the tab
ends the alignment: it stays in the file's list of alignments, its reads in those of the
session.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from pathlib import Path
from typing import TYPE_CHECKING

from PySide6.QtCore import QCoreApplication, QLocale, QRectF, QSize, Qt
from PySide6.QtGui import (
    QAction,
    QDragEnterEvent,
    QDropEvent,
    QKeySequence,
    QPainter,
    QPaintEvent,
    QPen,
    QShowEvent,
)
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QFileDialog,
    QHeaderView,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QMessageBox,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from core.align import Difference, DifferenceKind, ReadAlignment
from core.io import FASTQ_SUFFIXES, FileFormat
from core.model import TRACE_BASES, Trace
from gui.alignment_overview import AlignmentOverview
from gui.alignment_view import AlignmentView, kind_label
from gui.feature_style import Theme
from gui.i18n import message_text
from gui.icons import icon
from gui.panel import Panel, secondary, tool_button
from gui.sequencing import SequencingReads
from gui.sequencing_dialogs import ReadChoiceDialog
from gui.spacing import SPACE_S
from gui.tabs.linked import RecordTab
from gui.trace_style import curve_colour

if TYPE_CHECKING:
    from gui.main_window import MainWindow
    from gui.open_files import OpenFile

READ_SUFFIXES = (".ab1", ".abi", ".seq", *FileFormat.FASTA.extensions, *FASTQ_SUFFIXES)


class CurveLegend(QWidget):
    """Which colour is which base: a short line in the curve's colour before each letter."""

    def sizeHint(self) -> QSize:
        metrics = self.fontMetrics()
        return QSize(4 * (metrics.horizontalAdvance("W") + 26), metrics.height() + 4)

    def paintEvent(self, event: QPaintEvent) -> None:
        theme = Theme.from_palette(self.palette())
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        metrics = self.fontMetrics()
        x = 0.0
        middle = self.height() / 2
        for base in TRACE_BASES:
            painter.setPen(QPen(curve_colour(theme, base), 2))
            painter.drawLine(int(x), int(middle), int(x + 14), int(middle))
            painter.setPen(theme.ink)
            painter.drawText(
                QRectF(x + 17, 0, metrics.horizontalAdvance("W") + 4, self.height()),
                Qt.AlignmentFlag.AlignVCenter,
                base,
            )
            x += metrics.horizontalAdvance("W") + 26
        painter.end()


def title() -> str:
    return QCoreApplication.translate("SequencingTab", "Sequencing")


class SequencingTab(RecordTab):
    def __init__(
        self, window: MainWindow, source: OpenFile | None, parent: QWidget | None = None
    ) -> None:
        super().__init__(window, source, title, parent)
        self.reads = SequencingReads(window.read_session, self)
        window.alignment_history.watch_sequencing(self.reads, source)
        self.setAcceptDrops(True)
        self._alignments: tuple[ReadAlignment, ...] = ()
        self._shown: list[Difference] = []  # the differences in the table, in its order
        self._selecting = False  # the selection is being set from here
        self._last_directory = Path.home()
        self._messages: list[str] = []
        self._stale = True  # reads or record changed since last shown

        self.add_action = self._action(
            self.tr("&Add Reads..."),
            self.choose_and_add_reads,
            "add",
        )
        self.add_action.setToolTip(self.tr("Add Sanger reads (.ab1, .seq, FASTA, FASTQ)"))
        self.remove_action = self._action(self.tr("&Remove Read"), self.remove_read, "delete")
        self.remove_action.setToolTip(
            self.tr("Take the read off this alignment; it stays in the reads of the session")
        )
        self.add_session_action = self._action(
            self.tr("Add to &This Alignment"), self.add_session_reads, "add"
        )
        self.add_session_action.setToolTip(
            self.tr("Add the chosen reads of this session to this alignment")
        )
        self.previous_action = self._action(
            self.tr("&Previous Difference"),
            self.previous_difference,
            "previous",
            QKeySequence("Shift+F3"),
        )
        self.next_action = self._action(
            self.tr("&Next Difference"), self.next_difference, "next", QKeySequence("F3")
        )
        self.export_action = self._action(
            self.tr("&Export Alignment..."), self.choose_and_export, "export"
        )
        self.export_action.setToolTip(self.tr("Export what is in view as PNG, SVG or PDF"))

        self.read_list = QListWidget()
        self.view = AlignmentView()
        self.view.column_clicked.connect(self._on_column_clicked)
        self.view.read_clicked.connect(self.read_list.setCurrentRow)
        self.view.feature_clicked.connect(self._on_feature_clicked)
        self.overview = AlignmentOverview(self.view)
        alignment = QWidget()
        alignment_layout = QVBoxLayout(alignment)
        alignment_layout.setContentsMargins(0, 0, 0, 0)
        alignment_layout.setSpacing(0)
        alignment_layout.addWidget(self.view, stretch=1)
        alignment_layout.addWidget(self.overview)
        self.alignment_panel = Panel(self.tr("Alignment"), alignment)
        self.legend = self.alignment_panel.add_tool(CurveLegend())
        self.legend.setToolTip(self.tr("Colors of the chromatogram curves"))
        self.alignment_panel.add_tool_separator()
        for action in (self.previous_action, self.next_action, self.export_action):
            self.alignment_panel.add_tool(tool_button(action))

        self.read_list.currentRowChanged.connect(self._on_read_changed)
        # Every read of the session, for any file; those not in this alignment can be added.
        self.session_list = QListWidget()
        self.session_list.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.session_list.itemSelectionChanged.connect(self._update_actions)
        self.session_list.itemDoubleClicked.connect(lambda _item: self.add_session_reads())
        self.read_tabs = QTabWidget()
        self.read_tabs.setDocumentMode(True)
        self.read_tabs.addTab(self.read_list, "")
        self.read_tabs.addTab(self.session_list, "")
        self.read_tabs.currentChanged.connect(lambda _index: self._update_actions())
        self.reads_panel = Panel(self.tr("Reads"), self.read_tabs)
        self.add_button = self.reads_panel.add_tool(tool_button(self.add_action))
        self.remove_button = self.reads_panel.add_tool(tool_button(self.remove_action))
        self.add_session_button = self.reads_panel.add_tool(
            tool_button(self.add_session_action, text=True)
        )

        self.difference_table = QTableWidget(0, 5)
        self.difference_table.setHorizontalHeaderLabels(
            [
                self.tr("Position"),
                self.tr("Kind"),
                self.tr("Reference"),
                self.tr("Read"),
                self.tr("Quality"),
            ]
        )
        table = self.difference_table
        table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        table.setAlternatingRowColors(True)
        table.setShowGrid(False)
        table.setWordWrap(False)
        table.verticalHeader().setVisible(False)
        header = table.horizontalHeader()
        header.setDefaultAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter)
        header.setHighlightSections(False)
        header.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        header.setStretchLastSection(True)
        table.currentCellChanged.connect(self._on_difference_changed)
        self.low_quality_box = QCheckBox(self.tr("Low quality"))
        self.low_quality_box.setToolTip(
            self.tr("Also list stretches that match, but with a quality below 20")
        )
        self.low_quality_box.toggled.connect(lambda _: self._show_differences())
        self.differences_panel = Panel(self.tr("Differences"), table)
        self.differences_panel.add_tool(self.low_quality_box)

        side = QSplitter(Qt.Orientation.Vertical)
        side.addWidget(self.reads_panel)
        side.addWidget(self.differences_panel)
        side.setSizes([240, 420])
        body = QSplitter(Qt.Orientation.Horizontal)
        body.addWidget(self.alignment_panel)
        body.addWidget(side)
        body.setStretchFactor(0, 3)
        body.setStretchFactor(1, 1)
        body.setSizes([820, 380])
        for splitter in (side, body):
            splitter.setHandleWidth(8)
            splitter.setChildrenCollapsible(False)
        self.notes_label = secondary(QLabel())
        self.notes_label.setWordWrap(True)
        self.notes_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.notes_label.hide()
        layout = self.content_layout
        layout.setContentsMargins(SPACE_S, SPACE_S, SPACE_S, SPACE_S)
        layout.addWidget(body, stretch=1)
        layout.addWidget(self.notes_label)

        self.reads.changed.connect(self._on_reads_changed)
        self.reads.session_changed.connect(self._on_reads_changed)
        self.selection.changed.connect(self._on_selection_changed)
        self._update_actions()

    def _action(self, text: str, slot, icon_name: str, shortcut=None) -> QAction:
        action = QAction(icon(icon_name), text, self)
        action.triggered.connect(slot)
        if shortcut is not None:
            action.setShortcut(shortcut)
            action.setShortcutContext(Qt.ShortcutContext.WindowShortcut)
        self.addAction(action)
        return action

    # ------------------------------------------------------------------ reads

    @property
    def alignments(self) -> tuple[ReadAlignment, ...]:
        """What the tab shows: each read on its record."""
        return self._alignments

    def add_read_files(self, paths: Iterable[Path]) -> list[str]:
        """Add the reads of these files; the messages about them are shown under the
        alignment and returned. For a file with more than one read, :meth:`choose_reads`
        asks which of them to add."""
        paths = list(paths)
        count = len(self.reads.reads)
        loaded, self._messages = self.reads.load_files(paths)
        chosen: list[Trace] = []
        for path, traces in loaded:
            chosen.extend(traces if len(traces) == 1 else self.choose_reads(path, traces))
        self.reads.add_traces(chosen)
        if paths:
            self._last_directory = paths[-1].parent
        if self._stale:
            self.show_alignments()
        else:
            self._show_differences()  # no read added: still the messages about the files
        if len(self.reads.reads) > count:
            self.read_list.setCurrentRow(count)
        return self._messages

    def choose_reads(self, path: Path, traces: Sequence[Trace]) -> tuple[Trace, ...]:
        """Ask which reads of a file with several to add; none if the user cancels."""
        dialog = ReadChoiceDialog(path.name, traces, self)
        if dialog.exec() != ReadChoiceDialog.DialogCode.Accepted:
            return ()
        return dialog.chosen()

    def choose_and_add_reads(self) -> None:
        patterns = " ".join(f"*{suffix}" for suffix in READ_SUFFIXES)
        names, _ = QFileDialog.getOpenFileNames(
            self,
            self.tr("Add Sanger reads"),
            str(self._last_directory),
            self.tr("Sequencing reads ({0});;All files (*)").format(patterns),
        )
        if names:
            self.add_read_files(Path(name) for name in names)

    def show_session_reads(self) -> None:
        self.read_tabs.setCurrentWidget(self.session_list)

    def chosen_session_reads(self) -> list[Trace]:
        """The reads chosen in the session list that the file shown does not have yet."""
        session = self.reads.session_reads
        have = {id(read) for read in self.reads.reads}
        rows = sorted(self.session_list.row(item) for item in self.session_list.selectedItems())
        return [session[row] for row in rows if id(session[row]) not in have]

    def add_session_reads(self) -> None:
        """Add the reads chosen in the session list to the file shown."""
        chosen = self.chosen_session_reads()
        if chosen and self.reads.reference is not None:
            count = len(self.reads.reads)
            self._messages = []
            self.reads.add_traces(chosen)
            self.read_tabs.setCurrentWidget(self.read_list)
            self.read_list.setCurrentRow(count)

    def remove_read(self) -> None:
        row = self.read_list.currentRow()
        if row >= 0:
            self._messages = []
            self.reads.remove(row)

    # ------------------------------------------------------------------ differences

    def current_read(self) -> int | None:
        row = self.read_list.currentRow()
        return row if 0 <= row < len(self._alignments) else None

    def shown_differences(self) -> list[Difference]:
        """The differences listed for the current read."""
        return list(self._shown)

    def current_difference(self) -> Difference | None:
        row = self.difference_table.currentRow()
        return self._shown[row] if 0 <= row < len(self._shown) else None

    def next_difference(self) -> None:
        self._step(1)

    def previous_difference(self) -> None:
        self._step(-1)

    def _step(self, step: int) -> None:
        if not self._shown:
            return
        row = self.difference_table.currentRow()
        if row < 0:
            row = 0 if step > 0 else len(self._shown) - 1
        else:
            row = (row + step) % len(self._shown)
        self.difference_table.setCurrentCell(row, 0)

    # ------------------------------------------------------------------ export

    def choose_and_export(self) -> None:
        name, _ = QFileDialog.getSaveFileName(
            self,
            self.tr("Export alignment"),
            str(self._last_directory / "alignment.png"),
            self.tr("PNG image (*.png);;SVG drawing (*.svg);;PDF document (*.pdf)"),
        )
        if not name:
            return
        try:
            self.view.export(Path(name))
        except (OSError, ValueError) as exc:
            QMessageBox.critical(self, self.tr("Cannot export alignment"), str(exc))

    # ------------------------------------------------------------------ showing

    def refresh(self) -> None:
        """Lay the reads on the source's record as it is now; shown if the tab is."""
        self.reads.set_reference(self.source_record())

    def show_alignments(self) -> None:
        """Align the reads to the record and show them."""
        record = self.reads.reference
        self._alignments = self.reads.alignments
        self._stale = False
        if record is None:
            message = self.tr("Open a sequence file to align reads to it.")
        elif not self._alignments and self.reads.session_reads:
            message = self.tr(
                "No reads in this alignment yet. Add Sanger reads (.ab1, .seq, FASTA or FASTQ) "
                "with the button in the Reads panel or drop them on this tab, or add reads of "
                "this session from its Session tab."
            )
        elif not self._alignments:
            message = self.tr(
                "Add Sanger reads (.ab1, .seq, FASTA or FASTQ) with the button in the Reads panel, "
                "or drop them on this tab."
            )
        elif not any(alignment.is_placed for alignment in self._alignments):
            message = self.tr("None of the reads matches {0}.").format(record.name)
        else:
            message = ""
        self.view.set_alignments(record, self._alignments, message)
        self.view.set_selection(self.selection.location)

        kept = self.read_list.currentRow()
        self.read_list.blockSignals(True)
        self.read_list.clear()
        for alignment in self._alignments:
            self.read_list.addItem(self.read_label(alignment))
            item = self.read_list.item(self.read_list.count() - 1)
            item.setToolTip(self.read_tooltip(alignment))
        self.read_list.blockSignals(False)
        count = len(self._alignments)
        self.reads_panel.set_info(QLocale().toString(count) if count else "")
        if count:
            self.read_list.setCurrentRow(min(max(kept, 0), count - 1))
        self._show_session_reads()
        self.legend.setVisible(any(alignment.oriented.has_curves for alignment in self._alignments))
        self._show_differences()
        self._update_actions()

    def read_label(self, alignment: ReadAlignment) -> str:
        """A read in the list: its name, the bases it covers and how many differences."""
        name = alignment.read.name
        if not alignment.is_placed:
            return self.tr("{0}: not placed").format(name)
        location = alignment.covered_location()
        start = location.segments[0].start + 1
        end = location.segments[-1].end
        problems = len(alignment.problems)
        counted = (
            self.tr("1 difference")
            if problems == 1
            else self.tr("{0} differences").format(QLocale().toString(problems))
        )
        text = self.tr("{0}: {1}-{2}, {3}").format(
            name, QLocale().toString(start), QLocale().toString(end), counted
        )
        if alignment.reverse:
            text += self.tr(" (reverse)")
        return text

    def read_tooltip(self, alignment: ReadAlignment) -> str:
        read = alignment.read
        lines = [read.name]
        if read.source:
            lines.append(self.tr("From {0}").format(read.source))
        if alignment.problem:
            lines.append(self.tr("Not placed: {0}").format(alignment.problem))
        if read.has_qualities:
            start, end = alignment.trimmed
            lines.append(
                self.tr("Kept after trimming by quality: bases {0}-{1} of {2}").format(
                    QLocale().toString(start + 1),
                    QLocale().toString(end),
                    QLocale().toString(len(read)),
                )
            )
        else:
            lines.append(self.tr("No quality values: not trimmed"))
        if alignment.is_placed:
            lines.append(
                self.tr("Identity {0} %").format(
                    QLocale().toString(alignment.identity * 100, "f", 1)
                )
            )
        lines.extend(alignment.notes)
        return "\n".join(lines)

    def position_text(self, alignment: ReadAlignment, difference: Difference) -> str:
        """Where a difference lies, 1-based; an insertion lies between two bases."""
        length = alignment.reference_length
        locale = QLocale()
        if difference.kind is DifferenceKind.INSERTION:
            before = (difference.reference_start - 1) % length + 1
            after = difference.reference_start % length + 1
            return f"{locale.toString(before)}^{locale.toString(after)}"
        start = difference.reference_start + 1
        if difference.reference_length == 1:
            return locale.toString(start)
        end = (difference.reference_start + difference.reference_length - 1) % length + 1
        return f"{locale.toString(start)}-{locale.toString(end)}"

    def _show_differences(self) -> None:
        read = self.current_read()
        alignment = self._alignments[read] if read is not None else None
        differences = alignment.differences if alignment is not None else ()
        if not self.low_quality_box.isChecked():
            differences = tuple(d for d in differences if d.kind is not DifferenceKind.LOW_QUALITY)
        self._shown = list(differences)
        table = self.difference_table
        table.blockSignals(True)
        table.clearContents()
        table.setRowCount(len(differences))
        for row, difference in enumerate(differences):
            quality = "" if difference.quality is None else str(difference.quality)
            cells = (
                self.position_text(alignment, difference),
                kind_label(difference.kind),
                difference.reference_bases or "-",
                difference.read_bases or "-",
                quality,
            )
            for column, text in enumerate(cells):
                item = QTableWidgetItem(text)
                if difference.is_low_quality or difference.kind is DifferenceKind.LOW_QUALITY:
                    item.setForeground(self.palette().placeholderText())
                table.setItem(row, column, item)
        table.blockSignals(False)
        self.differences_panel.set_info(QLocale().toString(len(differences)) if alignment else "")
        self.view.set_current(read, None)
        notes = [message_text(message) for message in self._messages]
        if alignment is not None:
            if alignment.problem:
                notes.append(
                    self.tr("{0} is not placed: {1}.").format(
                        alignment.read.name, alignment.problem
                    )
                )
            notes.extend(f"{alignment.read.name}: {note}." for note in alignment.notes)
        self.notes_label.setText("\n".join(notes))
        self.notes_label.setVisible(bool(notes))
        self._update_actions()

    def _show_session_reads(self) -> None:
        session = self.reads.session_reads
        have = {id(read) for read in self.reads.reads}
        chosen = {self.session_list.row(item) for item in self.session_list.selectedItems()}
        self.session_list.blockSignals(True)
        self.session_list.clear()
        for row, read in enumerate(session):
            item = QListWidgetItem(read.name)
            source = Path(read.source).name if read.source else ""
            if id(read) in have:
                item.setText(self.tr("{0} (in this alignment)").format(read.name))
                item.setFlags(item.flags() & ~Qt.ItemFlag.ItemIsSelectable)
                item.setForeground(self.palette().placeholderText())
            item.setToolTip(read.source or read.name)
            if source and source != read.name:
                item.setText(f"{item.text()}  ·  {source}")
            self.session_list.addItem(item)
            item.setSelected(row in chosen and id(read) not in have)
        self.session_list.blockSignals(False)
        locale = QLocale()
        self.read_tabs.setTabText(
            0, self.tr("This Alignment ({0})").format(locale.toString(len(self.reads.reads)))
        )
        self.read_tabs.setTabText(1, self.tr("Session ({0})").format(locale.toString(len(session))))
        self.read_tabs.setTabToolTip(
            1, self.tr("All reads added in this session, for any file. Double-click to add one.")
        )

    def _update_actions(self) -> None:
        on_file = self.read_tabs.currentWidget() is self.read_list
        self.add_button.setVisible(on_file)
        self.remove_button.setVisible(on_file)
        self.add_session_button.setVisible(not on_file)
        self.add_session_action.setEnabled(
            self.reads.reference is not None and bool(self.chosen_session_reads())
        )
        self.remove_action.setEnabled(self.current_read() is not None)
        has_differences = bool(self._shown)
        self.next_action.setEnabled(has_differences)
        self.previous_action.setEnabled(has_differences)
        self.export_action.setEnabled(self.view.layout_ is not None)

    # ------------------------------------------------------------------ choosing

    def _select(self, location) -> None:
        self._selecting = True
        try:
            self.selection.select_location(location)
        finally:
            self._selecting = False

    def _on_read_changed(self, row: int) -> None:
        self._show_differences()
        if row < 0 or row >= len(self._alignments):
            return
        alignment = self._alignments[row]
        if alignment.is_placed:
            self.view.scroll_to_read(row)
            layout = self.view.layout_
            index = self.view.placed_index(row)
            self.view.scroll_to_column(layout.columns_of(index)[0])

    def _on_difference_changed(self, row: int, *_) -> None:
        read = self.current_read()
        if read is None or not 0 <= row < len(self._shown):
            return
        alignment = self._alignments[read]
        difference = self._shown[row]
        self.view.set_current(read, difference)
        index = self.view.placed_index(read)
        if index is not None:
            self.view.scroll_to_read(read)
            self.view.scroll_to_column(self.view.layout_.columns_of(index)[difference.first_column])
        self._select(alignment.location_of(difference))

    def _on_column_clicked(self, read: int, column: int) -> None:
        layout = self.view.layout_
        if layout is None:
            return
        self._select(layout.location_at(column))
        if read < 0:
            return
        if self.read_list.currentRow() != read:
            self.read_list.blockSignals(True)
            self.read_list.setCurrentRow(read)
            self.read_list.blockSignals(False)
            self._show_differences()
        index = self.view.placed_index(read)
        j = layout.column_in_read(index, column)
        if j is None:
            return
        for row, difference in enumerate(self._shown):
            if difference.first_column <= j <= difference.last_column:
                self.difference_table.blockSignals(True)
                self.difference_table.setCurrentCell(row, 0)
                self.difference_table.blockSignals(False)
                self.view.set_current(read, difference)
                return

    def _on_feature_clicked(self, index: int) -> None:
        record = self.reads.reference
        if record is not None and 0 <= index < len(record.features):
            self._selecting = True
            try:
                self.selection.select_feature(index, record.features[index].location)
            finally:
                self._selecting = False

    def _on_selection_changed(self) -> None:
        location = self.selection.location
        self.view.set_selection(location)
        if not self._selecting and location is not None and self.isVisible():
            self.view.ensure_visible(location)

    def _on_reads_changed(self) -> None:
        self._stale = True
        if self.isVisible():
            self.show_alignments()

    # ------------------------------------------------------------------ events

    def showEvent(self, event: QShowEvent) -> None:
        # The record may have been edited or another one chosen while the tab was hidden.
        self.refresh()
        if self._stale:
            self.show_alignments()
        super().showEvent(event)

    def dragEnterEvent(self, event: QDragEnterEvent) -> None:
        if dropped_files(event):
            event.acceptProposedAction()

    def dropEvent(self, event: QDropEvent) -> None:
        paths = dropped_files(event)
        if paths:
            event.acceptProposedAction()
            self.add_read_files(paths)


def dropped_files(event: QDragEnterEvent | QDropEvent) -> list[Path]:
    """The local files dragged onto a widget."""
    mime = event.mimeData()
    if not mime.hasUrls():
        return []
    return [
        Path(url.toLocalFile())
        for url in mime.urls()
        if url.isLocalFile() and Path(url.toLocalFile()).is_file()
    ]
