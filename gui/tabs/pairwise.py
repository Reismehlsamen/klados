"""The pairwise tab: two sequences, DNA or protein, laid against each other.

The sequences are chosen from the record of the tab's source, the file it was opened
from (the whole record, the selection, a feature's bases or a CDS's protein), from the
records of all open files, from other files and from pasted text (``gui/pairwise.py``
keeps them). Opened from the start page, the tab has no source and takes sequences from
the rest. It changes no record. It has its own actions (aligning, going from difference
to difference, export), so that the main window only opens it. A click on letters of a
sequence from the source's record, or on a difference, selects those bases, which the
file's tab shows when it comes back (``gui/tabs/linked.py``).
"""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING

from PySide6.QtCore import QCoreApplication, QLocale, Qt, Signal
from PySide6.QtGui import QAction, QDragEnterEvent, QDropEvent, QKeySequence
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QCheckBox,
    QComboBox,
    QDialog,
    QDoubleSpinBox,
    QFileDialog,
    QGridLayout,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from core.align import (
    DNA_MATRICES,
    PROTEIN_MATRICES,
    AlignMode,
    AlignSource,
    ColumnKind,
    PairwiseDifference,
    PairwiseSettings,
    SequenceKind,
)
from core.align.pairwise import (
    DEFAULT_GAP_EXTEND,
    DEFAULT_GAP_OPEN,
    DEFAULT_MATCH,
    DEFAULT_MISMATCH,
)
from core.io import (
    AlignmentFormat,
    SequenceFileError,
    alignment_format_for_suffix,
    readable_formats,
    write_alignment,
)
from core.model import Location
from gui.dialog_frame import StepDialog, form_layout, page
from gui.export import EXPORT_SUFFIXES
from gui.i18n import message_text
from gui.icons import icon
from gui.pairwise import RECORD, Candidate, PairwiseRun, PairwiseSession
from gui.pairwise_view import PairwiseView, column_kind_label
from gui.panel import Panel, secondary, tool_button
from gui.sequence_paint import sequence_font
from gui.spacing import SPACE_S
from gui.tabs.linked import RecordTab
from gui.tabs.sequencing import dropped_files

if TYPE_CHECKING:
    from gui.main_window import MainWindow
    from gui.open_files import OpenFile

_OPEN = "open file"
_PASTE = "paste"


class SourceBox(QComboBox):
    """A choice of sequence that offers the current choices each time it opens."""

    about_to_open = Signal()

    def showPopup(self) -> None:
        self.about_to_open.emit()
        super().showPopup()


class PasteDialog(StepDialog):
    """Type or paste a sequence, as FASTA or bare letters."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(self.tr("Paste Sequence"), parent)
        self.name_edit = QLineEdit()
        self.name_edit.setPlaceholderText(self.tr("Pasted sequence"))
        self.name_edit.setMinimumWidth(280)
        self.text_edit = QPlainTextEdit()
        self.text_edit.setPlaceholderText(
            self.tr("DNA or protein, bare or as FASTA; several FASTA records are possible.")
        )
        self.text_edit.setFont(sequence_font())
        self.text_edit.textChanged.connect(lambda: self.set_message(""))
        form = form_layout()
        form.addRow(self.tr("Name"), self.name_edit)
        body, layout = page()
        layout.addLayout(form)
        layout.addSpacing(SPACE_S)
        layout.addWidget(self.text_edit, stretch=1)
        self.add_step(
            self.tr("Sequence"),
            body,
            help=self.tr("FASTA records keep their own names; the name here is for bare letters."),
            next_text=self.tr("Add"),
        )
        self.resize(560, 420)
        self.text_edit.setFocus()

    def finish(self) -> None:
        if not self.text_edit.toPlainText().strip():
            self.set_message(self.tr("Paste a sequence first."), warning=True)
            self.text_edit.setFocus()
            return
        self.accept()


def title() -> str:
    return QCoreApplication.translate("PairwiseTab", "Pairwise Alignment")


class PairwiseTab(RecordTab):
    def __init__(
        self, window: MainWindow, source: OpenFile | None, parent: QWidget | None = None
    ) -> None:
        super().__init__(window, source, title, parent)
        # The records of all open files, with the name of their tab.
        self.open_records = window._open_records
        self.session = PairwiseSession(self)
        window.alignment_history.watch_pairwise(self.session, source)
        self.setAcceptDrops(True)
        self._candidates: list[Candidate] = []
        self._shown: list[PairwiseDifference] = []
        self._selecting = False
        self._last_directory = Path.home()
        self._messages: list[str] = []
        self._kind_chosen = False  # the user set DNA or protein by hand

        self.align_action = self._action(
            self.tr("&Align"), self.align, "next", QKeySequence("Ctrl+Return")
        )
        self.align_action.setToolTip(self.tr("Align the two sequences with these settings"))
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
        self.export_action.setToolTip(
            self.tr("Save as FASTA or Clustal, or what is in view as PNG, SVG or PDF")
        )

        # Sequences and settings.
        self.first_box = self._source_box()
        self.second_box = self._source_box()
        self.swap_button = QPushButton(self.tr("Swap"))
        self.swap_button.setToolTip(self.tr("Exchange A and B"))
        self.swap_button.clicked.connect(self.swap)
        self.kind_box = QComboBox()
        self.kind_box.addItem(self.tr("DNA"), SequenceKind.DNA)
        self.kind_box.addItem(self.tr("Protein"), SequenceKind.PROTEIN)
        self.kind_box.activated.connect(self._on_kind_chosen)
        self.mode_box = QComboBox()
        self.mode_box.addItem(self.tr("Global"), AlignMode.GLOBAL)
        self.mode_box.addItem(self.tr("Global, free end gaps"), AlignMode.ENDS_FREE)
        self.mode_box.addItem(self.tr("Local"), AlignMode.LOCAL)
        self.mode_box.setToolTip(
            self.tr(
                "Global: end to end. Free end gaps: end to end, but overhanging ends cost "
                "nothing, for a gene inside a longer sequence. Local: the best-matching "
                "stretch only."
            )
        )
        self.matrix_box = QComboBox()
        self.matrix_box.currentIndexChanged.connect(self._update_score_boxes)
        self.match_spin = self._spin(DEFAULT_MATCH, 0.5, 20)
        self.mismatch_spin = self._spin(DEFAULT_MISMATCH, 0, 20)
        self.gap_open_spin = self._spin(DEFAULT_GAP_OPEN, 0, 50)
        self.gap_extend_spin = self._spin(DEFAULT_GAP_EXTEND, 0, 50)
        self.origins_box = QCheckBox(self.tr("Match origins of circles"))
        self.origins_box.setChecked(True)
        self.origins_box.setToolTip(
            self.tr(
                "Two circular molecules may start at different places or be written from "
                "different strands; turn B onto A first"
            )
        )
        self.align_button = QPushButton(self.tr("Align"))
        self.align_button.setDefault(True)
        self.align_button.clicked.connect(self.align)

        grid = QGridLayout()
        grid.setColumnStretch(1, 1)
        grid.addWidget(QLabel(self.tr("A:")), 0, 0)
        grid.addWidget(self.first_box, 0, 1)
        grid.addWidget(QLabel(self.tr("B:")), 1, 0)
        grid.addWidget(self.second_box, 1, 1)
        grid.addWidget(self.swap_button, 0, 2, 2, 1)
        options = QHBoxLayout()
        for label, widget in (
            (self.tr("Type:"), self.kind_box),
            (self.tr("Mode:"), self.mode_box),
            (self.tr("Scores:"), self.matrix_box),
            (self.tr("Match:"), self.match_spin),
            (self.tr("Mismatch:"), self.mismatch_spin),
            (self.tr("Gap open:"), self.gap_open_spin),
            (self.tr("Gap extension:"), self.gap_extend_spin),
        ):
            caption = QLabel(label)
            caption.setBuddy(widget)
            widget.setProperty("caption", caption)
            options.addWidget(caption)
            options.addWidget(widget)
        options.addWidget(self.origins_box)
        options.addStretch(1)
        options.addWidget(self.align_button)
        choose = QWidget()
        choose_layout = QVBoxLayout(choose)
        choose_layout.addLayout(grid)
        choose_layout.addLayout(options)
        self.sequences_panel = Panel(self.tr("Sequences"), choose)

        # The alignment.
        self.view = PairwiseView()
        self.view.column_clicked.connect(self._on_column_clicked)
        self.alignment_panel = Panel(self.tr("Alignment"), self.view)
        for action in (self.previous_action, self.next_action, self.export_action):
            self.alignment_panel.add_tool(tool_button(action))

        self.difference_table = QTableWidget(0, 5)
        self.difference_table.setHorizontalHeaderLabels(
            [
                self.tr("Kind"),
                self.tr("Position A"),
                self.tr("A"),
                self.tr("Position B"),
                self.tr("B"),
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
        self.similar_box = QCheckBox(self.tr("Similar"))
        self.similar_box.setToolTip(
            self.tr(
                "Also list pairs that differ but are similar (a code such as R for A, or a "
                "conservative amino acid)"
            )
        )
        self.similar_box.toggled.connect(lambda _: self._show_differences())
        self.differences_panel = Panel(self.tr("Differences"), table)
        self.differences_panel.add_tool(self.similar_box)

        self.summary_label = QLabel()
        self.summary_label.setTextFormat(Qt.TextFormat.PlainText)
        self.summary_label.setAlignment(Qt.AlignmentFlag.AlignTop | Qt.AlignmentFlag.AlignLeft)
        self.summary_label.setWordWrap(True)
        self.summary_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.summary_label.setContentsMargins(8, 4, 8, 4)
        self.summary_panel = Panel(self.tr("Summary"), self.summary_label)

        lower = QSplitter(Qt.Orientation.Horizontal)
        lower.addWidget(self.differences_panel)
        lower.addWidget(self.summary_panel)
        lower.setSizes([700, 400])
        body = QSplitter(Qt.Orientation.Vertical)
        body.addWidget(self.alignment_panel)
        body.addWidget(lower)
        body.setSizes([240, 300])
        for splitter in (lower, body):
            splitter.setHandleWidth(8)
            splitter.setChildrenCollapsible(False)
        self.notes_label = secondary(QLabel())
        self.notes_label.setWordWrap(True)
        self.notes_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.notes_label.hide()
        layout = self.content_layout
        layout.setContentsMargins(SPACE_S, SPACE_S, SPACE_S, SPACE_S)
        layout.addWidget(self.sequences_panel)
        layout.addWidget(body, stretch=1)
        layout.addWidget(self.notes_label)

        self.session.changed.connect(self._show_run)
        self._fill_matrices()
        self.refresh_candidates()
        self._show_run()

    def _action(self, text: str, slot, icon_name: str, shortcut=None) -> QAction:
        action = QAction(icon(icon_name), text, self)
        action.triggered.connect(slot)
        if shortcut is not None:
            action.setShortcut(shortcut)
            action.setShortcutContext(Qt.ShortcutContext.WindowShortcut)
        self.addAction(action)
        return action

    def _source_box(self) -> SourceBox:
        box = SourceBox()
        box.setMinimumContentsLength(40)
        box.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        box.about_to_open.connect(self.refresh_candidates)
        box.activated.connect(lambda _index, box=box: self._on_source_chosen(box))
        return box

    @staticmethod
    def _spin(value: float, low: float, high: float) -> QDoubleSpinBox:
        spin = QDoubleSpinBox()
        spin.setRange(low, high)
        spin.setDecimals(1)
        spin.setSingleStep(0.5)
        spin.setValue(value)
        return spin

    # ------------------------------------------------------------------ choices

    def refresh_candidates(self) -> None:
        """Offer what can be aligned now; the choices made stay where they still exist."""
        record = self.source_record()
        self._candidates = self.session.candidates(
            record, self.selection.location, self.open_records()
        )
        for box in (self.first_box, self.second_box):
            kept = box.currentData()
            box.blockSignals(True)
            box.clear()
            box.addItem(self.tr("(choose a sequence)"), None)
            for candidate in self._candidates:
                box.addItem(candidate.label, candidate.key)
            box.insertSeparator(box.count())
            box.addItem(icon("open"), self.tr("Open File..."), _OPEN)
            box.addItem(self.tr("Paste Sequence..."), _PASTE)
            index = box.findData(kept) if kept is not None else -1
            if index < 0 and box is self.first_box and record is not None and kept is None:
                index = box.findData(RECORD)
            box.setCurrentIndex(max(index, 0))
            box.blockSignals(False)
        self._suggest_kind()

    def chosen(self, box: QComboBox) -> AlignSource | None:
        key = box.currentData()
        return next((c.source for c in self._candidates if c.key == key), None)

    def choose(self, box: QComboBox, key: str) -> bool:
        """Choose a sequence by its key; False if there is none of that key."""
        index = box.findData(key)
        if index < 0:
            return False
        box.setCurrentIndex(index)
        self._suggest_kind()
        return True

    def add_files(self, paths: list[Path], box: QComboBox | None = None) -> list[str]:
        """Read the sequences of files and offer them; the first goes into ``box`` (or into
        B, then A, whichever is empty). Returns the messages."""
        keys, self._messages = self.session.add_files(paths)
        if paths:
            self._last_directory = Path(paths[-1]).parent
        self._take(keys, box)
        self._show_notes()
        return self._messages

    def add_text(self, text: str, name: str = "", box: QComboBox | None = None) -> None:
        """Offer the sequences of pasted text. Raises ``ValueError`` if there is none."""
        keys, self._messages = self.session.add_text(text, name)
        self._take(keys, box)
        self._show_notes()

    def _take(self, keys: list[str], box: QComboBox | None) -> None:
        self.refresh_candidates()
        if not keys:
            return
        if box is None:
            box = self.first_box if self.first_box.currentData() is None else self.second_box
        self.choose(box, keys[0])
        other = self.second_box if box is self.first_box else self.first_box
        if len(keys) > 1 and other.currentData() is None:
            self.choose(other, keys[1])

    def _on_source_chosen(self, box: SourceBox) -> None:
        key = box.currentData()
        if key == _OPEN:
            box.setCurrentIndex(0)
            patterns = " ".join(
                f"*{suffix}" for fmt in readable_formats() for suffix in fmt.extensions
            )
            names, _ = QFileDialog.getOpenFileNames(
                self,
                self.tr("Open sequences to align"),
                str(self._last_directory),
                self.tr("Sequence files ({0});;All files (*)").format(patterns),
            )
            if names:
                self.add_files([Path(name) for name in names], box)
        elif key == _PASTE:
            box.setCurrentIndex(0)
            dialog = PasteDialog(self)
            if dialog.exec() == QDialog.DialogCode.Accepted:
                try:
                    self.add_text(dialog.text_edit.toPlainText(), dialog.name_edit.text(), box)
                except ValueError as error:
                    QMessageBox.warning(self, self.tr("No sequence"), str(error))
            dialog.deleteLater()
        else:
            self._suggest_kind()

    def swap(self) -> None:
        first, second = self.first_box.currentIndex(), self.second_box.currentIndex()
        self.first_box.setCurrentIndex(second)
        self.second_box.setCurrentIndex(first)

    # ------------------------------------------------------------------ settings

    def _suggest_kind(self) -> None:
        """Protein if a chosen sequence is one, DNA otherwise, unless set by hand."""
        if self._kind_chosen:
            return
        sources = [s for s in (self.chosen(self.first_box), self.chosen(self.second_box)) if s]
        kind = (
            SequenceKind.PROTEIN
            if any(s.kind is SequenceKind.PROTEIN for s in sources)
            else SequenceKind.DNA
        )
        if self.kind_box.currentData() is not kind:
            self.kind_box.setCurrentIndex(self.kind_box.findData(kind))
            self._fill_matrices()

    def _on_kind_chosen(self, _index: int) -> None:
        self._kind_chosen = True
        self._fill_matrices()

    def set_kind(self, kind: SequenceKind) -> None:
        """Align as DNA or protein from now on, whatever the sequences suggest."""
        self.kind_box.setCurrentIndex(self.kind_box.findData(kind))
        self._on_kind_chosen(self.kind_box.currentIndex())

    def _fill_matrices(self) -> None:
        kind = self.kind_box.currentData()
        names = DNA_MATRICES if kind is SequenceKind.DNA else PROTEIN_MATRICES
        default = PairwiseSettings(kind=kind).matrix_name
        self.matrix_box.blockSignals(True)
        self.matrix_box.clear()
        for name in names:
            text = self.tr("Simple") if name == "Simple" else name
            self.matrix_box.addItem(text, name)
        self.matrix_box.setCurrentIndex(self.matrix_box.findData(default))
        self.matrix_box.blockSignals(False)
        self.origins_box.setEnabled(kind is SequenceKind.DNA)
        self._update_score_boxes()

    def _update_score_boxes(self) -> None:
        simple = self.matrix_box.currentData() == "Simple"
        for spin in (self.match_spin, self.mismatch_spin):
            spin.setVisible(simple)
            spin.property("caption").setVisible(simple)

    def settings(self) -> PairwiseSettings:
        return PairwiseSettings(
            kind=self.kind_box.currentData(),
            mode=self.mode_box.currentData(),
            matrix=self.matrix_box.currentData() or "",
            gap_open=self.gap_open_spin.value(),
            gap_extend=self.gap_extend_spin.value(),
            match=self.match_spin.value(),
            mismatch=self.mismatch_spin.value(),
        )

    def set_mode(self, mode: AlignMode) -> None:
        self.mode_box.setCurrentIndex(self.mode_box.findData(mode))

    # ------------------------------------------------------------------ aligning

    def align(self) -> PairwiseRun | None:
        """Align the two chosen sequences; the result is shown."""
        self.refresh_candidates()
        self.session.settings = self.settings()
        self.session.match_origins = self.origins_box.isChecked()
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            return self.session.align(self.chosen(self.first_box), self.chosen(self.second_box))
        finally:
            QApplication.restoreOverrideCursor()

    @property
    def run(self) -> PairwiseRun | None:
        return self.session.run

    def _show_run(self) -> None:
        run = self.session.run
        if run is None:
            message = self.session.problem or self.tr(
                "Choose two sequences, A and B, and press Align. Sequences come from the "
                "open files, from other files (drop them here) or from pasted text."
            )
            self.view.set_alignment(None, message=message)
        else:
            self.view.set_alignment(
                run.alignment,
                (run.first.name, run.second.name),
                (run.first.original_index, run.second.original_index),
            )
        self.summary_label.setText(self.summary_text(run) if run is not None else "")
        self._show_differences()

    def summary_text(self, run: PairwiseRun) -> str:
        """The figures of an alignment, as the summary shows them."""
        alignment = run.alignment
        locale = QLocale()
        columns = len(alignment)
        unit = self.tr("bp") if alignment.settings.kind is SequenceKind.DNA else self.tr("aa")

        def share(count: int) -> str:
            return self.tr("{0} of {1} ({2} %)").format(
                locale.toString(count),
                locale.toString(columns),
                locale.toString(count / columns * 100 if columns else 0.0, "f", 1),
            )

        first_start, first_end = alignment.first_range
        second_start, second_end = alignment.second_range
        settings = alignment.settings
        if settings.matrix_name == "Simple":
            scores = self.tr("match {0}, mismatch -{1}").format(
                locale.toString(settings.match), locale.toString(settings.mismatch)
            )
        else:
            scores = settings.matrix_name
        lines = [
            self.tr("A: {0}, {1} {2}").format(
                run.first.name, locale.toString(len(run.first)), unit
            ),
            self.tr("B: {0}, {1} {2}").format(
                run.second.name, locale.toString(len(run.second)), unit
            ),
            "",
            self.tr("Identity: {0}").format(share(alignment.identities)),
            self.tr("Similarity: {0}").format(share(alignment.similarities)),
            self.tr("Gaps: {0}").format(share(alignment.gaps)),
            self.tr("Score: {0}").format(locale.toString(alignment.score, "f", 1)),
            "",
            self.tr("{0} alignment, {1}, gap open {2}, extension {3}").format(
                self._mode_text(settings.mode),
                scores,
                locale.toString(settings.gap_open),
                locale.toString(settings.gap_extend),
            ),
        ]
        if settings.mode is AlignMode.LOCAL:
            lines.append(
                self.tr("Aligned: A {0}-{1}, B {2}-{3}").format(
                    *(
                        locale.toString(value)
                        for value in (
                            run.first.original_index(first_start) + 1,
                            run.first.original_index(first_end - 1) + 1,
                            run.second.original_index(second_start) + 1,
                            run.second.original_index(second_end - 1) + 1,
                        )
                    )
                )
            )
        lines.append(self.tr("Identity counts identical columns of all columns, gaps included."))
        return "\n".join(lines)

    def _mode_text(self, mode: AlignMode) -> str:
        return {
            AlignMode.GLOBAL: self.tr("Global"),
            AlignMode.ENDS_FREE: self.tr("Global (free end gaps)"),
            AlignMode.LOCAL: self.tr("Local"),
        }[mode]

    # ------------------------------------------------------------------ differences

    def shown_differences(self) -> list[PairwiseDifference]:
        return list(self._shown)

    def current_difference(self) -> PairwiseDifference | None:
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

    def position_text(self, source: AlignSource, start: int, length: int) -> str:
        """Where residues lie in a sequence as it came, 1-based; ``^`` between two residues
        for a gap."""
        locale = QLocale()
        total = len(source)
        if length == 0:
            if start <= 0 or start >= total:
                edge = 1 if start <= 0 else total
                return self.tr("at {0}").format(locale.toString(edge))
            before = source.original_index(start - 1) + 1
            after = source.original_index(start) + 1
            return f"{locale.toString(before)}^{locale.toString(after)}"
        first = source.original_index(start) + 1
        if length == 1:
            return locale.toString(first)
        last = source.original_index(start + length - 1) + 1
        return f"{locale.toString(first)}-{locale.toString(last)}"

    def _show_differences(self) -> None:
        run = self.session.run
        differences = run.alignment.differences if run is not None else ()
        if not self.similar_box.isChecked():
            differences = tuple(d for d in differences if d.kind is not ColumnKind.SIMILAR)
        self._shown = list(differences)
        table = self.difference_table
        table.blockSignals(True)
        table.clearContents()
        table.setRowCount(len(differences))
        for row, difference in enumerate(differences):
            cells = (
                column_kind_label(difference.kind),
                self.position_text(run.first, difference.first_start, difference.first_length),
                difference.first_residues or "-",
                self.position_text(run.second, difference.second_start, difference.second_length),
                difference.second_residues or "-",
            )
            for column, text in enumerate(cells):
                item = QTableWidgetItem(text)
                if difference.kind is ColumnKind.SIMILAR:
                    item.setForeground(self.palette().placeholderText())
                table.setItem(row, column, item)
        table.blockSignals(False)
        self.differences_panel.set_info(
            QLocale().toString(len(differences)) if run is not None else ""
        )
        self.view.set_current(None)
        self._show_notes()
        self._update_actions()

    def _show_notes(self) -> None:
        notes = [message_text(message) for message in self._messages]
        run = self.session.run
        if run is not None:
            notes.extend(run.notes)
        self.notes_label.setText("\n".join(notes))
        self.notes_label.setVisible(bool(notes))

    def _update_actions(self) -> None:
        has_differences = bool(self._shown)
        self.next_action.setEnabled(has_differences)
        self.previous_action.setEnabled(has_differences)
        self.export_action.setEnabled(self.session.run is not None)

    # ------------------------------------------------------------------ selecting

    def _select(self, location: Location | None) -> None:
        if location is None:
            return
        self._selecting = True
        try:
            self.selection.select_location(location)
        finally:
            self._selecting = False

    def location_of(self, which: str, start: int, length: int) -> Location | None:
        """The bases of the record shown behind residues of A (``first``) or B
        (``second``); for a gap the residues on both sides. ``None`` if that sequence does
        not come from the record shown."""
        run = self.session.run
        if run is None:
            return None
        source = run.first if which == "first" else run.second
        if not source.is_part_of(self.source_record()):
            return None
        if length == 0:
            start, length = start - 1, 2
            start = max(start, 0)
            length = min(start + length, len(source)) - start
        return source.locate(start, start + length)

    def _select_difference(self, difference: PairwiseDifference) -> None:
        location = self.location_of(
            "first", difference.first_start, difference.first_length
        ) or self.location_of("second", difference.second_start, difference.second_length)
        self._select(location)

    def _on_difference_changed(self, row: int, *_) -> None:
        if not 0 <= row < len(self._shown):
            return
        difference = self._shown[row]
        self.view.set_current(difference)
        self.view.scroll_to_column(difference.first_column)
        self._select_difference(difference)

    def _on_column_clicked(self, row: str, column: int) -> None:
        run = self.session.run
        if run is None:
            return
        self.view.mark_columns(column)
        alignment = run.alignment
        order = ("second", "first") if row.startswith("second") else ("first", "second")
        for which in order:
            columns = alignment.first_columns if which == "first" else alignment.second_columns
            index = columns[column]
            if index >= 0:
                location = self.location_of(which, index, 1)
            else:
                after = next((i for i in reversed(columns[:column]) if i >= 0), -1) + 1
                location = self.location_of(which, after, 0)
            if location is not None:
                self._select(location)
                break
        for table_row, difference in enumerate(self._shown):
            if difference.first_column <= column <= difference.last_column:
                self.difference_table.blockSignals(True)
                self.difference_table.setCurrentCell(table_row, 0)
                self.difference_table.blockSignals(False)
                self.view.set_current(difference)
                return

    # ------------------------------------------------------------------ export

    def export_rows(self) -> list[tuple[str, str]]:
        run = self.session.run
        if run is None:
            return []
        return [
            (run.first.name, run.alignment.aligned_first()),
            (run.second.name, run.alignment.aligned_second()),
        ]

    def export_to(self, path: Path) -> list[str]:
        """Write the alignment to a file, by its suffix: FASTA, Clustal, Clone Manager, or what
        is in view as PNG, SVG or PDF. Returns the warnings.

        Raises:
            ValueError: for an unknown suffix or without an alignment.
            SequenceFileError, OSError: if the file cannot be written.
        """
        run = self.session.run
        if run is None:
            raise ValueError("there is no alignment to export")
        fmt = alignment_format_for_suffix(path.suffix)
        if fmt is not None:
            conservation = run.alignment.match_line() if fmt is AlignmentFormat.CLUSTAL else None
            return write_alignment(path, self.export_rows(), fmt, conservation)
        if path.suffix.lower() in EXPORT_SUFFIXES:
            self.view.export(path)
            return []
        raise ValueError(f"cannot export an alignment as {path.suffix or '(no suffix)'}")

    def choose_and_export(self) -> None:
        run = self.session.run
        if run is None:
            return
        filters = [
            self.tr("Aligned FASTA (*.fasta *.fa *.fas)"),
            self.tr("Clustal (*.aln *.clustal)"),
            self.tr("Clone Manager alignment (*.am4)"),
            self.tr("PNG image of the view (*.png)"),
            self.tr("SVG drawing of the view (*.svg)"),
            self.tr("PDF document of the view (*.pdf)"),
        ]
        suffixes = (".fasta", ".aln", ".am4", ".png", ".svg", ".pdf")
        name, chosen = QFileDialog.getSaveFileName(
            self,
            self.tr("Export alignment"),
            str(self._last_directory / "alignment.fasta"),
            ";;".join(filters),
        )
        if not name:
            return
        path = Path(name)
        if not path.suffix and chosen in filters:
            path = path.with_suffix(suffixes[filters.index(chosen)])
        try:
            warnings = self.export_to(path)
        except (OSError, ValueError, SequenceFileError) as error:
            QMessageBox.critical(self, self.tr("Cannot export alignment"), str(error))
            return
        self._last_directory = path.parent
        self._messages = warnings
        self._show_notes()

    # ------------------------------------------------------------------ events

    def showEvent(self, event) -> None:
        super().showEvent(event)
        self.refresh_candidates()

    def may_close(self) -> bool:
        """An alignment its source does not list (none, or made after the source was
        closed) would be lost; a closed source's list is kept beside its file."""
        listed = self.source.alignments if self.source is not None else []
        run = self.session.run
        return run is None or any(entry.content is run for entry in listed)

    def dragEnterEvent(self, event: QDragEnterEvent) -> None:
        if dropped_files(event):
            event.acceptProposedAction()

    def dropEvent(self, event: QDropEvent) -> None:
        paths = dropped_files(event)
        if paths:
            event.acceptProposedAction()
            self.add_files(paths)
