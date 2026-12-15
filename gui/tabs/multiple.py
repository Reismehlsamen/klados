"""The multiple alignment tab: many sequences, DNA or protein, aligned by MAFFT.

The tab is open at most once. It works on the file it was last opened from, its source
(:meth:`MultipleTab.follow`), as the window it replaces worked on the file shown: the
sequences come from the same places as in the pairwise alignment (the source's record,
its selection and features, the records of all open files, files, pasted text;
``gui/pairwise.SourceCatalog``) and are collected in a list, and new alignments are noted
in the source (``gui/alignment_history.py``). MAFFT runs in the background
(``gui/multiple.py``) and can be cancelled; closing the tab stops it. Without MAFFT the tab
says where it is looked for and lets the user choose it; nothing else in Klados needs it.
A click on a residue of a sequence from the source's record selects that base, which the
file's tab shows when it comes back (``gui/tabs/linked.py``). Aligning, opening, export and
the MAFFT program are commands of the window that act on this tab while it is shown
(``gui/multiple_commands.py``), so that the palette lists them.

An alignment can also be opened from a file, and the gaps of the one shown can be moved by
hand (``core/align/edit.py``); every step can be undone (``session.undo_stack``). Sequences
themselves are never changed here.
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import TYPE_CHECKING

from PySide6.QtCore import QCoreApplication, QLocale, Qt
from PySide6.QtGui import QAction, QCloseEvent, QDragEnterEvent, QDropEvent, QKeySequence
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDialog,
    QFileDialog,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QListWidget,
    QMenu,
    QMessageBox,
    QPushButton,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from core.align import (
    AlignmentEditError,
    AlignSource,
    MafftMethod,
    MultipleAlignment,
    SequenceKind,
    alignment_from_rows,
    empty_columns,
    insert_gaps,
    move_rows,
    remove_empty_columns,
    remove_gaps,
    remove_rows,
    slide,
)
from core.io import (
    AlignmentFormat,
    SequenceFileError,
    alignment_format_for_suffix,
    read_alignment,
    readable_alignment_suffixes,
    readable_formats,
    write_alignment,
)
from gui.export import EXPORT_SUFFIXES
from gui.i18n import message_text
from gui.icons import icon
from gui.multiple import MultipleSession
from gui.multiple_layout import Block
from gui.multiple_view import MultipleView
from gui.pairwise import SourceCatalog
from gui.panel import Panel, secondary, tool_button
from gui.spacing import SPACE_S
from gui.tabs.linked import RecordTab
from gui.tabs.pairwise import PasteDialog
from gui.tabs.sequencing import dropped_files

if TYPE_CHECKING:
    from gui.main_window import MainWindow
    from gui.open_files import OpenFile


def title() -> str:
    return QCoreApplication.translate("MultipleTab", "Multiple Alignment")


class MultipleTab(RecordTab):
    def __init__(
        self, window: MainWindow, source: OpenFile | None, parent: QWidget | None = None
    ) -> None:
        super().__init__(window, source, title, parent)
        # The records of all open files, with the name of their tab.
        self.open_records = window._open_records
        self.catalog = SourceCatalog(self)
        self.session = MultipleSession(self)
        window.alignment_history.watch_multiple(self.session, lambda: self.source)
        self.setAcceptDrops(True)
        self._last_directory = Path.home()
        self._messages: list[str] = []
        self._edit_problem = ""
        self._kind_chosen = False

        self.remove_action = self._action(self.tr("&Remove Sequence"), self.remove, "delete")
        stack = self.session.undo_stack
        self.undo_action = stack.createUndoAction(self, self.tr("&Undo"))
        self.redo_action = stack.createRedoAction(self, self.tr("&Redo"))
        for action, name, key in (
            (self.undo_action, "undo", QKeySequence.StandardKey.Undo),
            (self.redo_action, "redo", QKeySequence.StandardKey.Redo),
        ):
            action.setIcon(icon(name))
            action.setShortcuts(QKeySequence.keyBindings(key))
            action.setShortcutContext(Qt.ShortcutContext.WindowShortcut)
            self.addAction(action)
        self._build_edit_menu()

        # Sequences.
        self.source_list = QListWidget()
        self.source_list.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.source_list.currentRowChanged.connect(lambda _: self._update_actions())
        self.add_menu = QMenu(self)
        self.add_menu.aboutToShow.connect(self._fill_add_menu)
        self.add_button = QToolButton()
        self.add_button.setIcon(icon("add"))
        self.add_button.setToolTip(self.tr("Add sequences"))
        self.add_button.setAutoRaise(True)
        self.add_button.setMenu(self.add_menu)
        self.add_button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self.sources_panel = Panel(self.tr("Sequences"), self.source_list)
        self.sources_panel.add_tool(self.add_button)
        self.sources_panel.add_tool(tool_button(self.remove_action))

        self.kind_box = QComboBox()
        self.kind_box.addItem(self.tr("DNA"), SequenceKind.DNA)
        self.kind_box.addItem(self.tr("Protein"), SequenceKind.PROTEIN)
        self.kind_box.activated.connect(self._on_kind_chosen)
        self.method_box = QComboBox()
        for method, text, tip in (
            (
                MafftMethod.AUTO,
                self.tr("Automatic"),
                self.tr("MAFFT picks the method by the size of the input"),
            ),
            (
                MafftMethod.FAST,
                self.tr("Fast (FFT-NS-2)"),
                self.tr("For many or long sequences that are much alike"),
            ),
            (
                MafftMethod.LOCAL,
                self.tr("Local (L-INS-i)"),
                self.tr("Accurate; one part in common, with different ends"),
            ),
            (
                MafftMethod.GLOBAL,
                self.tr("Global (G-INS-i)"),
                self.tr("Accurate; alike from end to end, of similar lengths"),
            ),
            (
                MafftMethod.LARGE_GAPS,
                self.tr("Large gaps (E-INS-i)"),
                self.tr("Accurate; several parts in common with long gaps, as cDNA and genome"),
            ),
        ):
            self.method_box.addItem(text, method)
            self.method_box.setItemData(
                self.method_box.count() - 1, tip, Qt.ItemDataRole.ToolTipRole
            )
        self.method_box.setToolTip(
            self.tr("The accurate methods are meant for up to some 200 sequences")
        )
        self.direction_box = QCheckBox(self.tr("Turn other strands"))
        self.direction_box.setChecked(True)
        self.direction_box.setToolTip(
            self.tr("Read DNA on its other strand where it fits the first sequence better that way")
        )
        self.kind_box.currentIndexChanged.connect(self._update_dna_options)
        self.origins_box = QCheckBox(self.tr("Match origins of circles"))
        self.origins_box.setChecked(True)
        self.origins_box.setToolTip(
            self.tr("Turn circular molecules onto the first one before aligning")
        )
        self.align_button = QPushButton(self.tr("Align"))
        self.align_button.setDefault(True)
        self.align_button.clicked.connect(self._align_or_cancel)
        self.program_label = secondary(QLabel())
        self.program_label.setWordWrap(True)
        program_button = QPushButton(self.tr("MAFFT Program..."))
        program_button.clicked.connect(self.choose_program)
        options = QHBoxLayout()
        options.addWidget(QLabel(self.tr("Type:")))
        options.addWidget(self.kind_box)
        options.addWidget(QLabel(self.tr("Method:")))
        options.addWidget(self.method_box)
        options.addStretch(1)
        options.addWidget(self.align_button)
        side = QWidget()
        side_layout = QVBoxLayout(side)
        side_layout.setContentsMargins(0, 0, 0, 0)
        side_layout.addWidget(self.sources_panel, stretch=1)
        turning = QHBoxLayout()
        turning.addWidget(self.origins_box)
        turning.addWidget(self.direction_box)
        turning.addStretch(1)
        side_layout.addLayout(options)
        side_layout.addLayout(turning)
        program_row = QHBoxLayout()
        program_row.addWidget(self.program_label, stretch=1)
        program_row.addWidget(program_button)
        side_layout.addLayout(program_row)

        # Result.
        self.view = MultipleView()
        self.view.residue_clicked.connect(self._on_residue_clicked)
        self.view.block_changed.connect(self._on_block_changed)
        self.view.slide_wanted.connect(self.slide_selection)
        self.view.gaps_wanted.connect(self.insert_gaps)
        self.view.gaps_unwanted.connect(self.remove_gaps)
        self.view.rows_move_wanted.connect(self.move_rows)
        self.alignment_panel = Panel(self.tr("Alignment"), self.view)
        self.alignment_panel.add_tool(tool_button(window.multiple_open_action))
        self.alignment_panel.add_tool(tool_button(self.undo_action))
        self.alignment_panel.add_tool(tool_button(self.redo_action))
        self.alignment_panel.add_tool(self.edit_button)
        self.alignment_panel.add_tool(tool_button(window.multiple_export_action))
        self.identity_table = QTableWidget(0, 0)
        self.identity_table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.identity_table.setWordWrap(False)
        self.identity_table.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeMode.ResizeToContents
        )
        self.identity_table.setToolTip(
            self.tr(
                "Identity in percent: identical columns of the columns where either sequence "
                "has a residue"
            )
        )
        self.identity_panel = Panel(self.tr("Identity %"), self.identity_table)

        top = QSplitter(Qt.Orientation.Horizontal)
        top.addWidget(side)
        top.addWidget(self.identity_panel)
        top.setSizes([520, 580])
        body = QSplitter(Qt.Orientation.Vertical)
        body.addWidget(top)
        body.addWidget(self.alignment_panel)
        body.setSizes([260, 420])
        for splitter in (top, body):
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

        self.session.changed.connect(self._show)
        self._update_dna_options()
        self._show()

    def _build_edit_menu(self) -> None:
        self.edit_menu = QMenu(self)
        self.edit_menu.setToolTipsVisible(True)

        def add(text: str, keys: str, slot, tip: str = "") -> QAction:
            # The keys work in the view (``MultipleView.keyPressEvent``); here they are named.
            action = QAction(f"{text}\t{keys}" if keys else text, self)
            action.triggered.connect(lambda _=False: slot())
            if tip:
                action.setToolTip(tip)
            self.edit_menu.addAction(action)
            return action

        self.insert_gaps_action = add(
            self.tr("&Insert Gaps"),
            self.tr("Space"),
            self.insert_gaps,
            self.tr("Before the selected columns, as many as are selected, in the selected rows"),
        )
        self.remove_gaps_action = add(
            self.tr("&Remove Gaps"),
            self.tr("Del"),
            self.remove_gaps,
            self.tr("The selected ones; residues are never removed"),
        )
        alt = "⌥" if sys.platform == "darwin" else self.tr("Alt+")
        self.slide_left_action = add(
            self.tr("Slide &Left"), f"{alt}←", lambda: self.slide_selection(-1)
        )
        self.slide_right_action = add(
            self.tr("Slide Ri&ght"), f"{alt}→", lambda: self.slide_selection(1)
        )
        self.edit_menu.addSeparator()
        self.empty_columns_action = add(
            self.tr("Remove &Empty Columns"), "", self.remove_empty_columns
        )
        self.edit_menu.addSeparator()
        self.row_up_action = add(self.tr("Move Row &Up"), f"{alt}↑", lambda: self.move_rows(-1))
        self.row_down_action = add(self.tr("Move Row &Down"), f"{alt}↓", lambda: self.move_rows(1))
        self.remove_rows_action = add(
            self.tr("Remove Ro&w"),
            "",
            self.remove_rows,
            self.tr("From the alignment; the sequence stays in the list"),
        )
        self.edit_button = QToolButton()
        self.edit_button.setIcon(icon("edit"))
        self.edit_button.setToolTip(
            self.tr("Edit the alignment: move its gaps and rows (drag with {0} to slide)").format(
                "⌘" if sys.platform == "darwin" else self.tr("Ctrl")
            )
        )
        self.edit_button.setAutoRaise(True)
        self.edit_button.setMenu(self.edit_menu)
        self.edit_button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)

    def _action(self, text: str, slot, icon_name: str) -> QAction:
        action = QAction(icon(icon_name), text, self)
        action.triggered.connect(slot)
        self.addAction(action)
        return action

    def follow(self, source: OpenFile) -> None:
        """Work on this file from now on, as the window did on the file shown: its record
        and selection are offered, and new alignments are noted there."""
        if source is self.source:
            return
        self.source = source
        shown = source is self.main_window.open_files.current
        self.index = self.main_window.current_index if shown else source.record_index
        self._detached = False
        self.notice.hide()
        self.title_changed.emit()

    # ------------------------------------------------------------------ sequences

    def candidates(self):
        return self.catalog.candidates(
            self.source_record(), self.selection.location, self.open_records()
        )

    def _fill_add_menu(self) -> None:
        self.add_menu.clear()
        candidates = self.candidates()
        for candidate in candidates:
            action = self.add_menu.addAction(candidate.label)
            action.triggered.connect(
                lambda _=False, source=candidate.source: self.add_sources([source])
            )
        if candidates:
            self.add_menu.addSeparator()
        self.add_menu.addAction(icon("open"), self.tr("Open Files..."), self.choose_files)
        self.add_menu.addAction(self.tr("Paste Sequences..."), self.paste)

    def add_sources(self, sources: list[AlignSource]) -> None:
        self.session.add(sources)

    def add_files(self, paths: list[Path]) -> list[str]:
        """Add every sequence of these files; returns the messages."""
        keys, self._messages = self.catalog.add_files(paths)
        if paths:
            self._last_directory = Path(paths[-1]).parent
        self._add_keys(keys)
        return self._messages

    def add_text(self, text: str, name: str = "") -> None:
        """Add the sequences of pasted text. Raises ``ValueError`` if there is none."""
        keys, self._messages = self.catalog.add_text(text, name)
        self._add_keys(keys)

    def _add_keys(self, keys: list[str]) -> None:
        found = {c.key: c.source for c in self.catalog.candidates(None, None)}
        self.add_sources([found[key] for key in keys if key in found])
        self._show()

    def choose_files(self) -> None:
        patterns = " ".join(f"*{suffix}" for fmt in readable_formats() for suffix in fmt.extensions)
        names, _ = QFileDialog.getOpenFileNames(
            self,
            self.tr("Add sequences"),
            str(self._last_directory),
            self.tr("Sequence files ({0});;All files (*)").format(patterns),
        )
        if names:
            self.add_files([Path(name) for name in names])

    def paste(self) -> None:
        dialog = PasteDialog(self)
        if dialog.exec() == QDialog.DialogCode.Accepted:
            try:
                self.add_text(dialog.text_edit.toPlainText(), dialog.name_edit.text())
            except ValueError as error:
                QMessageBox.warning(self, self.tr("No sequence"), message_text(error))
        dialog.deleteLater()

    def remove(self) -> None:
        self.session.remove(self.source_list.currentRow())

    # ------------------------------------------------------------------ MAFFT

    def choose_program(self) -> None:
        name, _ = QFileDialog.getOpenFileName(
            self,
            self.tr("Choose MAFFT (mafft.bat of the Windows package, or the mafft program)"),
            str(self._last_directory),
        )
        if name:
            self.session.set_program_path(name)
            if self.session.program() is None:
                QMessageBox.warning(
                    self,
                    self.tr("Not MAFFT"),
                    self.tr("{0} cannot be run as MAFFT.").format(name),
                )

    def set_kind(self, kind: SequenceKind) -> None:
        self.kind_box.setCurrentIndex(self.kind_box.findData(kind))
        self._kind_chosen = True

    def _on_kind_chosen(self, _index: int) -> None:
        self._kind_chosen = True

    def align(self) -> bool:
        """Start MAFFT on the sequences; the result is shown when it is done."""
        self.session.kind = self.kind_box.currentData()
        self.session.method = self.method_box.currentData()
        self.session.match_origins = self.origins_box.isChecked()
        self.session.adjust_direction = self.direction_box.isChecked()
        self._messages = []
        self._edit_problem = ""
        return self.session.start()

    def _align_or_cancel(self) -> None:
        if self.session.running:
            self.session.cancel()
        else:
            self.align()

    @property
    def result(self) -> MultipleAlignment | None:
        return self.session.result

    def _update_dna_options(self) -> None:
        dna = self.kind_box.currentData() is SequenceKind.DNA
        self.origins_box.setEnabled(dna)
        self.direction_box.setEnabled(dna)

    # ------------------------------------------------------------------ alignment files

    def open_alignment(self, path: Path) -> None:
        """Show the alignment in a file; its sequences become those of the list.

        Raises:
            SequenceFileError: if the file cannot be read or is not an alignment.
        """
        read = read_alignment(path)
        alignment = alignment_from_rows(read.rows, read.warnings)
        self._last_directory = Path(path).parent
        self._messages = []
        self._edit_problem = ""
        self.view.select_block(None)
        self._kind_chosen = False  # told by the sequences again
        self.session.open_alignment(alignment)

    def choose_and_open(self) -> None:
        patterns = " ".join(f"*{suffix}" for suffix in readable_alignment_suffixes())
        name, _ = QFileDialog.getOpenFileName(
            self,
            self.tr("Open alignment"),
            str(self._last_directory),
            self.tr("Alignments ({0});;All files (*)").format(patterns),
        )
        if name:
            self._open_or_say(Path(name))

    def _open_or_say(self, path: Path) -> None:
        try:
            self.open_alignment(path)
        except SequenceFileError as error:
            QMessageBox.warning(self, self.tr("Cannot open alignment"), message_text(error))

    # ------------------------------------------------------------------ editing

    def _edit(self, text: str, change, block: Block | None = None) -> bool:
        """One step of editing; what is refused is said below the alignment. ``block`` is
        what is selected afterwards."""
        self._messages = []
        try:
            done = self.session.edit(text, change)
            self._edit_problem = ""
        except AlignmentEditError as error:
            done = False
            self._edit_problem = message_text(error)
        if done and block is not None:
            result = self.session.result
            self.view.select_block(block.within(len(result.rows), len(result)))
        self._show_notes()
        return done

    def insert_gaps(self) -> bool:
        block = self.view.block
        if block is None:
            return False
        return self._edit(
            self.tr("Insert Gaps"),
            lambda a: insert_gaps(a, block.rows, block.start, block.width),
            block.moved(columns=block.width),
        )

    def remove_gaps(self, before: bool = False) -> bool:
        """The gaps selected or, with ``before``, those in the column before them."""
        block = self.view.block
        if block is None:
            return False
        start, end = (block.start - 1, block.start) if before else (block.start, block.end)
        if start < 0:
            return False
        return self._edit(
            self.tr("Remove Gaps"),
            lambda a: remove_gaps(a, block.rows, start, end),
            block.moved(columns=-1) if before else block,
        )

    def slide_selection(self, shift: int) -> bool:
        block = self.view.block
        if block is None:
            return False
        return self._edit(
            self.tr("Slide"),
            lambda a: slide(a, block.rows, block.start, block.end, shift),
            block.moved(columns=shift),
        )

    def remove_empty_columns(self) -> bool:
        return self._edit(self.tr("Remove Empty Columns"), remove_empty_columns)

    def move_rows(self, shift: int) -> bool:
        block = self.view.block
        if block is None:
            return False
        return self._edit(
            self.tr("Move Row"),
            lambda a: move_rows(a, block.rows, shift),
            block.moved(rows=shift),
        )

    def remove_rows(self) -> bool:
        block = self.view.block
        if block is None:
            return False
        return self._edit(self.tr("Remove Row"), lambda a: remove_rows(a, block.rows))

    def _on_block_changed(self) -> None:
        if self._edit_problem:
            self._edit_problem = ""
            self._show_notes()
        self._update_actions()

    # ------------------------------------------------------------------ showing

    def _show(self) -> None:
        session = self.session
        sources = session.sources
        locale = QLocale()
        kept = self.source_list.currentRow()
        self.source_list.clear()
        for source in sources:
            unit = self.tr("bp") if source.kind is SequenceKind.DNA else self.tr("aa")
            self.source_list.addItem(f"{source.name} ({locale.toString(len(source))} {unit})")
        if sources:
            self.source_list.setCurrentRow(min(max(kept, 0), len(sources) - 1))
        self.sources_panel.set_info(locale.toString(len(sources)) if sources else "")
        if not self._kind_chosen and sources:
            protein = any(source.kind is SequenceKind.PROTEIN for source in sources)
            kind = SequenceKind.PROTEIN if protein else SequenceKind.DNA
            self.kind_box.setCurrentIndex(self.kind_box.findData(kind))

        program = session.program()
        if program is None:
            self.program_label.setText(self.tr("MAFFT was not found."))
        else:
            where = program.root if program.root is not None else program.executable
            self.program_label.setText(self.tr("MAFFT: {0}").format(where))
        self.align_button.setText(self.tr("Cancel") if session.running else self.tr("Align"))

        result = session.result
        if session.running:
            message = self.tr("MAFFT is aligning {0} sequences...").format(len(sources))
        elif session.problem:
            message = session.problem
        else:
            message = self.tr(
                "Add two or more sequences with the button in the Sequences panel, or drop "
                "files on this window, and press Align."
            )
        if result is not None and not session.running:
            self.view.set_alignment(result)
            self.alignment_panel.set_info(
                self.tr("{0} columns, {1} conserved").format(
                    locale.toString(len(result)), locale.toString(result.conserved_columns)
                )
            )
        else:
            self.view.set_alignment(None, message)
            self.alignment_panel.set_info("")
        self._show_identities(result if not session.running else None)
        self._show_notes()
        self._update_actions()

    def _show_notes(self) -> None:
        session = self.session
        notes = [self._edit_problem] if self._edit_problem else []
        if session.problem and session.result is not None and not session.running:
            notes.append(session.problem)
        notes.extend(self._messages)
        if session.result is not None:
            notes.extend(session.result.notes)
            if session.has_unsaved_edits:
                notes.append(self.tr("Edited by hand, not exported yet."))
        self.notes_label.setText("\n".join(map(message_text, notes)))
        self.notes_label.setVisible(bool(notes))

    def _show_identities(self, result: MultipleAlignment | None) -> None:
        table = self.identity_table
        count = len(result.rows) if result is not None else 0
        table.clear()
        table.setRowCount(count)
        table.setColumnCount(count)
        if result is None:
            return
        labels = [str(index + 1) for index in range(count)]
        table.setHorizontalHeaderLabels(labels)
        table.setVerticalHeaderLabels(
            [f"{index + 1}  {name}" for index, name in enumerate(result.names)]
        )
        locale = QLocale()
        for row in range(count):
            for column in range(count):
                value = result.identity(row, column) * 100
                item = QTableWidgetItem(locale.toString(value, "f", 1))
                item.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                if row == column:
                    item.setForeground(self.palette().placeholderText())
                table.setItem(row, column, item)

    def _update_actions(self) -> None:
        running = self.session.running
        self.remove_action.setEnabled(self.source_list.currentRow() >= 0 and not running)
        self.add_button.setEnabled(not running)
        result = self.session.result if not running else None
        self.main_window.update_multiple_actions()
        if running:
            self.undo_action.setEnabled(False)
            self.redo_action.setEnabled(False)
        else:
            self.undo_action.setEnabled(self.session.undo_stack.canUndo())
            self.redo_action.setEnabled(self.session.undo_stack.canRedo())
        self.edit_button.setEnabled(result is not None)
        selected = result is not None and self.view.block is not None
        for action in (
            self.insert_gaps_action,
            self.remove_gaps_action,
            self.slide_left_action,
            self.slide_right_action,
            self.row_up_action,
            self.row_down_action,
            self.remove_rows_action,
        ):
            action.setEnabled(selected)
        self.empty_columns_action.setEnabled(result is not None and bool(empty_columns(result)))

    # ------------------------------------------------------------------ selecting

    def _on_residue_clicked(self, sequence: int, column: int) -> None:
        result = self.session.result
        if result is None:
            return
        self.view.mark(sequence, column)
        rows = [sequence] if sequence >= 0 else []
        rows += [row for row in range(len(result.rows)) if row != sequence]
        record = self.source_record()
        for row in rows:
            source = result.sources[row]
            index = result.residue_indices(row)[column]
            if index >= 0 and source.is_part_of(record):
                location = source.locate(index, index + 1)
                if location is not None:
                    self.selection.select_location(location)
                return

    # ------------------------------------------------------------------ export

    def export_to(self, path: Path) -> list[str]:
        """Write the alignment by suffix: FASTA, Clustal, Clone Manager, or what is in
        view as PNG, SVG or PDF. Returns the warnings.

        Raises:
            ValueError: for an unknown suffix or without an alignment.
            SequenceFileError, OSError: if the file cannot be written.
        """
        result = self.session.result
        if result is None:
            raise ValueError("there is no alignment to export")
        fmt = alignment_format_for_suffix(path.suffix)
        if fmt is not None:
            rows = list(zip(result.names, result.rows, strict=True))
            conservation = result.conservation() if fmt is AlignmentFormat.CLUSTAL else None
            warnings = write_alignment(path, rows, fmt, conservation)
            self.session.mark_saved()
            return warnings
        if path.suffix.lower() in EXPORT_SUFFIXES:
            self.view.export(path)
            return []
        raise ValueError(f"cannot export an alignment as {path.suffix or '(no suffix)'}")

    def may_close(self) -> bool:
        """Edits by hand are lost only if they are neither exported nor in a file's list of
        alignments (kept beside it); a run of MAFFT can be made again."""
        session = self.session
        history = self.main_window.alignment_history
        return not session.has_unsaved_edits or history.holds(session.result)

    def ask_to_close(self) -> bool:
        """Ask what to do with an alignment that would be lost; False if the user keeps the
        tab."""
        if self.may_close():
            return True
        buttons = QMessageBox.StandardButton
        answer = QMessageBox.question(
            self,
            self.tr("Alignment not exported"),
            self.tr("The multiple alignment was edited by hand and is not exported yet."),
            buttons.Save | buttons.Discard | buttons.Cancel,
            buttons.Save,
        )
        if answer == buttons.Save:
            self.choose_and_export()
            return not self.session.has_unsaved_edits
        return answer == buttons.Discard

    def choose_and_export(self) -> None:
        if self.session.result is None:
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
            self._messages = self.export_to(path)
        except (OSError, ValueError, SequenceFileError) as error:
            QMessageBox.critical(self, self.tr("Cannot export alignment"), message_text(error))
            return
        self._last_directory = path.parent
        self._show()

    def print_contents(self) -> None:
        """Print what is in view of the alignment, as the export draws it."""
        if self.session.result is not None and not self.session.running:
            self.main_window._ask_and_print(self, self.view.print_to)

    # ------------------------------------------------------------------ events

    def closeEvent(self, event: QCloseEvent) -> None:
        self.session.cancel()  # the window closes the tab before it goes
        super().closeEvent(event)

    def dragEnterEvent(self, event: QDragEnterEvent) -> None:
        if dropped_files(event):
            event.acceptProposedAction()

    def dropEvent(self, event: QDropEvent) -> None:
        paths = dropped_files(event)
        if not paths:
            return
        event.acceptProposedAction()
        # FASTA files may be sequences or an alignment; dropped, they are sequences.
        clustal = [p for p in paths if p.suffix.lower() in AlignmentFormat.CLUSTAL.extensions]
        others = [path for path in paths if path not in clustal]
        if others:
            self.add_files(others)
        elif not self.session.running:
            self._open_or_say(clustal[0])
