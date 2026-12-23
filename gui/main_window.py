"""Main window: a tab for each open file; map, sequence view and the tables of the file
whose tab is chosen, with a shared selection; task tabs such as the virtual digest beside
them (``gui/tabs/``).

The views, the selection and the analysis exist once and show the current file; the
open files and what each remembers (its undo stack, record, selection, scroll position)
are in ``gui/open_files.py``. Switching tabs keeps what the views show in the file left
and restores it from the file chosen (:meth:`MainWindow.show_file`).

Everything the user can do is also a plain method here (``insert_bases``, ``add_feature``,
``find`` ...). The menu actions only collect input in a dialog and then call these
methods, which is what the tests call directly.
"""

from __future__ import annotations

import re
from collections.abc import Callable
from pathlib import Path

import shiboken6
from PySide6.QtCore import QItemSelectionModel, QLocale, QMimeData, QModelIndex, QPoint, QSize, Qt
from PySide6.QtGui import (
    QAction,
    QActionGroup,
    QCloseEvent,
    QDragEnterEvent,
    QDropEvent,
    QKeySequence,
)
from PySide6.QtPrintSupport import QPrinter
from PySide6.QtWidgets import (
    QApplication,
    QComboBox,
    QDialog,
    QDockWidget,
    QFileDialog,
    QFrame,
    QHBoxLayout,
    QHeaderView,
    QLineEdit,
    QListWidget,
    QMainWindow,
    QMenu,
    QMessageBox,
    QStackedWidget,
    QTableView,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from core import __version__
from core.analysis import (
    FRAMES,
    Classification,
    CutSite,
    Enzyme,
    Match,
    RecordKind,
    classify,
    find_matches,
    rebase_enzymes,
)
from core.analysis.gene_lines import GeneLine, gene_lines
from core.analysis.orf import Orf
from core.analysis.record_analysis import RecordAnalysis
from core.analysis.search import find_features
from core.analysis.structure import CREDIT as STRUCTURE_CREDIT
from core.analysis.translation import FeatureTranslation, translate_feature
from core.annotation import (
    DEFAULT_MIN_COVERAGE,
    DEFAULT_MIN_IDENTITY,
    Detection,
    FeatureLibrary,
    LibraryError,
    annotate,
    detect_features,
    entry_from_feature,
)
from core.io import (
    CLONE_MANAGER_ALIGNMENT_SUFFIX,
    ExportResult,
    FileFormat,
    ImportResult,
    SequenceFileError,
    is_alignment_file,
    read_file,
    readable_formats,
    writable_formats,
    write_file,
)
from core.io.writer import protein_fasta, write_text_atomically
from core.model import (
    IUPAC_DNA,
    IUPAC_RNA,
    Feature,
    Qualifier,
    SequenceRecord,
    add_feature,
    delete_location,
    parse_bases,
    remove_feature,
    replace_bases,
    replace_feature,
    reverse_complement,
)
from gui import tabs as task_kinds
from gui.alignment_history import AlignmentHistory
from gui.analysis import Analysis
from gui.appinfo import APP_NAME
from gui.batch_commands import BatchCommands
from gui.codon_commands import CodonCommands
from gui.command_palette import CommandPalette, Find
from gui.commands import SEPARATOR, CommandRegistry
from gui.composition_text import (
    composition,
    gc_text,
    gc_tooltip,
    strands_text,
    weight_text,
    weight_tooltip,
)
from gui.context_menu import context_menu, target_of_selection
from gui.dialogs import FeatureDialog
from gui.digest_commands import DigestCommands
from gui.document import Document
from gui.document_header import DocumentHeader
from gui.enzyme_table import EnzymeTableModel
from gui.enzymes import (
    DEFAULT_CHOICE,
    PROTOTYPE_NAMES,
    CutFilter,
    EnzymeSets,
    cut_filter_label,
    default_enzyme_set_path,
)
from gui.feature_table import FeatureRowDelegate, FeatureTableModel
from gui.figure_commands import FigureCommands
from gui.figure_panel import FigurePanel
from gui.file_tabs import TabRow
from gui.file_tree import FileTree
from gui.find_bar import FEATURE_MODE, FindBar
from gui.folder_commands import FolderCommands
from gui.frame_table import FrameTableModel
from gui.gateway_commands import GatewayCommands
from gui.gc_commands import GcCommands
from gui.history_table import HistoryPanel
from gui.i18n import message_text
from gui.icons import icon
from gui.insert_field import InsertField
from gui.ladders import Ladders, default_ladder_path
from gui.legends import map_legend, methylation_legend, primer_legend, sequence_legend
from gui.libraries import LibraryManager, default_library_directory
from gui.library_commands import LibraryCommands
from gui.library_dialogs import AddToLibraryDialog, AnnotateDialog
from gui.ligation_commands import LigationCommands
from gui.map_editor_commands import MapEditorCommands
from gui.map_editor_files import MapStyles, default_styles_path
from gui.map_view import MapMode, MapScrollArea, MapWidget
from gui.multiple_commands import MultipleCommands
from gui.open_files import OpenFile, OpenFiles
from gui.orf_style import orf_label
from gui.orf_table import OrfTableModel
from gui.pairwise_commands import PairwiseCommands
from gui.panel import ChipLabel, EmptyHint, Panel, StatusFields, tool_button
from gui.pcr_commands import PcrCommands
from gui.primer_commands import PrimerCommands
from gui.printing import ask_printer
from gui.properties_dialog import Ask, ask_in_dialog, settle_properties
from gui.recent_files import RecentFile, forget, recent_files, remember, summarise
from gui.recent_files import clear as clear_recent_list
from gui.selection import Selection
from gui.selection_bar import SelectionBar
from gui.sequence_view import SequenceView
from gui.sequencing import ReadSession
from gui.sequencing_commands import SequencingCommands
from gui.settings import (
    METHYLATION_CHOICES,
    OrfSettings,
    name_supplier,
    orfs_shown,
    save_name_supplier,
    save_orfs_shown,
    save_window_geometry,
    window_geometry,
)
from gui.shell_layout import MAXIMIZE_FROM
from gui.spacing import SPACE_S, SPACE_XS
from gui.structure_commands import StructureCommands
from gui.structure_run import is_available as structure_is_available
from gui.table_style import MAX_CHARACTERS_WIDE, style_table
from gui.tabs.base import TaskTab
from gui.tool_panel import ToolPanel
from gui.translation_dialog import TranslationDialog
from gui.update_commands import UpdateCommands
from gui.welcome import WelcomePage
from gui.work_area import WorkArea

# The choice of translation that gives every gene its own reading frame.
OWN_FRAMES = -1


class MainWindow(
    PrimerCommands,
    LigationCommands,
    GatewayCommands,
    CodonCommands,
    PcrCommands,
    DigestCommands,
    GcCommands,
    SequencingCommands,
    PairwiseCommands,
    MultipleCommands,
    StructureCommands,
    MapEditorCommands,
    FigureCommands,
    BatchCommands,
    LibraryCommands,
    FolderCommands,
    UpdateCommands,
    QMainWindow,
):
    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        # The open files, one tab each; the one shown is ``open_files.current``.
        self.open_files = OpenFiles(self)
        self._last_directory = Path.home()
        self.selection = Selection(self)
        self.libraries = LibraryManager(default_library_directory(), self)
        self.enzyme_sets = EnzymeSets(default_enzyme_set_path(), self)
        self.enzyme_sets.set_name_supplier(name_supplier())
        self.ladders = Ladders(default_ladder_path(), self)
        # The styles of the map editor, one list for every editor tab and the Manage tab.
        self.map_styles = MapStyles(default_styles_path(), self)
        # Enzymes, cut filter, methylation, ORF settings.
        self.analysis = Analysis(self.enzyme_sets, self)
        # Every Sanger read of this session; each sequencing tab has its own.
        self.read_session = ReadSession(self)
        # The alignments made per file, listed in the drawer to be opened again.
        self.alignment_history = AlignmentHistory(self.open_files, self)
        self.alignment_history.stored_changed.connect(self._store_alignments)
        # Task tabs (``gui/tabs/``) in the order they were opened; the one shown, if any.
        self.task_tabs: list[TaskTab] = []
        self._shown_task: TaskTab | None = None

        self.resize(1280, 800)
        self.setAcceptDrops(True)
        self._build_actions()
        self._build_primer_actions()
        self._build_ligation_actions()
        self._build_gateway_actions()
        self._build_codon_actions()
        self._build_pcr_actions()
        self._build_digest_actions()
        self._build_gc_actions()
        self._build_sequencing_actions()
        self._build_pairwise_actions()
        self._build_multiple_actions()
        self._build_structure_actions()
        self._build_map_editor_actions()
        self._build_figure_actions()
        self._build_batch_actions()
        self._build_library_actions()
        self._build_folder_actions()
        self._build_update_actions()
        self._build_central_widget()
        for update in (
            self.update_digest_actions,
            self.update_folder_actions,
            self.update_multiple_actions,
            self.update_structure_actions,
        ):
            self.pages.currentChanged.connect(update)
        self._build_messages_dock()
        self._build_menus_and_toolbar()
        self.selection_fields = StatusFields()
        self.statusBar().addPermanentWidget(self.selection_fields)
        # How many messages there are about the file; a click opens them.
        self.messages_button = QToolButton()
        self.messages_button.setAutoRaise(True)
        self.messages_button.clicked.connect(self._open_messages)
        self.messages_button.hide()
        self.statusBar().addPermanentWidget(self.messages_button)

        self.selection.changed.connect(self._on_selection_changed)
        self.analysis.changed.connect(self._discard_field_if_moved)
        self._build_selection_bar()
        undo_group = self.open_files.undo_group
        undo_group.canUndoChanged.connect(self.undo_action.setEnabled)
        undo_group.canRedoChanged.connect(self.redo_action.setEnabled)
        undo_group.undoTextChanged.connect(self._update_undo_texts)
        undo_group.redoTextChanged.connect(self._update_undo_texts)
        self.analysis.changed.connect(self._on_analysis_changed)
        self.analysis.changed.connect(self._refresh_map_editor)
        self.enzyme_sets.changed.connect(self._fill_enzyme_choices)
        self._fill_enzyme_choices()
        self._refresh()

    # ------------------------------------------------------------------ state

    @property
    def current_file(self) -> OpenFile | None:
        """The open file whose tab is chosen, or ``None``."""
        return self.open_files.current

    @property
    def document(self) -> Document | None:
        """The file currently shown (the chosen tab), or ``None``."""
        file = self.open_files.current
        return file.document if file is not None else None

    @property
    def current_index(self) -> int:
        """Position of the record shown in its file."""
        return max(self.header.record_combo.currentIndex(), 0)

    @property
    def current_record(self) -> SequenceRecord | None:
        """The record shown: of the chosen tab, as picked in its list of records."""
        document = self.document
        if document is None:
            return None
        return document.records[self.current_index]

    # ------------------------------------------------------------------ files

    def load_file(self, path: Path, ask: Ask | None = None) -> ImportResult:
        """Read a file and show it in a tab of its own. Raises ``SequenceFileError``;
        shows no dialogs.

        FASTA and plain text do not say whether a molecule is circular, DNA or RNA:
        sure guesses are applied (``gui/properties_dialog.py``); unsure ones are put to
        ``ask``, or kept without it.

        A file that is open already is not read again: its tab is shown, and the result
        of reading it then is returned.
        """
        existing = self.open_files.find(path)
        if existing is not None:
            self.show_file(existing)
            return existing.result
        result, kinds, notes = settle_properties(read_file(path), ask)
        file = self.open_files.add(result)
        file.kind_overrides.update(kinds)
        file.document.record_changed.connect(
            lambda index, file=file: self._on_record_changed(file, index)
        )
        file.document.modified_changed.connect(
            lambda _modified, file=file: self._on_modified_changed(file)
        )
        self._last_directory = result.path.parent
        kept = self.alignment_history.load(file)
        self.show_file(file)
        self._show_messages((*result.warnings, *notes, *kept), reveal=False)
        if result.records:
            self._remember_recent(summarise(result.path, result.records))
        return result

    def _on_tool_tab_changed(self, key: str) -> None:
        if self.open_files.current is not None:
            self.open_files.current.tool_tab = key
        self._update_legends()

    def show_file(self, file: OpenFile | None) -> None:
        """Show an open file in its tab, as it was when it was last shown; ``None`` for
        no file. The file shown before keeps its record, selection and scroll position."""
        current = self.open_files.current
        if file is current and self._shown_task is None:
            return
        self._shown_task = None
        if current is not None:
            self._keep_view_state(current)
        self.open_files.set_current(file)
        self._refresh()

    def open_task(self, key: str, source: OpenFile | None) -> TaskTab:
        """Open a new task tab of a kind (``gui/tabs/``) on a file and show it; a kind may
        be open several times, also on the same file."""
        kind = next(kind for kind in task_kinds.KINDS if kind.key == key)
        tab = kind.create(self, source)
        self.task_tabs.append(tab)
        self.pages.addWidget(tab)
        self.file_tabs.add_task(tab, kind.icon)
        self.show_task(tab)
        return tab

    def show_task(self, tab: TaskTab) -> None:
        if tab is self._shown_task:
            return
        self.show_file(None)
        self._shown_task = tab
        self.pages.setCurrentWidget(tab)
        self.file_tabs.show_task(tab)
        # Only kinds that print say so by overriding print_contents; for the others Ctrl+P
        # would do nothing at all.
        self.print_action.setEnabled(type(tab).print_contents is not TaskTab.print_contents)

    def show_source(self, tab: TaskTab) -> None:
        """Show the file a task tab works on, if it is still open."""
        if tab.source in self.open_files.files:
            self.show_file(tab.source)

    def close_task(self, tab: TaskTab) -> bool:
        """Close a task tab, asking first if it holds something unsaved. Returns False
        if the user kept it."""
        if not self._may_drop_task(tab):
            return False
        self.task_tabs.remove(tab)
        if tab is self._shown_task:
            self._shown_task = None
        self.file_tabs.remove_task(tab)  # shows the tab Qt picks next, if it was shown
        self.pages.removeWidget(tab)
        tab.close()  # stops what still runs in it, such as MAFFT or a fold
        tab.deleteLater()
        return True

    def _may_drop_task(self, tab: TaskTab) -> bool:
        return tab.ask_to_close()

    def show_start_page(self) -> None:
        """Show the start page. The files stay open in their tabs."""
        self.show_file(None)

    def show_next_tab(self, step: int = 1) -> None:
        """Show the tab ``step`` to the right (left if negative), going round."""
        tabs = self.file_tabs
        tabs.setCurrentIndex((tabs.currentIndex() + step) % tabs.count())

    def close_file(self, file: OpenFile | None = None) -> bool:
        """Close a file, by default the current one, asking first about unsaved changes.

        The tab next to it is shown instead. Returns False if the user cancelled.
        """
        file = file or self.open_files.current
        if file is None:
            return False
        if file.is_modified:
            self.show_file(file)
            if not self.may_discard_changes():
                return False
        position = self.open_files.index(file)
        was_current = file is self.open_files.current
        self.open_files.remove(file)
        for tab in self.task_tabs:
            if tab.source is file:
                tab.detach()
        if was_current:
            files = self.open_files.files
            if files:
                self.show_file(files[min(position, len(files) - 1)])
            else:
                self._refresh()
        return True

    def _keep_view_state(self, file: OpenFile) -> None:
        """Note in ``file`` what the views show of it, to show it so again later."""
        file.record_index = self.current_index
        file.selected = self.selection.location
        file.selected_feature = self.selection.feature_index
        file.top_base = self.sequence_view.top_base()
        file.map_mode = self.map_view.mode
        file.analysis = self.analysis.result
        file.messages_shown = not self.messages_dock.isHidden()

    def _restore_view_state(self, file: OpenFile) -> None:
        """Show a file as it was when it was left (see :meth:`_keep_view_state`)."""
        if file.map_mode is not None:
            self.set_map_mode(file.map_mode)
        if file.selected_feature is not None and file.selected is not None:
            self.selection.select_feature(file.selected_feature, file.selected)
        elif file.selected is not None:
            self.selection.select_location(file.selected)
        self.sequence_view.scroll_to_base(file.top_base)

    def open_path(self, path: Path) -> bool:
        """Like :meth:`load_file`, but asks about unsure properties and reports failure
        in a dialog. Returns success.

        A Clone Manager alignment opens in the multiple alignment tab."""
        if is_alignment_file(path):
            try:
                self.show_multiple_alignment().open_alignment(path)
            except SequenceFileError as exc:
                QMessageBox.critical(self, self.tr("Cannot open file"), str(exc))
                return False
            return True
        try:
            self.load_file(path, ask_in_dialog(path.name, self))
        except SequenceFileError as exc:
            QMessageBox.critical(self, self.tr("Cannot open file"), str(exc))
            return False
        return True

    def save(self) -> ExportResult:
        """Write the current file back to where it came from. Raises ``SequenceFileError``."""
        document = self.document
        if document is None:
            raise SequenceFileError("There is no file to save.")
        return self.save_as(document.path, document.format)

    def save_as(self, path: Path, file_format: FileFormat) -> ExportResult:
        """Write all records of the current file to a file, which the tab then shows.

        Raises ``SequenceFileError``, also if another tab has that file open.
        """
        document = self.document
        if document is None:
            raise SequenceFileError("There is no file to save.")
        other = self.open_files.find(path)
        if other is not None and other is not self.open_files.current:
            raise SequenceFileError(
                f"{path.name} is open in another tab. Close it there first, then save again."
            )
        records = document.records_to_save()
        result = write_file(records, path, file_format)
        document.mark_saved(result.path, result.format, records)
        for tab in self.task_tabs:
            if tab.source is self.open_files.current:
                tab.title_changed.emit()  # "Digest · <name>" follows the new name
        self._store_alignments(self.open_files.current)  # Save As: they follow to the new name
        self.open_files.notify_changed()
        self._last_directory = result.path.parent
        self._update_title()
        self._show_messages(result.warnings)
        self.statusBar().showMessage(self.tr("Saved {0}").format(str(result.path)), 10_000)
        if records:
            self._remember_recent(summarise(result.path, records))
        return result

    # ------------------------------------------------------------------ recent files

    def open_recent(self, path: Path) -> bool:
        """Open a file from the recent list; a file that is gone is taken off it."""
        if not path.is_file():
            QMessageBox.information(
                self,
                self.tr("File not found"),
                self.tr("{0} no longer exists and is taken off the list.").format(str(path)),
            )
            self.placeholder.set_files(forget(path))
            return False
        return self.open_path(path)

    def clear_recent_files(self) -> None:
        clear_recent_list()
        self.placeholder.set_files([])

    def _remember_recent(self, entry: RecentFile) -> None:
        self.placeholder.set_files(remember(entry))

    def _fill_recent_menu(self) -> None:
        menu = self.recent_menu
        menu.clear()
        files = recent_files()
        for entry in files:
            action = menu.addAction(entry.path.name)
            action.setToolTip(str(entry.path))
            action.setStatusTip(str(entry.path))
            action.triggered.connect(lambda _=False, path=entry.path: self.open_recent(path))
        if files:
            menu.addSeparator()
        clear_action = menu.addAction(self.tr("&Clear List"))
        clear_action.setEnabled(bool(files))
        clear_action.triggered.connect(self.clear_recent_files)

    # ------------------------------------------------------------------ editing bases

    def selected_sequence(self, *, as_reverse_complement: bool = False) -> str:
        """The selected bases as shown on the top strand, read 5'->3'.

        With ``as_reverse_complement`` the same stretch read on the bottom strand. Which
        strand a selected feature lies on makes no difference: the result always follows
        what is displayed.
        """
        record = self.current_record
        location = self.selection.location
        if record is None or location is None:
            return ""
        sequence = record.extract(location.on_top_strand())
        if as_reverse_complement:
            return reverse_complement(sequence, rna=record.is_rna)
        return sequence

    def edit_range(self) -> tuple[int, int] | None:
        """Where typed or pasted bases would go: the cursor or a simple selection.

        ``None`` if nothing is selected or the selection has several parts.
        """
        location = self.selection.location
        if self.current_record is None or location is None or location.is_compound:
            return None
        segment = location.segments[0]
        return segment.start, segment.end

    def insert_bases(self, bases: str) -> None:
        """Insert bases at the cursor, or replace the selected bases by them.

        Raises:
            ValueError: if there is no cursor or simple selection, or ``bases`` is not a
                nucleotide sequence that fits the molecule.
        """
        record = self.current_record
        target = self.edit_range()
        if record is None or target is None or self.document is None:
            raise ValueError(self.tr("Click into the sequence first to say where the bases go."))
        start, end = target
        bases = parse_bases(bases)
        if not bases:
            return
        edited = replace_bases(record, start, end, bases)
        if end > start:
            description = self.tr("Replace {0}").format(self.length_text(end - start))
        else:
            description = self.tr("Insert {0}").format(self.length_text(len(bases)))
        self.document.change(self.current_index, edited, description)
        self.selection.select_range(start, start + len(bases))

    def delete_selection(self) -> None:
        """Delete the selected bases, including selections with several parts."""
        record = self.current_record
        location = self.selection.location
        if record is None or location is None or location.length == 0 or self.document is None:
            return
        start = location.start
        edited = delete_location(record, location)
        self.document.change(
            self.current_index,
            edited,
            self.tr("Delete {0}").format(self.length_text(len(record) - len(edited))),
        )
        self.selection.select_range(start, start)

    def delete_at_cursor(self, *, forward: bool) -> None:
        """Delete the selection, or one base behind (``forward``) or before the cursor."""
        record = self.current_record
        location = self.selection.location
        if record is None or location is None:
            return
        if location.length > 0:
            self.delete_selection()
            return
        position = location.segments[0].start
        start = position if forward else position - 1
        if 0 <= start < len(record):
            self.selection.select_range(start, start + 1)
            self.delete_selection()

    def cut(self) -> None:
        sequence = self.selected_sequence()
        if sequence:
            QApplication.clipboard().setText(sequence)
            self.delete_selection()

    def paste(self) -> None:
        """Insert the text on the clipboard. Raises ``ValueError`` if it is not a sequence."""
        self.insert_bases(QApplication.clipboard().text())

    # ------------------------------------------------------------------ editing features

    def add_feature(self, feature: Feature) -> None:
        record = self.current_record
        if record is None or self.document is None:
            return
        edited = add_feature(record, feature)
        self.document.change(
            self.current_index, edited, self.tr("Add feature {0}").format(feature.label)
        )
        self.selection.select_feature(len(edited.features) - 1, feature.location)

    def update_feature(self, index: int, feature: Feature) -> None:
        record = self.current_record
        if record is None or self.document is None or feature == record.features[index]:
            return
        self.document.change(
            self.current_index,
            replace_feature(record, index, feature),
            self.tr("Edit feature {0}").format(feature.label),
        )
        self.selection.select_feature(index, feature.location)

    def delete_feature(self, index: int) -> None:
        """Remove the annotation; the bases stay."""
        record = self.current_record
        if record is None or self.document is None:
            return
        label = record.features[index].label
        self.document.change(
            self.current_index,
            remove_feature(record, index),
            self.tr("Delete feature {0}").format(label),
        )

    # ------------------------------------------------------------------ feature libraries

    def detect_library_features(
        self,
        libraries: list[FeatureLibrary],
        *,
        min_identity: float = DEFAULT_MIN_IDENTITY,
        min_coverage: float = DEFAULT_MIN_COVERAGE,
    ) -> list[Detection]:
        """Where entries of ``libraries`` occur in the current record. Changes nothing."""
        record = self.current_record
        if record is None:
            return []
        return detect_features(
            record, libraries, min_identity=min_identity, min_coverage=min_coverage
        )

    def add_detected_features(self, detections: list[Detection]) -> None:
        """Add features for library hits, as one step that can be undone."""
        record = self.current_record
        if record is None or self.document is None or not detections:
            return
        self.document.change(
            self.current_index,
            annotate(record, detections),
            self.tr("Annotate {0} features").format(len(detections)),
        )
        self.statusBar().showMessage(
            self.tr("Added {0} features from libraries").format(len(detections)), 10_000
        )

    def add_features_to_library(self, indices: list[int], path: Path) -> tuple[int, int]:
        """Add features of the current record to a library of the user.

        Returns how many entries were added and how many were in the library already.

        Raises:
            LibraryError: if a feature is too short, or the library cannot be written.
        """
        record = self.current_record
        if record is None or self.document is None:
            return 0, 0
        source = self.document.path.name
        entries = [entry_from_feature(record, record.features[i], source) for i in indices]
        return self.libraries.add_entries(path, entries)

    # ------------------------------------------------------------------ search and views

    def find(
        self,
        pattern: str,
        *,
        max_mismatches: int = 0,
        both_strands: bool = True,
        backwards: bool = False,
    ) -> Match | None:
        """Select the next (or previous) occurrence of a pattern, wrapping around.

        Returns the match, or ``None`` if there is none.

        Raises:
            ValueError: if the pattern is not a nucleotide sequence.
        """
        record = self.current_record
        if record is None:
            return None
        matches = find_matches(
            record.sequence,
            pattern,
            circular=record.is_circular,
            max_mismatches=max_mismatches,
            both_strands=both_strands,
        )
        if not matches:
            self.find_bar.set_status(self.tr("Not found"))
            return None

        locations = [match.location for match in matches]
        current = self.selection.location
        if current in locations and self.selection.feature_index is None:
            index = (locations.index(current) + (-1 if backwards else 1)) % len(matches)
        else:
            # Start from the cursor or the start of the selection.
            origin = current.on_top_strand().segments[0].start if current is not None else 0
            starts = [location.on_top_strand().segments[0].start for location in locations]
            if backwards:
                before = [i for i, start in enumerate(starts) if start < origin]
                index = before[-1] if before else len(matches) - 1
            else:
                after = [i for i, start in enumerate(starts) if start >= origin]
                index = after[0] if after else 0

        match = matches[index]
        self.selection.select_location(match.location)
        status = self.tr("{0} of {1}").format(index + 1, len(matches))
        if match.mismatches:
            status += "  |  " + self.tr("Mismatches: {0}").format(match.mismatches)
        self.find_bar.set_status(status)
        return match

    def find_feature(self, text: str, *, backwards: bool = False) -> int | None:
        """Select the next (or previous) feature whose name contains ``text``, wrapping
        around; see :func:`find_features`. Returns its index, or ``None``."""
        record = self.current_record
        if record is None:
            return None
        hits = find_features(record.features, text)
        if not hits:
            self.find_bar.set_status(self.tr("Not found"))
            return None
        hits.sort(key=lambda i: (record.features[i].location.on_top_strand().segments[0].start, i))
        current = self.selection.feature_index
        if current in hits:
            index = (hits.index(current) + (-1 if backwards else 1)) % len(hits)
        else:
            location = self.selection.location
            origin = location.on_top_strand().segments[0].start if location is not None else 0
            starts = [record.features[i].location.on_top_strand().segments[0].start for i in hits]
            if backwards:
                before = [k for k, start in enumerate(starts) if start < origin]
                index = before[-1] if before else len(hits) - 1
            else:
                after = [k for k, start in enumerate(starts) if start >= origin]
                index = after[0] if after else 0
        found = hits[index]
        feature = record.features[found]
        self.selection.select_feature(found, feature.location)
        self.find_bar.set_status(
            self.tr("{0} of {1}").format(index + 1, len(hits)) + "  |  " + feature.label
        )
        return found

    def feature_translation(self, index: int | None = None) -> FeatureTranslation | None:
        """The translation of a feature, by default the selected one; without a feature
        selected, that of the selected bases, read from their first base on."""
        record = self.current_record
        if record is None:
            return None
        if index is None:
            index = self.selection.feature_index
        if index is not None:
            return translate_feature(record, record.features[index])
        location = self.selection.location
        if location is None or location.length == 0:
            return None
        return translate_feature(record, Feature("misc_feature", location))

    def copy_translation(self) -> None:
        """Copy the protein of the selected feature or bases."""
        translation = self.feature_translation()
        if translation is None:
            return
        QApplication.clipboard().setText(translation.protein)
        self.statusBar().showMessage(
            self.tr("Copied {0} aa").format(len(translation.protein.rstrip("*"))), 5000
        )

    def record_kind(self, index: int | None = None) -> Classification:
        """What a record of the current file is taken to be: the user's choice, or else a
        guess with its reason."""
        file = self.open_files.current
        if file is None:
            return Classification(RecordKind.SEQUENCE, "")
        return self.record_kind_of(file, self.current_index if index is None else index)

    def record_kind_of(self, file: OpenFile, index: int) -> Classification:
        """What a record of any open file is taken to be, current or not."""
        if index in file.kind_overrides:
            return Classification(file.kind_overrides[index], self.tr("set by hand"))
        return classify(file.document.records[index], file.path.name)

    def set_record_kind(self, index: int, kind: RecordKind) -> None:
        """Overrule the guess for one record of the current file. Lasts until the file
        is closed."""
        file = self.open_files.current
        if file is None:
            return
        file.kind_overrides[index] = kind
        for tab in self.task_tabs:
            if tab.source is file:
                tab.refresh()
        self._show_kinds_in_chooser()
        if index == self.current_index:
            self._apply_kind()
            self._show_record_header()
            self._analyse_current_record()
            self._find_primer_sites()
            self._on_selection_changed()

    def set_map_mode(self, mode: MapMode) -> None:
        self.map_view.set_mode(mode)
        self.map_scroll.fit()
        self.map_scroll.show_ring()
        action = self.circular_action if mode is MapMode.CIRCULAR else self.linear_action
        action.setChecked(True)
        self._refresh_map_editor()

    def zoom_map(self, factor: float) -> None:
        """Zoom the map by a factor; 0 fits it to its panel again."""
        self.map_scroll.set_zoom(self.map_scroll.zoom * factor)

    def set_translation(self, frame_count: int) -> None:
        """Show no translation (0), the three forward frames (3), all six (6) or every gene
        in its own frame (``OWN_FRAMES``)."""
        frames = {0: (), OWN_FRAMES: (), 3: FRAMES[:3], 6: FRAMES}[frame_count]
        self.translation_actions[frame_count].setChecked(True)
        self.sequence_view.set_translation_frames(frames)
        self.sequence_view.set_annotations(*self._shown_analysis(), self._gene_lines())
        self.translation_combo.setCurrentIndex(self.translation_combo.findData(frame_count))
        self._update_legends()

    def print_map(self, printer: QPrinter) -> None:
        self.map_view.print_to(printer)

    def print_sequence(self, printer: QPrinter) -> int:
        """Print the sequence as the view shows it, without the selection; returns the
        number of pages."""
        return self.sequence_view.print_to(printer)

    # ------------------------------------------------------------------ restriction enzymes
    # The state lives in ``self.analysis`` (gui/analysis.py); these methods forward to it
    # and keep the controls of the window in step.

    @property
    def enzyme_choice(self) -> str:
        """Key of the enzyme selection or set in use (see ``EnzymeSets.choices``)."""
        return self.analysis.enzyme_choice

    @property
    def cut_filter(self) -> CutFilter:
        return self.analysis.cut_filter

    def set_enzyme_choice(self, key: str) -> list[str]:
        """Use another selection or set of enzymes.

        Returns the names in the set that the enzyme data do not know.
        """
        index = self.enzyme_set_combo.findData(key)
        if index >= 0:
            self.enzyme_set_combo.setCurrentIndex(index)
        missing = self.analysis.set_enzyme_choice(key)
        if missing:
            self.statusBar().showMessage(
                self.tr("Not in the enzyme data, left out: {0}").format(", ".join(missing)),
                15_000,
            )
        return missing

    def set_cut_filter(self, cut_filter: CutFilter) -> None:
        """List and draw only the enzymes that cut as often as the filter says."""
        self.cut_filter_combo.setCurrentIndex(self.cut_filter_combo.findData(cut_filter))
        self.analysis.set_cut_filter(cut_filter)

    def set_enzyme_name_supplier(self, code: str) -> None:
        """Name isoschizomers as this supplier sells them (``PROTOTYPE_NAMES``: by the
        REBASE prototype). Kept for the next session."""
        self.enzyme_sets.set_name_supplier(code)
        code = self.enzyme_sets.name_supplier
        save_name_supplier(code)
        action = self.name_actions.get(code)
        if action is not None:
            action.setChecked(True)

    def set_cut_sites_shown(self, shown: bool) -> None:
        self.show_cuts_action.setChecked(shown)
        self._show_analysis_in_views()

    def listed_enzymes(self) -> list[tuple[Enzyme, int]]:
        """The enzymes in the enzyme table, with how often each cuts."""
        model = self.enzyme_model
        return [(model.enzyme(row), len(model.cuts(row))) for row in range(model.rowCount())]

    def shown_cut_sites(self) -> list[CutSite]:
        """The cuts of the enzymes in the table."""
        return list(self.analysis.shown_cuts)

    def select_enzyme_site(self, row: int) -> CutSite | None:
        """Select the recognition site of an enzyme in the table, the next one on each call."""
        if not 0 <= row < self.enzyme_model.rowCount():
            return None
        sites: list[CutSite] = []
        for cut in self.enzyme_model.cuts(row):
            if all(cut.site != other.site for other in sites):
                sites.append(cut)
        if not sites:
            return None
        current = self.selection.location
        positions = [cut.site for cut in sites]
        following = (positions.index(current) + 1) % len(sites) if current in positions else 0
        cut = sites[following]
        self.selection.select_location(cut.site)
        return cut

    @property
    def methylation(self) -> frozenset[str]:
        """The methylases assumed to have modified the DNA (Dam, Dcm)."""
        return self.analysis.methylation

    def set_methylation(self, methylases: frozenset[str] | set[str]) -> None:
        """Say which methylation the DNA carries; cut sites and digests follow. Kept for
        the next session."""
        self.analysis.set_methylation(methylases)

    def enzyme_cut_counts(self) -> dict[str, int]:
        """How often every enzyme of the enzyme data cuts the current record, by name;
        a site that methylation blocks is no cut."""
        return self.analysis.enzyme_cut_counts()

    def _methylation_text(self) -> str:
        if not self.methylation:
            return self.tr("unmethylated")
        return self.tr("{0} methylated").format("/".join(sorted(self.methylation)))

    # ------------------------------------------------------------------ ORFs

    @property
    def orfs(self) -> tuple[Orf, ...]:
        """The ORFs of the current record under the ORF settings, shown or not."""
        return self.analysis.orfs

    @property
    def orf_settings(self) -> OrfSettings:
        return self.analysis.orf_settings

    def set_orfs_shown(self, shown: bool) -> None:
        """Show or hide ORFs in the map and the sequence. Kept for the next session."""
        self.show_orfs_action.setChecked(shown)
        save_orfs_shown(shown)
        self._show_analysis_in_views()

    def set_orf_settings(self, settings_: OrfSettings) -> None:
        """Change how ORFs are searched. Kept for the next session."""
        self.analysis.set_orf_settings(settings_)

    def orf_notice(self) -> str:
        """What the map says about ORFs it cannot show: frames of a circle without any
        stop codon have no ORF. Empty while ORFs are hidden or every frame has a stop."""
        frames = self.analysis.open_frames
        if not frames or not self.show_orfs_action.isChecked():
            return ""
        names = ", ".join(f"{frame:+d}" for frame in frames)
        return self.tr("No stop codon all round in frame {0}: no ORF there").format(names)

    def add_orf_as_feature(self) -> None:
        """Annotate the selected ORF as a CDS, as one undo step."""
        orf = self.selected_orf()
        if orf is None:
            return
        qualifiers = [Qualifier("label", orf_label(orf)), Qualifier("codon_start", "1")]
        if orf.table != 1:
            qualifiers.append(Qualifier("transl_table", str(orf.table)))
        qualifiers.append(Qualifier("translation", orf.protein))
        self.add_feature(Feature("CDS", orf.location, tuple(qualifiers)))

    def selected_orf(self) -> Orf | None:
        location = self.selection.location
        if location is None or self.selection.feature_index is not None:
            return None
        return next((orf for orf in self.analysis.orfs if orf.location == location), None)

    # ------------------------------------------------------------------ analysis in views

    def _analyse_current_record(self, previous: RecordAnalysis | None = None) -> None:
        """Bring the analysis in line with the record shown and what it is taken to be;
        ``previous`` is an analysis of it kept from before, if there is one."""
        self.analysis.set_record(self.current_record, self.record_kind().kind, previous)

    def _shown_analysis(self) -> tuple[tuple[CutSite, ...], tuple[Orf, ...]]:
        """The cut sites and ORFs the map and the sequence show, as the actions say."""
        cuts = self.analysis.shown_cuts if self.show_cuts_action.isChecked() else ()
        orfs = self.analysis.orfs if self.show_orfs_action.isChecked() else ()
        return cuts, orfs

    def _gene_lines(self) -> tuple[GeneLine, ...]:
        """The genes the sequence translates in their own frame, if that is chosen."""
        record = self.analysis.record
        if record is None or not self.translation_actions[OWN_FRAMES].isChecked():
            return ()
        return gene_lines(record, self.analysis.orfs)

    def _on_analysis_changed(self) -> None:
        """Cut sites or ORFs changed: the enzyme table and the views."""
        record = self.analysis.record
        applies = self.analysis.cuts_apply
        self.tool_panel.set_available(self.enzymes_panel, applies)
        listed = list(self.analysis.listed)
        self.enzyme_model.set_enzymes(
            listed, list(self.analysis.shown_cuts), len(record) if record else 0
        )
        self.enzymes_panel.set_info(QLocale().toString(len(listed)))
        self.orf_model.set_orfs(self.analysis.orfs)
        self.orfs_panel.set_info(QLocale().toString(len(self.analysis.orfs)))
        problems = self.analysis.frame_problems
        self.frame_model.set_problems(problems)
        self.frames_panel.set_info(QLocale().toString(len(problems)))
        # Nothing to say where no CDS is annotated.
        has_cds = record is not None and any(f.type == "CDS" for f in record.features)
        self.tool_panel.set_available(self.frames_panel, has_cds)
        self.codon_action.setEnabled(has_cds and self.codon_action.isVisible())
        self.history_panel.show_history(record.history if record else ())
        self._filter_enzyme_table()
        self._show_analysis_in_views()

    def _update_legends(self) -> None:
        """Say under the figures what they show; also which methylation is ticked."""
        for methylases, action in self.methylation_actions.items():
            action.setChecked(methylases == self.methylation)
        record = self.current_record
        if record is None:
            return
        self.map_panel.set_legend(
            map_legend(
                record.name,
                len(record),
                record.topology,
                self.methylation,
                cuts_shown=self.show_cuts_action.isChecked() and self.analysis.cuts_apply,
                single_strand=self._shows_single_strand(),
            ),
            self.conditions_action,
        )
        self.sequence_panel.set_legend(
            sequence_legend(
                bool(self.sequence_view.gene_lines)
                if self.translation_actions[OWN_FRAMES].isChecked()
                else None
            )
        )
        tab = self.tool_panel.current_key()
        if tab == "enzymes":
            legend = methylation_legend(self.methylation)
            self.tool_panel.set_legend(legend, self.conditions_action)
        elif tab == "primers":
            legend = primer_legend(
                self.polymerase_profile.name,
                self.primers_binding,
                len(self.primer_library.primers()),
            )
            self.tool_panel.set_legend(legend, self.polymerase_profiles_action)
        else:
            self.tool_panel.set_legend("")

    def _filter_enzyme_table(self) -> None:
        """Hide the rows of the enzyme table whose name and site lack the search text."""
        text = self.enzyme_search_edit.text().strip().casefold()
        for row in range(self.enzyme_model.rowCount()):
            enzyme = self.enzyme_model.enzyme(row)
            found = not text or text in enzyme.name.casefold() or text in enzyme.site.casefold()
            self.enzyme_view.setRowHidden(row, not found)

    def _show_analysis_in_views(self) -> None:
        # While a record is being put on screen, the views still show the one before;
        # the record and its analysis then go to them together (_show_record_in_views).
        if self.sequence_view.record is not self.analysis.record:
            return
        cuts, orfs = self._shown_analysis()
        self.map_view.set_cut_sites(cuts)
        self.map_view.set_orfs(orfs)
        self.sequence_view.set_annotations(cuts, orfs, self._gene_lines())
        self._show_orf_notice()
        self._update_legends()
        self.add_orf_action.setEnabled(self.selected_orf() is not None)

    def _show_record_in_views(self, *, keep_position: bool) -> None:
        record = self.analysis.record
        cuts, orfs = self._shown_analysis()
        sites = self._shown_primer_sites()
        self.map_view.set_record(record, cuts=cuts, orfs=orfs, primer_sites=sites)
        self.sequence_view.set_record(
            record,
            keep_position=keep_position,
            cuts=cuts,
            orfs=orfs,
            primer_sites=sites,
            gene_lines=self._gene_lines(),
        )
        self._show_orf_notice()
        self._update_legends()
        self.add_orf_action.setEnabled(self.selected_orf() is not None)

    def _show_orf_notice(self) -> None:
        notice = self.orf_notice()
        self.header.orf_notice_label.setText(notice)
        self.header.orf_notice_label.setVisible(bool(notice))

    def _fill_enzyme_choices(self) -> None:
        """Refill the chooser after the user's sets changed; keep the choice if it is there."""
        choices = self.enzyme_sets.choices()
        self.enzyme_set_combo.blockSignals(True)
        self.enzyme_set_combo.clear()
        for choice in choices:
            if not choice.built_in and self.enzyme_set_combo.count() == 3:
                self.enzyme_set_combo.insertSeparator(self.enzyme_set_combo.count())
            self.enzyme_set_combo.addItem(choice.label, choice.key)
            self.enzyme_set_combo.setItemData(
                self.enzyme_set_combo.count() - 1,
                choice.description or choice.label,
                Qt.ItemDataRole.ToolTipRole,
            )
        self.enzyme_set_combo.blockSignals(False)
        # As wide as its longest entry: a crowded title row must not cut a name short,
        # which the Windows 11 style, with its wider combo boxes, otherwise does.
        self.enzyme_set_combo.setMinimumWidth(
            min(self.enzyme_set_combo.sizeHint().width(), _MAX_SET_CHOOSER_WIDTH)
        )
        keys = [choice.key for choice in choices]
        choice = self.analysis.enzyme_choice
        self.set_enzyme_choice(choice if choice in keys else DEFAULT_CHOICE)

    # ------------------------------------------------------------------ construction

    def _build_central_widget(self) -> None:
        self.placeholder = self._build_welcome_page()

        self.header = DocumentHeader(
            self._kind_labels(),
            self.design_primers_action,
            self.digest_action,
            [*self._cloning_actions, self.ligation_action, self.gateway_action, self.pcr_action],
            self.sequencing_action,
            self.export_figure_action,
            self.undo_action,
            self.redo_action,
        )
        self.header.record_chosen.connect(lambda _index: self._show_current_record())
        self.header.kind_chosen.connect(lambda kind: self.set_record_kind(self.current_index, kind))
        self.header.view_chosen.connect(self._set_view)

        self.map_view = MapWidget(self.selection)
        self.map_view.feature_activated.connect(self._edit_feature)
        self.map_scroll = MapScrollArea(self.map_view)
        self.map_panel = FigurePanel(self.tr("Map"), self.map_scroll)
        # Icons only: A, B and C stand side by side from WIDE_FROM (``gui/shell_layout.py``).
        for action in (self.circular_action, self.linear_action):
            self.map_panel.add_tool(tool_button(action))
        self.map_panel.add_tool_separator()
        for action in (self.export_map_action, self.edit_map_action, self.print_action):
            self.map_panel.add_tool(tool_button(action))
        self.map_panel.add_tool_separator()
        for action in (self.zoom_out_action, self.zoom_in_action):
            self.map_panel.add_tool(tool_button(action))
        self.map_panel.add_tool_separator()
        self.map_panel.add_tool(tool_button(self.show_orfs_action, text=True))

        self.sequence_view = SequenceView(self.selection)
        self.sequence_view.setFrameShape(QFrame.Shape.NoFrame)
        self.sequence_view.feature_activated.connect(self._edit_feature)
        self.sequence_view.bases_typed.connect(self._ask_for_bases)
        self.sequence_view.delete_requested.connect(self._delete_from_keyboard)
        self.find_bar = FindBar()
        self.find_bar.hide()
        self.find_bar.find_next.connect(lambda: self._find_from_bar(backwards=False))
        self.find_bar.find_previous.connect(lambda: self._find_from_bar(backwards=True))
        self.find_bar.closed.connect(self.sequence_view.setFocus)
        sequence_body = QWidget()
        sequence_layout = QVBoxLayout(sequence_body)
        sequence_layout.setContentsMargins(0, 0, 0, 0)
        sequence_layout.setSpacing(0)
        sequence_layout.addWidget(self.sequence_view, stretch=1)
        sequence_layout.addWidget(self.find_bar)
        self.translation_combo = QComboBox()
        self.translation_combo.setToolTip(self.tr("Translation shown under the sequence"))
        for frame_count, action in self.translation_actions.items():
            self.translation_combo.addItem(action.iconText(), frame_count)
        self.translation_combo.activated.connect(
            lambda row: self.set_translation(self.translation_combo.itemData(row))
        )
        self.sequence_panel = FigurePanel(self.tr("Sequence"), sequence_body)
        self.sequence_panel.add_tool(self.translation_combo)
        self.sequence_panel.add_tool_separator()
        self.sequence_panel.add_tool(tool_button(self.show_orfs_action, text=True))
        self.sequence_panel.add_tool_separator()
        self.sequence_panel.add_tool(tool_button(self.find_action))
        self.sequence_panel.add_tool(tool_button(self.print_sequence_action))

        self.feature_model = FeatureTableModel(self)
        self.feature_view = QTableView()
        self.feature_view.setModel(self.feature_model)
        self.feature_view.setItemDelegate(FeatureRowDelegate(self.feature_view))
        self.feature_view.setIconSize(QSize(10, 10))
        style_table(self.feature_view)
        # C is wider than the columns need: Name takes the rest, no empty strip right of Length.
        self.feature_view.horizontalHeader().setSectionResizeMode(
            FeatureTableModel.COLUMN_NAME, QHeaderView.ResizeMode.Stretch
        )
        self.feature_view.selectionModel().currentRowChanged.connect(self._on_table_row_changed)
        self.feature_view.doubleClicked.connect(lambda index: self._edit_feature(index.row()))
        self.features_panel = Panel(self.tr("Features"), self.feature_view)
        EmptyHint(
            self.feature_view,
            self.tr("This record has no features yet."),
            (self.new_feature_action, self.annotate_action),
        )
        self.features_panel.add_tool(tool_button(self.new_feature_action, text=True))
        self.features_panel.add_tool(tool_button(self.edit_feature_action))
        self.features_panel.add_tool(tool_button(self.delete_feature_action))

        self.enzyme_model = EnzymeTableModel(self)
        self.enzyme_view = QTableView()
        self.enzyme_view.setModel(self.enzyme_model)
        style_table(self.enzyme_view, characters=MAX_CHARACTERS_WIDE)
        self.enzyme_view.clicked.connect(lambda index: self.select_enzyme_site(index.row()))
        self.enzyme_set_combo = QComboBox()
        self.enzyme_set_combo.setToolTip(self.tr("Which enzymes to look for"))
        # Never cut the name short; a long name of a user's set stops at a sensible width.
        self.enzyme_set_combo.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToContents)
        self.enzyme_set_combo.setMaximumWidth(_MAX_SET_CHOOSER_WIDTH)
        self.enzyme_set_combo.activated.connect(
            lambda row: self.set_enzyme_choice(self.enzyme_set_combo.itemData(row))
        )
        self.cut_filter_combo = QComboBox()
        self.cut_filter_combo.setToolTip(self.tr("Which enzymes to list, by how often they cut"))
        for cut_filter in CutFilter:
            self.cut_filter_combo.addItem(cut_filter_label(cut_filter), cut_filter)
        self.cut_filter_combo.setCurrentIndex(
            self.cut_filter_combo.findData(self.analysis.cut_filter)
        )
        self.cut_filter_combo.setMinimumWidth(self.cut_filter_combo.sizeHint().width())
        self.cut_filter_combo.activated.connect(
            lambda row: self.set_cut_filter(self.cut_filter_combo.itemData(row))
        )
        self.enzyme_search_edit = QLineEdit()
        self.enzyme_search_edit.setPlaceholderText(self.tr("Search name or site"))
        self.enzyme_search_edit.setClearButtonEnabled(True)
        self.enzyme_search_edit.textChanged.connect(self._filter_enzyme_table)
        self.enzymes_panel = Panel(self.tr("Enzymes"), self.enzyme_view)
        EmptyHint(
            self.enzyme_view,
            self.tr("No enzyme of this set matches the filter. Try another set or filter."),
        )
        self.enzymes_panel.add_tool(self.enzyme_set_combo)
        self.enzymes_panel.add_tool(self.cut_filter_combo)
        self.enzymes_panel.add_tool(self.enzyme_search_edit)
        self.enzymes_panel.add_tool_separator()
        self.enzymes_panel.add_tool(tool_button(self.show_cuts_action))
        self.enzymes_panel.add_tool(tool_button(self.digest_action))
        self.enzymes_panel.add_tool(tool_button(self.enzyme_sets_action))

        self.orf_model = OrfTableModel(self)
        self.orf_view = QTableView()
        self.orf_view.setModel(self.orf_model)
        style_table(self.orf_view)
        self.orf_view.clicked.connect(
            lambda index: self.selection.select_location(self.orf_model.orf(index.row()).location)
        )
        self.orf_view.addAction(self.add_orf_action)
        self.orf_view.setContextMenuPolicy(Qt.ContextMenuPolicy.ActionsContextMenu)
        self.orfs_panel = Panel(self.tr("ORFs"), self.orf_view)
        EmptyHint(self.orf_view, self.tr("No ORF under the ORF settings."))
        self.orfs_panel.add_tool(tool_button(self.show_orfs_action, text=True))
        self.orfs_panel.add_tool(tool_button(self.add_orf_action))

        self.frame_model = FrameTableModel(self)
        self.frame_view = QTableView()
        self.frame_view.setModel(self.frame_model)
        style_table(self.frame_view, characters=MAX_CHARACTERS_WIDE)
        self.frame_view.clicked.connect(
            lambda index: self.selection.select_location(
                self.frame_model.problem(index.row()).location
            )
        )
        self.frames_panel = Panel(self.tr("Frames"), self.frame_view)
        EmptyHint(self.frame_view, self.tr("Every CDS reads in frame."))

        # Panel C: the tables, beside map and sequence or, on a laptop, over them.
        self.tool_panel = ToolPanel()
        self.tool_panel.add_panel("features", self.features_panel)
        self.tool_panel.add_panel("enzymes", self.enzymes_panel)
        self.tool_panel.add_panel("primers", self.primers_panel)
        self.tool_panel.add_panel("orfs", self.orfs_panel)
        self.tool_panel.add_panel("frames", self.frames_panel)
        self._build_alignments_panel()
        self.tool_panel.add_panel("alignments", self.alignments_panel)
        self.history_panel = HistoryPanel()
        self.tool_panel.add_panel("history", self.history_panel)
        self.tool_panel.current_changed.connect(self._on_tool_tab_changed)
        self.work_area = WorkArea(self.map_panel, self.sequence_panel, self.tool_panel)
        self.tools_action.setChecked(not self.tool_panel.isHidden())
        self.work_area.tools_shown.connect(self.tools_action.setChecked)

        content_page = QWidget()
        content_layout = QVBoxLayout(content_page)
        content_layout.setContentsMargins(SPACE_S, SPACE_S, SPACE_S, SPACE_XS)
        content_layout.setSpacing(SPACE_S)
        content_layout.addWidget(self.header)
        content_layout.addWidget(self.work_area, stretch=1)

        self.pages = QStackedWidget()
        self.pages.addWidget(self.placeholder)
        self.pages.addWidget(content_page)
        self._content_page = content_page

        # A tab for each open file, above everything that shows the current one.
        self.tabs_row = TabRow(
            self.open_files,
            self.command_palette_action.shortcut().toString(QKeySequence.SequenceFormat.NativeText),
        )
        self.file_tabs = self.tabs_row.tabs
        self.file_tabs.set_home_tooltip(
            self.tr("Start page ({0})").format(
                self.home_action.shortcut().toString(QKeySequence.SequenceFormat.NativeText)
            )
        )
        self.file_tabs.home_requested.connect(self.show_start_page)
        self.file_tabs.file_requested.connect(self.show_file)
        self.file_tabs.close_requested.connect(self.close_file)
        self.file_tabs.task_requested.connect(self.show_task)
        self.file_tabs.task_close_requested.connect(self.close_task)
        self.tabs_row.plus.clicked.connect(self.open_action.trigger)
        self.tabs_row.search.clicked.connect(self.show_command_palette)
        self.file_tree = FileTree(lambda: self._last_directory)
        self.file_tree.open_requested.connect(self.open_path)
        self.tabs_row.files.clicked.connect(self.files_action.trigger)
        self.files_action.toggled.connect(self.tabs_row.files.setChecked)

        central = QWidget()
        central_layout = QVBoxLayout(central)
        central_layout.setContentsMargins(0, 0, 0, 0)
        central_layout.setSpacing(0)
        central_layout.addWidget(self.tabs_row)
        body = QHBoxLayout()
        body.setSpacing(0)
        body.addWidget(self.file_tree)
        body.addWidget(self.pages, stretch=1)
        central_layout.addLayout(body, stretch=1)
        self.setCentralWidget(central)

    def _build_welcome_page(self) -> WelcomePage:
        """What the window shows before a file is opened."""
        formats = ", ".join(file_format.label for file_format in readable_formats())
        page = WelcomePage(formats)
        page.open_requested.connect(self._choose_and_open)
        page.file_chosen.connect(self.open_recent)
        page.clear_requested.connect(self.clear_recent_files)
        page.set_files(recent_files())
        self.welcome_open_button = page.open_button
        return page

    def _build_messages_dock(self) -> None:
        self.message_list = QListWidget()
        self.message_list.setWordWrap(True)
        self.messages_dock = QDockWidget(self.tr("Messages"), self)
        self.messages_dock.setObjectName("messages")
        self.messages_dock.setWidget(self.message_list)
        self.addDockWidget(Qt.DockWidgetArea.BottomDockWidgetArea, self.messages_dock)
        self.messages_dock.hide()

    def _build_selection_bar(self) -> None:
        """The buttons over a selection in the map or the sequence: menu actions."""
        self.selection_bar = SelectionBar(
            self.selection,
            [
                (self.design_primers_action, self.tr("Design Primers")),
                (self.new_feature_action, self.tr("Add Feature")),
                (self.feature_translation_action, self.tr("Translate")),
                (self.copy_action, self.tr("Copy")),
            ],
            self.show_context_menu,
            self.tr("More"),
        )
        self.selection_bar.add_view(self.sequence_view, self.sequence_view)
        self.selection_bar.add_view(self.map_view, self.map_scroll)

    def show_context_menu(self, point: QPoint) -> None:
        """The menu of what fits the selection, at a global position. It does not block;
        the one shown last is :attr:`context_menu_shown`."""
        if self.context_menu_shown is not None and shiboken6.isValid(self.context_menu_shown):
            self.context_menu_shown.close()
        menu = context_menu(self, target_of_selection(self))
        menu.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        self.context_menu_shown = menu
        menu.popup(point)

    def _feature_table_menu(self, point: QPoint) -> None:
        """Right-click on a row: select its feature first, unless it is selected."""
        index = self.feature_view.indexAt(point)
        if not index.isValid():
            return
        selection_model = self.feature_view.selectionModel()
        if not selection_model.isRowSelected(index.row(), index.parent()):
            self.feature_view.selectRow(index.row())
        self.show_context_menu(self.feature_view.viewport().mapToGlobal(point))

    def _action(self, text: str, slot, shortcut=None) -> QAction:
        action = QAction(text, self)
        if shortcut is not None:
            action.setShortcut(shortcut)
            # On the window itself, so that the key works while the menu bar is hidden.
            self.addAction(action)
        action.triggered.connect(slot)
        return action

    def _build_actions(self) -> None:
        keys = QKeySequence.StandardKey
        self.open_action = self._action(self.tr("&Open..."), self._choose_and_open, keys.Open)
        self.recent_menu = QMenu(self.tr("Open &Recent"), self)
        self.recent_menu.aboutToShow.connect(self._fill_recent_menu)
        self.save_action = self._action(self.tr("&Save"), self._save, keys.Save)
        self.save_as_action = self._action(
            self.tr("Save &As..."), self._choose_and_save, keys.SaveAs
        )
        self.export_map_action = self._action(
            self.tr("&Export Map..."), self._choose_and_export_map
        )
        self.print_action = self._action(self.tr("&Print..."), self._print_shown, keys.Print)
        self.print_sequence_action = self._action(
            self.tr("Print &Sequence..."), self._choose_and_print_sequence
        )
        self.close_action = self._action(self.tr("&Close"), lambda: self.close_file(), keys.Close)
        self.close_action.setToolTip(self.tr("Close the file shown"))
        self.home_action = self._action(
            self.tr("&Start Page"), self.show_start_page, QKeySequence("Alt+Home")
        )
        self.home_action.setToolTip(self.tr("Show the start page; the files stay open"))
        self.command_palette_action = self._action(
            self.tr("Find a &Command..."), self.show_command_palette, QKeySequence("Ctrl+K")
        )
        self.command_palette_action.setIcon(icon("find"))
        self.command_palette_action.setToolTip(self.tr("Find any menu command by its name"))
        self.next_tab_action = self._action(
            self.tr("Ne&xt Tab"), lambda: self.show_next_tab(1), keys.NextChild
        )
        self.previous_tab_action = self._action(
            self.tr("Pre&vious Tab"), lambda: self.show_next_tab(-1), keys.PreviousChild
        )
        self.quit_action = self._action(self.tr("E&xit"), self.close, keys.Quit)
        self.export_map_action.setToolTip(self.tr("Export the map as PNG, SVG or PDF"))
        self.print_action.setToolTip(
            self.tr("Print what the tab shows: the map of a file, the result of a task")
        )
        self.print_sequence_action.setToolTip(
            self.tr("Print the sequence with its features, translations and cut sites")
        )
        self.quit_action.setMenuRole(QAction.MenuRole.QuitRole)

        self.undo_action = self._action(self.tr("&Undo"), self._undo, keys.Undo)
        self.redo_action = self._action(self.tr("&Redo"), self._redo, keys.Redo)
        self.cut_action = self._action(self.tr("Cu&t"), self._cut, keys.Cut)
        self.copy_action = self._action(
            self.tr("&Copy"), lambda: self._copy(as_reverse_complement=False), keys.Copy
        )
        self.copy_reverse_action = self._action(
            self.tr("Copy &Reverse Complement"),
            lambda: self._copy(as_reverse_complement=True),
            QKeySequence("Ctrl+Shift+C"),
        )
        self.paste_action = self._action(self.tr("&Paste"), self._paste, keys.Paste)
        self.insert_action = self._action(self.tr("&Insert Bases"), lambda: self._ask_for_bases(""))
        self.insert_action.setToolTip(
            self.tr("Type bases into a field at the cursor; Enter inserts them, Esc discards")
        )
        #: The field at the caret while bases are typed, else ``None``.
        self.insert_field: InsertField | None = None
        # While it is open: what its bases go into, and the status line it covers.
        self._field_target: tuple = ()
        self._status_before_field = self._field_hint = ""
        self.delete_action = self._action(self.tr("&Delete Bases"), self.delete_selection)
        self.select_all_action = self._action(
            self.tr("Select &All"), self._select_all, keys.SelectAll
        )
        self.find_action = self._action(self.tr("&Find..."), self._open_find_bar, keys.Find)
        self.find_next_action = self._action(
            self.tr("Find &Next"), lambda: self._find_from_bar(backwards=False), keys.FindNext
        )
        self.find_previous_action = self._action(
            self.tr("Find Pre&vious"),
            lambda: self._find_from_bar(backwards=True),
            keys.FindPrevious,
        )

        self.new_feature_action = self._action(
            self.tr("&New Feature..."), self._new_feature, QKeySequence("Ctrl+Shift+N")
        )
        self.edit_feature_action = self._action(
            self.tr("&Edit Feature..."), lambda: self._edit_feature(self.selection.feature_index)
        )
        self.delete_feature_action = self._action(
            self.tr("&Delete Feature"), self._delete_selected_feature
        )
        self._feature_actions = [
            self.new_feature_action,
            self.edit_feature_action,
            self.delete_feature_action,
        ]
        self.annotate_action = self._action(
            self.tr("&Annotate from Libraries..."), self._annotate, QKeySequence("Ctrl+Shift+A")
        )
        self.add_to_library_action = self._action(
            self.tr("Add to &Library..."), self._add_to_library
        )

        self.show_cuts_action = self._action(
            self.tr("&Show Cut Sites"),
            lambda: self._show_analysis_in_views(),
            QKeySequence("Ctrl+Shift+E"),
        )
        self.show_cuts_action.setCheckable(True)
        self.show_cuts_action.setChecked(True)
        self.show_cuts_action.setToolTip(self.tr("Mark the cut sites in the map and the sequence"))
        self.show_orfs_action = self._action(
            self.tr("Show &ORFs"), lambda: self.set_orfs_shown(self.show_orfs_action.isChecked())
        )
        self.show_orfs_action.setCheckable(True)
        self.files_action = self._action(
            self.tr("Show &Files"), lambda shown: self.file_tree.set_shown(shown)
        )
        self.files_action.setCheckable(True)
        self.files_action.setToolTip(self.tr("Show the sequence files of the folder used last"))
        self.tools_action = self._action(
            self.tr("Show &Tables"),
            lambda shown: self.work_area.open_tools() if shown else self.work_area.close_tools(),
        )
        self.tools_action.setCheckable(True)
        self.tools_action.setToolTip(
            self.tr("Show the tables beside the views, or fold them to their tabs at the edge")
        )
        self.show_orfs_action.setChecked(orfs_shown())
        self.show_orfs_action.setToolTip(
            self.tr("Show open reading frames in the map and the sequence (Settings: ORFs)")
        )
        self.copy_translation_action = self._action(
            self.tr("Copy &Translation"), self.copy_translation
        )
        self.copy_translation_action.setToolTip(
            self.tr("Copy the protein of the selected feature or bases")
        )
        self.feature_translation_action = self._action(
            self.tr("T&ranslation..."), self._show_feature_translation
        )
        self.feature_translation_action.setToolTip(
            self.tr("Show the protein of the selected feature or bases")
        )
        self.add_orf_action = self._action(self.tr("Add ORF as &Feature"), self.add_orf_as_feature)
        self.add_orf_action.setToolTip(self.tr("Annotate the selected ORF as a CDS"))
        self.add_orf_action.setEnabled(False)

        # Which name an isoschizomer gets: as one supplier sells it, or the prototype.
        self.name_actions: dict[str, QAction] = {}
        name_group = QActionGroup(self)
        suppliers = rebase_enzymes().suppliers
        choices = [(PROTOTYPE_NAMES, self.tr("Prototype (REBASE)"))]
        choices += sorted(
            ((code, name) for code, name in suppliers.items()), key=lambda c: c[1].casefold()
        )
        for code, text in choices:
            action = QAction(text, self)
            action.setCheckable(True)
            action.triggered.connect(lambda _=False, code=code: self.set_enzyme_name_supplier(code))
            name_group.addAction(action)
            self.name_actions[code] = action
        self.name_actions[self.enzyme_sets.name_supplier].setChecked(True)
        # Which methylation the DNA carries; also offered by "Change" under the map.
        self.methylation_menu = QMenu(self.tr("&Methylation"), self)
        methylation_group = QActionGroup(self)
        names = {
            frozenset({"Dam", "Dcm"}): self.tr("Dam and Dcm"),
            frozenset({"Dam"}): self.tr("Dam only"),
            frozenset({"Dcm"}): self.tr("Dcm only"),
            frozenset(): self.tr("None"),
        }
        self.methylation_actions: dict[frozenset[str], QAction] = {}
        for methylases in METHYLATION_CHOICES:
            action = self.methylation_menu.addAction(names[methylases])
            action.setCheckable(True)
            action.triggered.connect(lambda _=False, m=methylases: self.set_methylation(m))
            methylation_group.addAction(action)
            self.methylation_actions[methylases] = action
        self.conditions_action = QAction(self.tr("Change"), self)
        self.conditions_action.setMenu(QMenu(self))
        self.names_menu = QMenu(self.tr("&Names of Isoschizomers"), self)
        self.names_menu.setToolTipsVisible(True)
        self.names_menu.addAction(self.name_actions[PROTOTYPE_NAMES])
        self.names_menu.addSeparator()
        self.names_menu.addActions(
            [action for code, action in self.name_actions.items() if code != PROTOTYPE_NAMES]
        )

        self.circular_action = self._action(
            self.tr("&Circular Map"), lambda: self.set_map_mode(MapMode.CIRCULAR)
        )
        self.linear_action = self._action(
            self.tr("&Linear Map"), lambda: self.set_map_mode(MapMode.LINEAR)
        )
        self.zoom_in_action = self._action(
            self.tr("Zoom &In"), lambda: self.zoom_map(1.5), keys.ZoomIn
        )
        self.zoom_in_action.setIcon(icon("zoom-in"))
        self.zoom_in_action.setToolTip(self.tr("Enlarge the map (Ctrl+wheel)"))
        self.zoom_out_action = self._action(
            self.tr("Zoom &Out"), lambda: self.zoom_map(1 / 1.5), keys.ZoomOut
        )
        self.zoom_out_action.setIcon(icon("zoom-out"))
        self.zoom_out_action.setToolTip(self.tr("Shrink the map (Ctrl+wheel)"))
        self.fit_map_action = self._action(
            self.tr("&Fit Map"), lambda: self.zoom_map(0), QKeySequence("Ctrl+0")
        )
        map_modes = QActionGroup(self)
        for action in (self.circular_action, self.linear_action):
            action.setCheckable(True)
            map_modes.addAction(action)
        self.circular_action.setChecked(True)

        self.translation_actions = {
            0: self._action(self.tr("&No Translation"), lambda: self.set_translation(0)),
            OWN_FRAMES: self._action(
                self.tr("&Automatic Reading Frame"), lambda: self.set_translation(OWN_FRAMES)
            ),
            3: self._action(self.tr("&3 Reading Frames"), lambda: self.set_translation(3)),
            6: self._action(self.tr("&6 Reading Frames"), lambda: self.set_translation(6)),
        }
        self.translation_actions[OWN_FRAMES].setToolTip(
            self.tr("Translate each CDS, and each ORF where none is annotated, in its own frame")
        )
        translations = QActionGroup(self)
        for action in self.translation_actions.values():
            action.setCheckable(True)
            translations.addAction(action)
        self.translation_actions[0].setChecked(True)

        # The toolbar shows a short, fixed text; the menu says what would be undone.
        self.undo_action.setIconText(self.tr("Undo"))
        self.redo_action.setIconText(self.tr("Redo"))
        for action, name in (
            (self.open_action, "open"),
            (self.save_action, "save"),
            (self.home_action, "home"),
            (self.export_map_action, "export"),
            (self.print_action, "print"),
            (self.print_sequence_action, "print"),
            (self.undo_action, "undo"),
            (self.redo_action, "redo"),
            (self.find_action, "find"),
            (self.find_next_action, "next"),
            (self.find_previous_action, "previous"),
            (self.new_feature_action, "add"),
            (self.edit_feature_action, "edit"),
            (self.delete_feature_action, "delete"),
            (self.show_cuts_action, "cut"),
            (self.circular_action, "map-circular"),
            (self.linear_action, "map-linear"),
        ):
            action.setIcon(icon(name))
            # A switch shows its state as a check mark in menus; the icon is for buttons.
            action.setIconVisibleInMenu(not action.isCheckable())

        self.about_action = self._action(self.tr("&About {0}").format(APP_NAME), self._show_about)
        self.about_action.setMenuRole(QAction.MenuRole.AboutRole)
        self.about_qt_action = self._action(self.tr("About &Qt"), QApplication.aboutQt)
        self.about_qt_action.setMenuRole(QAction.MenuRole.AboutQtRole)

    def _menu_items(self) -> list[tuple[str, QAction | None]]:
        """What each main menu holds, in order: the window's own actions around those of
        its areas. ``None`` is a separator."""
        own_head = [
            *(
                ("file", a)
                for a in (
                    self.open_action,
                    self.recent_menu.menuAction(),
                    self.save_action,
                    self.save_as_action,
                    self.close_action,
                    None,
                    self.export_map_action,
                    self.print_action,
                    self.print_sequence_action,
                )
            ),
            *(
                ("edit", a)
                for a in (
                    self.undo_action,
                    self.redo_action,
                    None,
                    self.cut_action,
                    self.copy_action,
                    self.copy_reverse_action,
                    self.paste_action,
                    self.insert_action,
                    self.delete_action,
                    None,
                    self.select_all_action,
                    None,
                    self.find_action,
                    self.find_next_action,
                    self.find_previous_action,
                )
            ),
            *(
                ("view", a)
                for a in (
                    self.command_palette_action,
                    None,
                    self.home_action,
                    self.next_tab_action,
                    self.previous_tab_action,
                    None,
                    self.circular_action,
                    self.linear_action,
                    self.zoom_in_action,
                    self.zoom_out_action,
                    self.fit_map_action,
                    None,
                    *self.translation_actions.values(),
                    None,
                    self.show_cuts_action,
                    self.show_orfs_action,
                    None,
                    self.files_action,
                    self.tools_action,
                    self.messages_dock.toggleViewAction(),
                )
            ),
            *(
                ("sequence", a)
                for a in (
                    *self._feature_actions,
                    None,
                    self.annotate_action,
                    self.add_to_library_action,
                    None,
                    self.feature_translation_action,
                    self.copy_translation_action,
                    None,
                    self.add_orf_action,
                )
            ),
        ]
        own_tail = [
            ("sequence", self.methylation_menu.menuAction()),
            ("sequence", self.names_menu.menuAction()),
            ("file", None),
            ("file", self.quit_action),
            ("help", self.about_action),
            ("help", self.about_qt_action),
        ]
        return [
            *own_head,
            *self._map_editor_menu_items(),
            *self._figure_menu_items(),
            *self._digest_menu_items(),
            *self._gc_menu_items(),
            *self._structure_menu_items(),
            *self._primer_menu_items(),
            *self._ligation_menu_items(),
            *self._gateway_menu_items(),
            *self._codon_menu_items(),
            *self._pcr_menu_items(),
            *self._sequencing_menu_items(),
            *self._pairwise_menu_items(),
            *self._multiple_menu_items(),
            *self._batch_menu_items(),
            *self._library_menu_items(),
            *self._folder_menu_items(),
            *self._update_menu_items(),
            *own_tail,
        ]

    def _build_menus_and_toolbar(self) -> None:
        titles = {
            "file": self.tr("&File"),
            "edit": self.tr("&Edit"),
            "view": self.tr("&View"),
            "sequence": self.tr("&Sequence"),
            "primers": self.tr("&Primers"),
            "cloning": self.tr("&Cloning"),
            "alignment": self.tr("&Alignment"),
            "help": self.tr("&Help"),
        }
        menus = {key: self.menuBar().addMenu(title) for key, title in titles.items()}
        for key, action in self._menu_items():
            if action is None:
                menus[key].addSeparator()  # Qt drops a separator at either end or doubled
            else:
                menus[key].addAction(action)

        #: The actions that need a file shown; the rest of their state comes and goes.
        self._file_actions = (
            self.save_action,
            self.save_as_action,
            self.close_action,
            self.export_map_action,
            self.edit_map_action,
            self.export_figure_action,
            # Without a file they would take the zoom keys from a task tab (map editor).
            self.zoom_in_action,
            self.zoom_out_action,
            self.fit_map_action,
            self.print_action,
            self.print_sequence_action,
            self.select_all_action,
            self.find_action,
            self.find_next_action,
            self.find_previous_action,
            self.new_feature_action,
            self.annotate_action,
            self.add_to_library_action,
            self.digest_action,
            self.gc_action,
            self.ligation_action,
            self.gateway_action,
            self.pcr_action,
            self.sequencing_action,
            self.tools_action,
        )
        conditions = self.conditions_action.menu()
        conditions.addActions(list(self.methylation_actions.values()))
        conditions.addSeparator()
        conditions.addAction(self.enzyme_sets_action)
        self.commands = CommandRegistry()
        no_file = lambda: self.tr("Open a file first.")  # noqa: E731
        reasons = dict.fromkeys(self._file_actions, no_file)
        reasons[self.gc_action] = self.why_no_gc_curve  # a record can also be too short
        reasons[self.codon_action] = self._why_no_codons
        self.commands.add_menus(self.menuBar(), reasons)
        self._register_digest_commands()
        self._register_multiple_commands()
        self._register_structure_commands()

        # Right-click menus of the three views: they select first, then ask.
        self.context_menu_shown: QMenu | None = None
        self.sequence_view.context_requested.connect(self.show_context_menu)
        self.map_view.context_requested.connect(self.show_context_menu)
        self.feature_view.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.feature_view.customContextMenuRequested.connect(self._feature_table_menu)

    # ------------------------------------------------------------------ display

    def _refresh(self) -> None:
        """Bring every widget in line with the current file, shown as it was left."""
        file = self.open_files.current
        document = file.document if file is not None else None
        has_document = document is not None
        for action in self._file_actions:
            action.setEnabled(has_document)
        self.gc_action.setEnabled(self.why_no_gc_curve() is None)
        group = self.open_files.undo_group
        self.undo_action.setEnabled(group.canUndo())
        self.redo_action.setEnabled(group.canRedo())
        self._update_undo_texts()

        records = document.records if document is not None else ()
        self.header.set_records(
            [record.name for record in records],
            min(file.record_index, len(records) - 1) if file is not None else -1,
        )
        self._show_kinds_in_chooser()

        if document is None:
            self.pages.setCurrentWidget(self._shown_task or self.placeholder)
            self.statusBar().clearMessage()
            self.statusBar().setToolTip("")
        else:
            self.pages.setCurrentWidget(self._content_page)
            # The full path would run under the selection on the right; it is the tooltip.
            self.statusBar().showMessage(f"{document.path.name} ({document.format.label})")
            self.statusBar().setToolTip(str(document.path))
        self._update_title()
        self._show_file_messages(file)
        self._show_current_record(previous=file.analysis if file is not None else None)
        if file is not None:
            # After the record: its analysis says which tables apply.
            self.tool_panel.set_current(file.tool_tab)
            self._restore_view_state(file)

    def show_command_palette(self) -> None:
        # The recent files are made when their menu opens; make them now for the palette.
        self._fill_recent_menu()
        self.commands.add_menus(self.menuBar())
        CommandPalette(self.commands, self, self.palette_finds()).exec()

    def palette_finds(self) -> list[Find]:
        """The features and the cutting enzymes of the record shown, for the palette:
        choosing a feature selects it, an enzyme its first cut site."""
        record = self.current_record
        if record is None:
            return []
        finds = []
        feature_word, enzyme_word = self.tr("Feature"), self.tr("Enzyme")
        for index, feature in enumerate(record.features):
            if feature.type == "source":
                continue
            location = feature.location
            finds.append(
                Find(
                    f"{feature_word}{SEPARATOR}{feature.label}",
                    f"{feature.type}, {location.to_insdc()}",
                    lambda i=index, at=location: self.selection.select_feature(i, at),
                )
            )
        by_enzyme: dict[str, list[CutSite]] = {}
        for cut in self.analysis.cut_sites:
            by_enzyme.setdefault(cut.enzyme.name, []).append(cut)
        for name in sorted(by_enzyme, key=str.casefold):
            cuts = sorted(by_enzyme[name], key=lambda cut: cut.top)
            sites = self.tr("%n site(s)", "", len(cuts))
            finds.append(
                Find(
                    f"{enzyme_word}{SEPARATOR}{name}",
                    sites,
                    lambda at=cuts[0].site: self.selection.select_location(at),
                )
            )
        return finds

    def _update_title(self) -> None:
        document = self.document
        if document is None:
            self.setWindowTitle(APP_NAME)
            self.setWindowModified(False)
            return
        # Qt replaces [*] by a marker while there are unsaved changes.
        self.setWindowTitle(f"{document.path.name}[*] - {APP_NAME}")
        self.setWindowModified(document.is_modified)

    def _show_current_record(self, previous: RecordAnalysis | None = None) -> None:
        """Show another record: everything starts from scratch. ``previous`` is an
        analysis of the record kept from before, if there is one."""
        record = self.current_record
        self.selection.clear()
        self.feature_model.set_features(record.features if record else ())
        self.find_bar.set_status("")
        if record is not None:
            self.set_map_mode(MapMode.CIRCULAR if record.is_circular else MapMode.LINEAR)
        self._apply_kind()
        self._show_record_header()
        self._analyse_current_record(previous)
        self._find_primer_sites()
        self._show_record_in_views(keep_position=False)
        self._on_selection_changed()

    def _kind_labels(self) -> dict[RecordKind, str]:
        return {
            RecordKind.SEQUENCE: self.tr("Sequence"),
            RecordKind.PRIMER: self.tr("Primer"),
            RecordKind.SEQUENCING_READ: self.tr("Sequencing read"),
        }

    def _show_kinds_in_chooser(self) -> None:
        """Mark primers and sequencing reads in the chooser of records."""
        if self.document is None:
            return
        labels = self._kind_labels()
        combo = self.header.record_combo
        for index, record in enumerate(self.document.records[: combo.count()]):
            classification = self.record_kind(index)
            plain = classification.kind is RecordKind.SEQUENCE
            combo.setItemText(
                index, record.name if plain else f"{record.name}  ({labels[classification.kind]})"
            )
            combo.setItemData(
                index,
                f"{labels[classification.kind]}: {classification.reason}",
                Qt.ItemDataRole.ToolTipRole,
            )

    def _apply_kind(self) -> None:
        """Primers and sequencing reads are single strands and have nothing to map."""
        kind = self.record_kind().kind
        plain = kind is RecordKind.SEQUENCE
        file = self.open_files.current
        view = file.view if file is not None else "both"
        self.map_panel.setVisible(plain and view != "sequence")
        self.map_view.setVisible(plain)
        self.sequence_panel.setVisible(view != "map" or not plain)
        self.sequence_view.set_single_stranded(not plain)
        self.header.set_view(view, map_shown=plain)

    def _set_view(self, view: str) -> None:
        """Show the map, the sequence or both; each file keeps its own choice."""
        file = self.open_files.current
        if file is not None:
            file.view = view
            self._apply_kind()

    def _show_record_header(self) -> None:
        record = self.current_record
        if record is None:
            return
        classification = self.record_kind()
        self.header.kind_combo.setCurrentIndex(self.header.kind_combo.findData(classification.kind))
        self.header.kind_combo.setToolTip(
            self.tr("Record type: what this record is. Guessed from: {0}").format(
                classification.reason
            )
        )
        topology = self.tr("circular") if record.is_circular else self.tr("linear")
        features = self.tr("Features: {0}").format(len(record.features))
        self.header.name_label.setText(record.name)
        double_stranded = not self._shows_single_strand()
        gc, weight = composition(
            record.sequence,
            double_stranded=double_stranded,
            circular=record.is_circular,
            rna=record.is_rna,
        )
        self.header.details_label.setText(
            ChipLabel.CHIP_SEPARATOR.join(
                (
                    self.length_text(len(record)),
                    topology,
                    record.molecule_type,
                    gc_text(gc),
                    features,
                )
            )
        )
        tooltip = gc_tooltip(gc)
        if weight is not None:
            tooltip += "\n\n" + weight_tooltip(
                weight, double_stranded=double_stranded, circular=record.is_circular
            )
        self.header.details_label.setToolTip(tooltip)
        self.features_panel.set_info(QLocale().toString(len(record.features)))
        self.header.description_label.setText(record.description)
        self.header.description_label.setVisible(bool(record.description))

    def _on_record_changed(self, file: OpenFile, index: int) -> None:
        """A record was edited, undone or redone: redraw it where it is."""
        if file is not self.open_files.current or index != self.current_index:
            return
        record = self.current_record
        assert record is not None
        # Coordinates of the old selection may no longer exist.
        self.selection.clear()
        self.feature_model.set_features(record.features)
        self.find_bar.set_status("")
        # An edit can change what the record looks like, for example its length.
        self._show_kinds_in_chooser()
        self._apply_kind()
        self._show_record_header()
        self._analyse_current_record()
        self._find_primer_sites()
        self._show_record_in_views(keep_position=True)
        self._on_selection_changed()

    def _on_modified_changed(self, file: OpenFile) -> None:
        if file is self.open_files.current:
            self.setWindowModified(file.is_modified)

    def _update_undo_texts(self) -> None:
        group = self.open_files.undo_group
        undo = group.undoText() if group.activeStack() else ""
        redo = group.redoText() if group.activeStack() else ""
        # German puts a colon before the step; with no step to undo, it goes.
        self.undo_action.setText(self.tr("&Undo {0}").format(undo).rstrip(": "))
        self.redo_action.setText(self.tr("&Redo {0}").format(redo).rstrip(": "))

    def length_text(self, length: int) -> str:
        """``length`` with the unit the shown record counts in, for dialogs and tabs."""
        unit = self.tr("nt") if self._shows_single_strand() else self.tr("bp")
        return f"{QLocale().toString(length)} {unit}"

    def _shows_single_strand(self) -> bool:
        """Whether the current record counts as one strand: RNA, ss-DNA, a primer or a
        sequencing read."""
        record = self.current_record
        return record is not None and (
            record.is_single_stranded or self.record_kind().kind is not RecordKind.SEQUENCE
        )

    def _show_messages(self, messages: tuple[str, ...], *, reveal: bool = True) -> None:
        """Show messages about the current file (or the program, with no file shown).

        With ``reveal`` false (opening a file) the message window stays as it is and the
        status bar says how many there are, to be read from the View menu."""
        file = self.open_files.current
        shown = bool(messages) and (reveal or not self.messages_dock.isHidden())
        if file is not None:
            file.messages = tuple(messages)
            file.messages_shown = shown
        self.message_list.clear()
        self.message_list.addItems([message_text(message) for message in messages])
        self.messages_dock.setVisible(shown)
        self._count_messages(len(messages))

    def _show_file_messages(self, file: OpenFile | None) -> None:
        """After switching tabs: the messages last shown about that file, in a window
        that is open if it was open when the file was left. The start page has none."""
        messages = file.messages if file is not None else ()
        self.message_list.clear()
        self.message_list.addItems([message_text(message) for message in messages])
        self.messages_dock.setVisible(bool(messages) and file is not None and file.messages_shown)
        self._count_messages(len(messages))

    def _count_messages(self, count: int) -> None:
        self.messages_button.setText(
            self.tr("1 message") if count == 1 else self.tr("{0} messages").format(count)
        )
        self.messages_button.setVisible(count > 0)

    def _open_messages(self) -> None:
        self.messages_dock.show()
        if self.open_files.current is not None:
            self.open_files.current.messages_shown = True

    # ------------------------------------------------------------------ selection

    def _on_table_row_changed(self, current: QModelIndex, previous: QModelIndex) -> None:
        if current.isValid():
            feature = self.feature_model.feature(current.row())
            self.selection.select_feature(current.row(), feature.location)

    def _on_selection_changed(self) -> None:
        """Show the selection in the table and the status bar, and enable what applies."""
        location = self.selection.location
        index = self.selection.feature_index
        has_bases = location is not None and location.length > 0
        can_insert = self.edit_range() is not None
        for action in (self.copy_action, self.copy_reverse_action, self.cut_action):
            action.setEnabled(has_bases)
        self.delete_action.setEnabled(has_bases)
        self.paste_action.setEnabled(can_insert)
        self.insert_action.setEnabled(can_insert)
        self.edit_feature_action.setEnabled(index is not None)
        self.copy_translation_action.setEnabled(has_bases)
        self.feature_translation_action.setEnabled(has_bases)
        self.structure_action.setEnabled(self._can_fold())
        self.add_orf_action.setEnabled(self.selected_orf() is not None)
        self.delete_feature_action.setEnabled(index is not None)

        selection_model = self.feature_view.selectionModel()
        selection_model.blockSignals(True)
        if index is None:
            selection_model.clear()
        else:
            model_index = self.feature_model.index(index, 0)
            selection_model.setCurrentIndex(
                model_index,
                QItemSelectionModel.SelectionFlag.ClearAndSelect
                | QItemSelectionModel.SelectionFlag.Rows,
            )
            self.feature_view.scrollTo(model_index)
        selection_model.blockSignals(False)
        self.feature_view.viewport().update()

        if location is None:
            self.selection_fields.set_fields([])
            self.selection_fields.setToolTip("")
            return
        fields = [location.to_insdc(), self.length_text(location.length)]
        if location.length >= 3:
            fields.append(self.tr("{0} aa").format(QLocale().toString(location.length // 3)))
        if index is not None:
            fields[0] = f"{self.feature_model.feature(index).label}: {fields[0]}"
        tooltip = ""
        record = self.current_record
        if record is not None and location.length:
            # Read on the strand of the selection: a reverse primer weighs as itself.
            double_stranded = not self._shows_single_strand()
            gc, weight = composition(
                record.extract(location),
                double_stranded=double_stranded,
                circular=False,
                rna=record.is_rna,
            )
            fields.append(gc_text(gc))
            tooltip = gc_tooltip(gc)
            if weight is not None:
                fields.append(f"{weight_text(weight)} ({strands_text(double_stranded)})")
                tooltip += "\n\n" + weight_tooltip(
                    weight, double_stranded=double_stranded, circular=False
                )
        self.selection_fields.set_fields(fields)
        self.selection_fields.setToolTip(tooltip)

    def _select_all(self) -> None:
        record = self.current_record
        if record is not None and len(record) > 0:
            self.selection.select_range(0, len(record))

    # ------------------------------------------------------------------ action handlers

    def _report(self, title: str, error: Exception) -> None:
        QMessageBox.warning(self, title, message_text(error))

    def _undo(self) -> None:
        self.open_files.undo_group.undo()

    def _redo(self) -> None:
        self.open_files.undo_group.redo()

    def _copy(self, *, as_reverse_complement: bool) -> None:
        sequence = self.selected_sequence(as_reverse_complement=as_reverse_complement)
        if sequence:
            QApplication.clipboard().setText(sequence)
            self.statusBar().showMessage(
                self.tr("Copied {0}").format(self.length_text(len(sequence))), 5_000
            )

    def _cut(self) -> None:
        self.cut()

    def _paste(self) -> None:
        try:
            self.paste()
        except ValueError as exc:
            self._report(self.tr("Cannot paste"), exc)

    def _delete_from_keyboard(self, forward: bool) -> None:
        self.delete_at_cursor(forward=forward)

    def _ask_for_bases(self, initial: str) -> None:
        """Open the field at the caret for the bases to insert, holding ``initial``.
        Typing in the sequence view lands here, so that a stray key press cannot change
        a sequence unnoticed: only Enter in the field does."""
        record = self.current_record
        if record is None or self.edit_range() is None:
            return
        if self.insert_field is not None and shiboken6.isValid(self.insert_field):
            self.insert_field.insert(initial)
            return
        if not self.sequence_view.isVisible():
            self._set_view("both")
        view = self.sequence_view
        field = InsertField(IUPAC_RNA if record.is_rna else IUPAC_DNA, view)
        field.insert(initial)
        caret = view.caret_rect()
        if caret.isNull():
            location = self.selection.location
            assert location is not None
            view.reveal(location.on_top_strand().segments[0].start)
            caret = view.caret_rect()
        # Above the strands where there is room, else below them: never on the bases.
        x = max(0, min(caret.left(), view.width() - field.width()))
        y = caret.top() - field.height() - 2
        if y < 0:
            y = min(caret.bottom() + 3, view.height() - field.height())
        field.move(x, y)
        field.committed.connect(self._insert_typed_bases)
        field.discarded.connect(self._forget_insert_field)
        # Enter puts the bases at the selection of the shown record: once either is another
        # (a menu, the palette, a tab switch, an undo), the typed bases would land
        # elsewhere. Other analysis changes (a ladder, an enzyme set) leave them be.
        self.selection.changed.connect(field.discard)
        self._field_target = self._insert_target()
        self.insert_field = field
        self.selection_bar.set_suppressed(True)
        # The field's own placeholder never shows once a letter is in it; the file's own
        # line comes back when the field goes.
        self._status_before_field = self.statusBar().currentMessage()
        self._field_hint = field.toolTip()
        self.statusBar().showMessage(self._field_hint)
        field.show()
        field.raise_()
        field.setFocus()

    def _insert_typed_bases(self, bases: str) -> None:
        self._forget_insert_field()
        self.sequence_view.setFocus()
        try:
            self.insert_bases(bases)
        except ValueError as exc:
            self._report(self.tr("Insert Bases"), exc)

    def _forget_insert_field(self) -> None:
        field = self.insert_field
        if field is not None and shiboken6.isValid(field) and field.hasFocus():
            self.sequence_view.setFocus()
        self.insert_field = None
        self.selection_bar.set_suppressed(False)
        # Only the hint goes; a tab switch has already written the new file's line.
        if self.statusBar().currentMessage() == self._field_hint:
            self.statusBar().showMessage(self._status_before_field)

    def _insert_target(self) -> tuple:
        """What typed bases go into: the file, record index and record shown."""
        return self.open_files.current, self.current_index, self.current_record

    def _discard_field_if_moved(self) -> None:
        field = self.insert_field
        moved = self._insert_target() != self._field_target
        if field is not None and shiboken6.isValid(field) and moved:
            field.discard()

    def _new_feature(self) -> None:
        record = self.current_record
        if record is None:
            return
        location = self.selection.location
        if location is not None and location.length == 0:
            location = None
        dialog = FeatureDialog(len(record), record.is_circular, location=location, parent=self)
        if dialog.exec() == QDialog.DialogCode.Accepted:
            self.add_feature(dialog.feature())
        dialog.deleteLater()

    def _edit_feature(self, index: int | None) -> None:
        record = self.current_record
        if record is None or index is None:
            return
        dialog = FeatureDialog(
            len(record), record.is_circular, feature=record.features[index], parent=self
        )
        if dialog.exec() == QDialog.DialogCode.Accepted:
            self.update_feature(index, dialog.feature())
        dialog.deleteLater()

    def _delete_selected_feature(self) -> None:
        if self.selection.feature_index is not None:
            self.delete_feature(self.selection.feature_index)

    def _annotate(self) -> None:
        if self.current_record is None:
            return
        problems = self.libraries.problems()
        if problems:
            self._show_messages(tuple(problems))
        dialog = AnnotateDialog(
            self.libraries.searchable(),
            lambda libraries, identity, coverage: self.detect_library_features(
                libraries, min_identity=identity, min_coverage=coverage
            ),
            self,
        )
        if dialog.exec() == QDialog.DialogCode.Accepted:
            self.add_detected_features(dialog.chosen())
        dialog.deleteLater()

    def _add_to_library(self) -> None:
        record = self.current_record
        if record is None or self.document is None:
            return
        indices = []
        entries = []
        skipped = []
        for index, feature in enumerate(record.features):
            if feature.type == "source":
                continue
            try:
                entries.append(entry_from_feature(record, feature, self.document.path.name))
            except LibraryError as exc:
                skipped.append(self.tr("Not offered: {0}").format(exc))
                continue
            indices.append(index)
        if not entries:
            QMessageBox.information(
                self,
                self.tr("Add to Library"),
                self.tr("This sequence has no features that could go into a library."),
            )
            return
        selected = self.selection.feature_index
        preselected = {indices.index(selected)} if selected in indices else None
        dialog = AddToLibraryDialog(
            self.libraries, entries, preselected=preselected, messages=skipped, parent=self
        )
        if dialog.exec() == QDialog.DialogCode.Accepted and dialog.target() is not None:
            chosen = [indices[row] for row in dialog.chosen_rows()]
            try:
                added, duplicates = self.add_features_to_library(chosen, dialog.target())
            except LibraryError as exc:
                self._report(self.tr("Cannot add to library"), exc)
            else:
                message = self.tr("Added {0} entries to the library").format(added)
                if duplicates:
                    message += " " + self.tr("({0} were there already)").format(duplicates)
                self.statusBar().showMessage(message, 10_000)
        dialog.deleteLater()

    def _open_records(self) -> list[tuple[str, SequenceRecord]]:
        """The records of all open files, with the name of their tab, for the alignments."""
        return [
            (name, record)
            for name, file in zip(self.open_files.names(), self.open_files.files, strict=True)
            for record in file.document.records
        ]

    def _show_feature_translation(self) -> None:
        translation = self.feature_translation()
        record = self.current_record
        index = self.selection.feature_index
        if translation is None or record is None:
            return
        name = record.features[index].label if index is not None else self.tr("Selection")
        fasta_name = name if index is not None else f"{record.name}_selection"
        dialog = TranslationDialog(
            name,
            translation,
            self,
            save=lambda: self.save_protein_fasta(fasta_name, record.name, translation.protein),
        )
        dialog.exec()
        dialog.deleteLater()

    def save_protein_fasta(self, name: str, description: str, protein: str) -> Path | None:
        """Ask where, and write the protein as FASTA; ``None`` if that did not happen."""
        file_name = re.sub(r'[\s<>:"/\\|?*]+', "_", name)[:80].strip("_") or "protein"
        # In front of the translation dialog, which is open.
        parent = QApplication.activeModalWidget() or self
        chosen, _ = QFileDialog.getSaveFileName(
            parent,
            self.tr("Save protein as FASTA"),
            str(self._last_directory / f"{file_name}.fasta"),
            self.tr("FASTA (*.fasta *.faa *.fa)"),
        )
        if not chosen:
            return None
        path = Path(chosen)
        if not path.suffix:
            path = path.with_suffix(".fasta")
        try:
            write_text_atomically(path, protein_fasta(name, description, protein))
        except SequenceFileError as exc:
            QMessageBox.critical(parent, self.tr("Cannot save file"), str(exc))
            return None
        self._last_directory = path.parent
        return path

    def _open_find_bar(self) -> None:
        self.find_bar.open_bar()

    def _find_from_bar(self, *, backwards: bool) -> None:
        if not self.find_bar.pattern.strip():
            self.find_bar.open_bar()
            return
        if self.find_bar.mode == FEATURE_MODE:
            self.find_feature(self.find_bar.pattern, backwards=backwards)
            return
        try:
            self.find(
                self.find_bar.pattern,
                max_mismatches=self.find_bar.max_mismatches,
                both_strands=self.find_bar.both_strands,
                backwards=backwards,
            )
        except ValueError:
            self.find_bar.set_status(self.tr("Not a sequence. Search feature names instead?"))

    # ------------------------------------------------------------------ files, dialogs

    def may_discard_changes(self) -> bool:
        """Ask what to do with unsaved changes of the current file. Returns False if the
        user cancels."""
        document = self.document
        if document is None or not document.is_modified:
            return True
        buttons = QMessageBox.StandardButton
        answer = QMessageBox.question(
            self,
            APP_NAME,
            self.tr("{0} has unsaved changes. Save them?").format(document.path.name),
            buttons.Save | buttons.Discard | buttons.Cancel,
            buttons.Save,
        )
        if answer == buttons.Cancel:
            return False
        if answer == buttons.Save:
            return self._save()
        return True

    def dragEnterEvent(self, event: QDragEnterEvent) -> None:
        if dropped_files(event.mimeData()):
            event.acceptProposedAction()

    def dropEvent(self, event: QDropEvent) -> None:
        """Open each file dropped onto the window in a tab of its own."""
        paths = dropped_files(event.mimeData())
        if not paths:
            return
        event.acceptProposedAction()
        for path in paths:
            self.open_path(path)

    def may_discard_all_changes(self) -> bool:
        """Ask about every file with unsaved changes, showing each in turn. Returns
        False if the user cancels."""
        for file in self.open_files.unsaved():
            self.show_file(file)
            if not self.may_discard_changes():
                return False
        return True

    def show_where_it_was(self) -> None:
        """Show the window where it was last closed; the first time maximized on a wide
        screen, which would otherwise start in the laptop arrangement."""
        geometry = window_geometry()
        if geometry is not None:
            self.restoreGeometry(geometry)
            self.show()
        elif self.screen().availableGeometry().width() >= MAXIMIZE_FROM:
            self.showMaximized()
        else:
            self.show()

    def closeEvent(self, event: QCloseEvent) -> None:
        if self.may_discard_all_changes() and all(map(self._may_drop_task, self.task_tabs)):
            for tab in self.task_tabs:
                tab.close()  # stops what still runs in it, such as MAFFT or a fold
            save_window_geometry(self.saveGeometry())
            event.accept()
            self._run_pending_setup()
        else:
            event.ignore()

    def _choose_and_open(self) -> None:
        names, _ = QFileDialog.getOpenFileNames(
            self, self.tr("Open sequence files"), str(self._last_directory), self._open_filter()
        )
        for name in names:
            self.open_path(Path(name))

    def _save(self) -> bool:
        """Save in place if the format can be written, otherwise ask for a file."""
        if self.document is None:
            return False
        if not self.document.format.can_write:
            return self._choose_and_save()
        try:
            self.save()
        except SequenceFileError as exc:
            QMessageBox.critical(self, self.tr("Cannot save file"), str(exc))
            return False
        return True

    def _choose_and_save(self) -> bool:
        if self.document is None:
            return False
        formats = writable_formats()
        filters = [_filter(fmt) for fmt in formats]
        suggestion = self._last_directory / (self.document.path.stem + formats[0].extensions[0])
        name, chosen = QFileDialog.getSaveFileName(
            self, self.tr("Save as"), str(suggestion), ";;".join(filters), filters[0]
        )
        if not name:
            return False
        file_format = formats[filters.index(chosen)] if chosen in filters else formats[0]
        path = Path(name)
        if not path.suffix:
            path = path.with_suffix(file_format.extensions[0])
        try:
            self.save_as(path, file_format)
        except SequenceFileError as exc:
            QMessageBox.critical(self, self.tr("Cannot save file"), str(exc))
            return False
        return True

    def open_new_file(self, record: SequenceRecord, parent: QWidget | None = None) -> bool:
        """Ask where to keep a record that no file holds yet, write it as GenBank and show
        it in a tab of its own. ``False`` if the question was cancelled or it failed."""
        name = "_".join(record.name.split()) or "construct"
        suggestion = self._last_directory / f"{name}{FileFormat.GENBANK.extensions[0]}"
        chosen, _ = QFileDialog.getSaveFileName(
            parent or self, self.tr("Save as"), str(suggestion), _filter(FileFormat.GENBANK)
        )
        if not chosen:
            return False
        path = Path(chosen)
        if not path.suffix:
            path = path.with_suffix(FileFormat.GENBANK.extensions[0])
        try:
            # Reading it back shows the file that is on disk; a file already open would
            # keep its tab and its unsaved changes under a file that was just replaced.
            if self.open_files.find(path) is not None:
                raise SequenceFileError(
                    self.tr(
                        "{0} is open in another tab. Close it there first, then save again."
                    ).format(path.name)
                )
            result = write_file([record], path, FileFormat.GENBANK)
            self.load_file(path)
        except SequenceFileError as exc:
            QMessageBox.critical(parent or self, self.tr("Cannot save file"), message_text(exc))
            return False
        self._show_messages(result.warnings)
        return True

    def _choose_and_export_map(self) -> None:
        record = self.current_record
        if record is None:
            return
        filters = {
            self.tr("PNG image (*.png)"): ".png",
            self.tr("SVG drawing (*.svg)"): ".svg",
            self.tr("PDF document (*.pdf)"): ".pdf",
        }
        suggestion = self._last_directory / f"{'_'.join(record.name.split()) or 'map'}.png"
        name, chosen = QFileDialog.getSaveFileName(
            self, self.tr("Export map"), str(suggestion), ";;".join(filters)
        )
        if not name:
            return
        path = Path(name)
        if path.suffix.lower() not in filters.values():
            path = path.with_name(path.name + filters.get(chosen, ".png"))
        try:
            self.map_view.export(path)
        except OSError as exc:
            QMessageBox.critical(self, self.tr("Cannot export map"), str(exc))
            return
        self._last_directory = path.parent
        self.statusBar().showMessage(self.tr("Exported {0}").format(str(path)), 10_000)

    def _print_shown(self) -> None:
        """Ctrl+P: the map of a file tab, or what a task tab shows."""
        if self._shown_task is not None:
            self._shown_task.print_contents()
        else:
            self._choose_and_print()

    def _choose_and_print(self) -> None:
        if self.current_record is not None:
            self._ask_and_print(self, self.print_map)

    def _choose_and_print_sequence(self) -> None:
        if self.current_record is not None:
            self._ask_and_print(self, self.print_sequence)

    def _ask_and_print(self, parent: QWidget, print_on: Callable[[QPrinter], object]) -> None:
        """Ask for a printer, then print on it; a failure is shown, not raised."""
        printer = ask_printer(parent)
        if printer is None:
            return
        try:
            print_on(printer)
        except OSError as exc:
            QMessageBox.critical(parent, self.tr("Cannot print"), str(exc))

    def _open_filter(self) -> str:
        formats = readable_formats()
        patterns = " ".join(f"*{ext}" for fmt in formats for ext in fmt.extensions)
        return ";;".join(
            [
                self.tr("Sequence files ({0})").format(
                    f"{patterns} *{CLONE_MANAGER_ALIGNMENT_SUFFIX}"
                ),
                *(_filter(fmt) for fmt in formats),
                self.tr("Clone Manager alignment (*{0})").format(CLONE_MANAGER_ALIGNMENT_SUFFIX),
                self.tr("All files (*)"),
            ]
        )

    def _show_about(self) -> None:
        QMessageBox.about(
            self,
            self.tr("About {0}").format(APP_NAME),
            self.tr(
                "{0}, version {1}\n\n"
                "Built with Python, Qt for Python (PySide6, LGPL) and Biopython.\n\n"
                "Restriction enzymes from REBASE ({2}):\n{3}\n\n"
                "Digest markers computed from NCBI GenBank records; bands of the DNA "
                "ladders of New England Biolabs from www.neb.com.\n\n"
                "The licence of {0} (GPL) does not cover the data of REBASE, New England "
                "Biolabs and Promega. Ask them before you use these data commercially.\n\n"
                "Protein sequences from UniProtKB/Swiss-Prot, The UniProt Consortium (CC BY 4.0)."
            ).format(
                APP_NAME,
                __version__,
                rebase_enzymes().source,
                rebase_enzymes().citation,
            )
            + (
                f"\n\n{STRUCTURE_CREDIT}. "
                + self.tr("A program of its own, which may be passed on only free of charge.")
                if structure_is_available()
                else ""
            ),
        )


# A long name of a user's set stops here.
_MAX_SET_CHOOSER_WIDTH = 240


def dropped_files(mime_data: QMimeData) -> list[Path]:
    """The local files dragged onto the window; folders and web addresses are left out."""
    urls = mime_data.urls() if mime_data.hasUrls() else []
    paths = [Path(url.toLocalFile()) for url in urls if url.isLocalFile()]
    return [path for path in paths if path.is_file()]


def _filter(file_format: FileFormat) -> str:
    patterns = " ".join(f"*{ext}" for ext in file_format.extensions)
    return f"{file_format.label} ({patterns})"
