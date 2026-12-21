"""The multiple alignment tab: its geometry, the sequences it offers, what happens
without MAFFT, and, where MAFFT is installed, a run with its result, selection and export.
Also the records of other tabs as sources of the pairwise alignment."""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest
from Bio import AlignIO
from PySide6.QtCore import QMimeData, QPoint, QPointF, Qt, QUrl
from PySide6.QtGui import QDropEvent
from PySide6.QtPrintSupport import QPrinter
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QMessageBox

from core.align import AlignSource, MafftMethod, SequenceKind
from core.io import AlignmentFormat, SequenceFileError, read_alignment, write_alignment
from core.model import Location, reverse_complement
from gui.commands import SEPARATOR
from gui.main_window import MainWindow
from gui.multiple_layout import Block, MultipleLayout, MultipleMetrics
from gui.tabs.multiple import MultipleTab
from tests.conftest import REFERENCE_DIR, REFERENCE_SEQUENCE, keys_taken_twice

needs_mafft = pytest.mark.skipif(shutil.which("mafft") is None, reason="MAFFT is not installed")
METRICS = MultipleMetrics(base_width=10.0, line_height=14.0)


# ---------------------------------------------------------------------- geometry


def test_rows_stack_under_the_ruler() -> None:
    layout = MultipleLayout(120, 3, METRICS)
    assert layout.ticks(0, 119) == [9, 19, 29, 39, 49, 59, 69, 79, 89, 99, 109, 119]
    assert layout.ticks(15, 33) == [19, 29]
    assert layout.row_at_y(1) is None  # the ruler
    for row in range(3):
        assert layout.row_at_y(layout.sequence_top(row) + 1) == row
    assert layout.row_at_y(layout.consensus_top + 1) == -1
    assert layout.consensus_top > layout.sequence_top(2)
    assert layout.height > layout.conservation_top
    assert list(layout.rows_between(0, layout.sequence_top(1) + 1)) == [0, 1]
    assert layout.width == 1200


# ---------------------------------------------------------------------- sequences


def test_the_records_of_other_tabs_are_offered(window: MainWindow, qapp) -> None:
    window.load_file(REFERENCE_DIR / "pUC19_M77789.2.gb")
    window.load_file(REFERENCE_DIR / "synthetic_circular.gb")
    qapp.processEvents()
    pairwise = window.show_pairwise_alignment()
    labels = [
        c.label
        for c in pairwise.session.candidates(window.current_record, None, window._open_records())
    ]
    assert any("SYNPUC19V" in label and "pUC19_M77789.2.gb" in label for label in labels)
    pairwise.refresh_candidates()
    assert any(c.key.startswith("open:") for c in pairwise._candidates)

    multiple = window.show_multiple_alignment()
    names = [c.source.name for c in multiple.candidates()]
    assert "SYNPUC19V" in names


def test_without_mafft_the_tab_says_so(window: MainWindow, tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setenv("PATH", str(tmp_path))
    monkeypatch.setattr("core.align.multiple.HOMEBREW_PATH", str(tmp_path))
    multiple = window.show_multiple_alignment()
    multiple.session.set_program_path(str(tmp_path / "missing"))
    multiple.add_text(">a\nACGTACGTAC\n>b\nACGTTACGTAC\n")
    assert len(multiple.session.sources) == 2
    assert not multiple.align()
    assert "MAFFT was not found" in multiple.session.problem
    assert "not found" in multiple.program_label.text()
    assert multiple.result is None
    assert not window.multiple_export_action.isEnabled()


def test_fewer_than_two_sequences_are_refused(window: MainWindow) -> None:
    multiple = window.show_multiple_alignment()
    multiple.add_sources([AlignSource("only", "ACGT", SequenceKind.DNA)])
    assert not multiple.align()
    assert "at least two" in multiple.session.problem
    multiple.remove()
    assert multiple.session.sources == ()


def test_proteins_switch_the_kind(window: MainWindow) -> None:
    multiple = window.show_multiple_alignment()
    multiple.add_text(">p1\nMKVLAAGIW\n>p2\nMKVLAGIW\n")
    assert multiple.kind_box.currentData() is SequenceKind.PROTEIN


# ---------------------------------------------------------------------- with MAFFT


@pytest.fixture
def aligned(window: MainWindow, qapp):
    window.load_file(REFERENCE_DIR / "synthetic_circular.gb")
    qapp.processEvents()
    record = window.current_record
    multiple = window.show_multiple_alignment()
    multiple.session.set_program_path("")
    candidates = multiple.candidates()
    multiple.add_sources([candidates[0].source])
    deleted = REFERENCE_SEQUENCE[:50] + REFERENCE_SEQUENCE[56:]
    changed = REFERENCE_SEQUENCE[:80] + "A" + REFERENCE_SEQUENCE[81:]
    multiple.add_text(f">deleted\n{deleted}\n>changed\n{changed}\n")
    multiple.origins_box.setChecked(False)
    assert multiple.align()
    assert multiple.session.wait(60000)
    qapp.processEvents()
    assert multiple.result is not None, multiple.session.problem
    assert record is multiple.source_record()
    return window, multiple


@needs_mafft
def test_mafft_aligns_and_the_tab_shows_it(aligned, qapp) -> None:
    _, multiple = aligned
    result = multiple.result
    assert result.rows[0] == REFERENCE_SEQUENCE
    assert result.rows[1].count("-") == 6
    assert multiple.identity_table.rowCount() == 3
    assert multiple.identity_table.item(0, 0).text().replace(",", ".") == "100.0"
    assert REFERENCE_SEQUENCE[80] != "A"
    assert result.differs_from_consensus(2)[80]
    assert not multiple.view.viewport().grab().isNull()


@needs_mafft
def test_a_click_selects_the_base_in_the_record(aligned) -> None:
    window, multiple = aligned
    multiple.view.residue_clicked.emit(0, 10)
    assert multiple.selection.location == Location.simple(10, 11)
    # A row from pasted text selects the base of the record in the same column.
    multiple.view.residue_clicked.emit(2, 80)
    assert multiple.selection.location == Location.simple(80, 81)
    # The file's tab shows it when it comes back.
    window.show_source(multiple)
    assert window.selection.location == Location.simple(80, 81)


@needs_mafft
@pytest.mark.parametrize("suffix", [".fasta", ".aln", ".am4", ".png", ".svg", ".pdf"])
def test_the_alignment_exports(aligned, tmp_path: Path, suffix: str) -> None:
    _, multiple = aligned
    target = tmp_path / f"msa{suffix}"
    multiple.export_to(target)
    assert target.stat().st_size > 300
    if suffix in (".fasta", ".aln"):
        read = AlignIO.read(target, "fasta" if suffix == ".fasta" else "clustal")
        assert [str(r.seq) for r in read] == list(multiple.result.rows)
    if suffix == ".am4":
        assert [letters for _, letters in read_alignment(target).rows] == list(multiple.result.rows)
    with pytest.raises(ValueError):
        multiple.export_to(tmp_path / "msa.bmp")


@needs_mafft
def test_a_run_can_be_cancelled(window: MainWindow, qapp) -> None:
    multiple = window.show_multiple_alignment()
    multiple.session.set_program_path("")
    multiple.add_text(">a\nACGTACGTACGTAC\n>b\nACGTACGTTACGTAC\n")
    assert multiple.align()
    multiple.session.cancel()
    assert not multiple.session.running
    assert "cancelled" in multiple.session.problem
    assert multiple.align_button.text() == "Align"


def test_the_action_is_in_the_alignment_menu(window: MainWindow) -> None:
    menus = {action.text(): action.menu() for action in window.menuBar().actions()}
    assert window.multiple_action in menus["&Alignment"].actions()
    assert window.show_multiple_alignment() is window.show_multiple_alignment()


# ---------------------------------------------------------------------- files and editing

ROWS = (("one", "ACGT--ACGTAC"), ("two", "ACGTTTACG-AC"), ("three", "AC--TTACGTAC"))


@pytest.fixture
def opened(window: MainWindow, tmp_path: Path, qapp):
    path = tmp_path / "opened.aln"
    write_alignment(path, ROWS, AlignmentFormat.CLUSTAL)
    multiple = window.show_multiple_alignment()
    multiple.open_alignment(path)
    qapp.processEvents()
    return multiple


def _cell(multiple, row: int, column: int) -> QPoint:
    layout = multiple.view.layout_
    return QPointF(
        layout.metrics.gutter + layout.x(column) + layout.metrics.base_width / 2,
        layout.sequence_top(row) + layout.row_height / 2,
    ).toPoint()


def _press(multiple, key, modifier=Qt.KeyboardModifier.NoModifier) -> None:
    QTest.keyClick(multiple.view, key, modifier)


def _rows(multiple) -> tuple[str, ...]:
    return multiple.result.rows


def test_a_block_knows_its_corners() -> None:
    block = Block.spanning((2, 7), (0, 3))
    assert (block.first_row, block.last_row, block.start, block.end) == (0, 3, 3, 8)
    assert block.contains(2, 7)
    assert not block.contains(3, 7)
    assert block.moved(columns=2).within(2, 8) == Block(0, 2, 5, 8)
    assert block.within(3, 3) is None


def test_an_alignment_opens_with_its_gaps(opened) -> None:
    assert _rows(opened) == tuple(letters for _, letters in ROWS)
    assert [s.sequence for s in opened.session.sources] == [
        letters.replace("-", "") for _, letters in ROWS
    ]
    assert opened.kind_box.currentData() is SequenceKind.DNA
    assert opened.identity_table.rowCount() == 3
    assert not opened.session.has_unsaved_edits
    assert not opened.undo_action.isEnabled()


def test_a_file_that_is_no_alignment_leaves_the_one_shown(opened, tmp_path: Path) -> None:
    path = tmp_path / "bad.fasta"
    path.write_text(">a\nACGT\n>b\nAC\n", encoding="utf-8")
    with pytest.raises(SequenceFileError, match="not equally long"):
        opened.open_alignment(path)
    assert opened.result.names == ("one", "two", "three")


def test_dragging_selects_a_block_and_a_click_one_cell(opened) -> None:
    viewport = opened.view.viewport()
    QTest.mousePress(viewport, Qt.MouseButton.LeftButton, pos=_cell(opened, 0, 2))
    QTest.mouseMove(viewport, _cell(opened, 1, 5))
    QTest.mouseRelease(viewport, Qt.MouseButton.LeftButton, pos=_cell(opened, 1, 5))
    assert opened.view.block == Block(0, 2, 2, 6)
    QTest.mouseClick(
        viewport,
        Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.ShiftModifier,
        _cell(opened, 2, 3),
    )
    assert opened.view.block == Block(0, 3, 2, 4)
    QTest.mouseClick(viewport, Qt.MouseButton.LeftButton, pos=_cell(opened, 1, 4))
    assert opened.view.block == Block(1, 2, 4, 5)
    # The name selects the row, the ruler the column.
    QTest.mouseClick(viewport, Qt.MouseButton.LeftButton, pos=QPoint(10, _cell(opened, 1, 0).y()))
    assert opened.view.block == Block(1, 2, 0, 12)
    QTest.mouseClick(viewport, Qt.MouseButton.LeftButton, pos=QPoint(_cell(opened, 0, 5).x(), 3))
    assert opened.view.block == Block(0, 3, 5, 6)


def test_the_keys_edit_and_every_step_can_be_undone(opened) -> None:
    before = _rows(opened)
    opened.view.select_block(Block(0, 1, 6, 8))
    _press(opened, Qt.Key.Key_Left, Qt.KeyboardModifier.AltModifier)
    assert _rows(opened)[0] == "ACGT-AC-GTAC"
    assert opened.view.block == Block(0, 1, 5, 7)
    _press(opened, Qt.Key.Key_Space)
    assert _rows(opened)[0] == "ACGT---AC-GTAC"
    assert opened.view.block == Block(0, 1, 7, 9)
    assert _rows(opened)[1] == before[1] + "--"
    _press(opened, Qt.Key.Key_Backspace)
    assert _rows(opened)[0] == "ACGT--AC-GTAC"
    opened.view.select_block(Block(0, 1, 4, 6))
    _press(opened, Qt.Key.Key_Delete)
    assert _rows(opened)[0] == "ACGTAC-GTAC" + "-"
    assert opened.session.has_unsaved_edits
    assert "not exported" in opened.notes_label.text()
    for _ in range(4):
        opened.undo_action.trigger()
    assert _rows(opened) == before
    assert not opened.session.has_unsaved_edits
    assert not opened.undo_action.isEnabled()
    opened.redo_action.trigger()
    assert _rows(opened)[0] == "ACGT-AC-GTAC"


def test_residues_are_not_removed_and_the_window_says_why(opened) -> None:
    before = _rows(opened)
    opened.view.select_block(Block(0, 2, 4, 6))
    _press(opened, Qt.Key.Key_Delete)
    assert _rows(opened) == before
    assert "only gaps" in opened.notes_label.text()
    assert not opened.undo_action.isEnabled()
    opened.view.select_block(Block(0, 1, 4, 5))
    assert "only gaps" not in opened.notes_label.text()


def test_ctrl_dragging_slides_as_far_as_the_gaps_go(opened) -> None:
    viewport = opened.view.viewport()
    control = Qt.KeyboardModifier.ControlModifier
    opened.view.select_block(Block(0, 1, 6, 8))
    QTest.mousePress(viewport, Qt.MouseButton.LeftButton, control, _cell(opened, 0, 7))
    QTest.mouseMove(viewport, _cell(opened, 0, 2))
    QTest.mouseRelease(viewport, Qt.MouseButton.LeftButton, control, _cell(opened, 0, 2))
    assert _rows(opened)[0] == "ACGTAC--GTAC"
    assert opened.view.block == Block(0, 1, 4, 6)


def test_rows_move_and_are_removed_with_what_belongs_to_them(opened) -> None:
    opened.view.select_block(Block(2, 3, 0, 12))
    _press(opened, Qt.Key.Key_Up, Qt.KeyboardModifier.AltModifier)
    assert opened.result.names == ("one", "three", "two")
    assert opened.view.block == Block(1, 2, 0, 12)
    assert opened.remove_rows()
    assert opened.result.names == ("one", "two")
    assert not opened.remove_rows()
    assert "at least 2" in opened.notes_label.text()
    # The sequences to align are not touched.
    assert len(opened.session.sources) == 3


def test_empty_columns_go_on_request(opened) -> None:
    assert not opened.empty_columns_action.isEnabled()
    opened.view.select_block(Block(0, 3, 3, 4))
    assert opened.insert_gaps()
    assert opened.empty_columns_action.isEnabled()
    assert opened.remove_empty_columns()
    assert _rows(opened) == tuple(letters for _, letters in ROWS)


def test_exporting_and_opening_keeps_the_edit(opened, tmp_path: Path) -> None:
    opened.view.select_block(Block(0, 1, 6, 8))
    assert opened.slide_selection(-2)
    edited = _rows(opened)
    opened.export_to(tmp_path / "edited.fasta")
    assert not opened.session.has_unsaved_edits
    assert opened.may_close()
    opened.open_alignment(tmp_path / "edited.fasta")
    assert _rows(opened) == edited
    # A picture is not the alignment.
    opened.view.select_block(Block(0, 1, 4, 5))
    assert opened.insert_gaps()
    opened.export_to(tmp_path / "edited.png")
    assert opened.session.has_unsaved_edits


def test_opening_a_file_can_be_undone(opened, tmp_path: Path) -> None:
    opened.view.select_block(Block(0, 1, 6, 8))
    opened.slide_selection(-1)
    edited = _rows(opened)
    path = tmp_path / "proteins.fasta"
    path.write_text(">p\nMK-VL\n>q\nMKLVL\n", encoding="utf-8")
    opened.open_alignment(path)
    assert opened.kind_box.currentData() is SequenceKind.PROTEIN
    opened.add_text(">r\nMKLVLW\n")
    opened.undo_action.trigger()
    assert _rows(opened) == edited
    assert opened.session.has_unsaved_edits
    assert [s.name for s in opened.session.sources] == ["one", "two", "three", "r"]
    opened.redo_action.trigger()
    assert opened.result.names == ("p", "q")
    assert not opened.session.has_unsaved_edits


def test_a_failed_run_leaves_the_edited_alignment(opened, tmp_path: Path, monkeypatch) -> None:
    opened.view.select_block(Block(0, 1, 6, 8))
    opened.slide_selection(-1)
    edited = _rows(opened)
    monkeypatch.setenv("PATH", str(tmp_path))
    monkeypatch.setattr("core.align.multiple.HOMEBREW_PATH", str(tmp_path))
    opened.session.set_program_path(str(tmp_path / "missing"))
    assert not opened.align()
    assert _rows(opened) == edited
    assert "MAFFT was not found" in opened.notes_label.text()


@pytest.mark.parametrize(
    ("button", "closes"),
    [(QMessageBox.StandardButton.Discard, True), (QMessageBox.StandardButton.Cancel, False)],
)
def test_closing_asks_about_an_edited_alignment(
    window: MainWindow, opened, monkeypatch, button, closes: bool
) -> None:
    asked = []
    monkeypatch.setattr(QMessageBox, "question", lambda *a: asked.append(a) or button)
    assert opened.ask_to_close()
    assert not asked
    opened.view.select_block(Block(0, 1, 6, 8))
    opened.slide_selection(-1)
    # Closing the tab and closing Klados ask the same.
    assert opened.ask_to_close() is closes
    assert len(asked) == 1


def test_a_dropped_clustal_file_is_opened_as_an_alignment(window: MainWindow, tmp_path) -> None:
    path = tmp_path / "dropped.aln"
    write_alignment(path, ROWS, AlignmentFormat.CLUSTAL)
    multiple = window.show_multiple_alignment()
    mime = QMimeData()
    mime.setUrls([QUrl.fromLocalFile(str(path))])
    event = QDropEvent(
        QPointF(5, 5),
        Qt.DropAction.CopyAction,
        mime,
        Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.NoModifier,
    )
    multiple.dropEvent(event)
    assert multiple.result is not None
    assert len(multiple.session.sources) == 3


@needs_mafft
def test_a_click_still_finds_the_base_after_an_edit(aligned) -> None:
    _, multiple = aligned
    multiple.view.select_block(Block(0, 1, 5, 6))
    assert multiple.insert_gaps()
    multiple.view.residue_clicked.emit(0, 11)
    assert multiple.selection.location == Location.simple(10, 11)
    # A new run takes the place of the edit, and can be undone.
    edited = multiple.result
    multiple.method_box.setCurrentIndex(multiple.method_box.findData(MafftMethod.GLOBAL))
    assert multiple.align()
    assert multiple.session.wait(60000)
    QTest.qWait(50)
    assert multiple.result is not edited
    assert "G-INS-i" in multiple.notes_label.text()
    multiple.undo_action.trigger()
    assert multiple.result is edited


@needs_mafft
def test_a_pasted_sequence_of_the_other_strand_is_turned(window: MainWindow, qapp) -> None:
    multiple = window.show_multiple_alignment()
    multiple.session.set_program_path("")
    part = reverse_complement(REFERENCE_SEQUENCE[20:200])
    multiple.add_text(f">whole\n{REFERENCE_SEQUENCE}\n>part\n{part}\n")
    assert multiple.align()
    assert multiple.session.wait(60000)
    qapp.processEvents()
    assert multiple.result.rows[1].strip("-") == REFERENCE_SEQUENCE[20:200]
    assert "other strand" in multiple.notes_label.text()


def test_main_window_opens_a_clone_manager_alignment(window, tmp_path: Path) -> None:
    from test_alignment_files import ROWS, clone_manager_alignment

    path = tmp_path / "Alignment.am4"
    path.write_bytes(clone_manager_alignment(ROWS))
    assert window.open_path(path)
    shown = window._shown_task
    assert isinstance(shown, MultipleTab)
    assert shown.result.names == tuple(name for name, _ in ROWS)
    assert window.open_files.current is None


# ---------------------------------------------------------------------- the tab in the window


def test_the_tab_follows_the_file_it_is_opened_from(window: MainWindow, qapp) -> None:
    window.load_file(REFERENCE_DIR / "pUC19_M77789.2.gb")
    first = window.current_file
    window.load_file(REFERENCE_DIR / "synthetic_circular.gb")
    qapp.processEvents()
    multiple = window.show_multiple_alignment()
    assert multiple.title().endswith("synthetic_circular")
    window.show_file(first)
    assert window.show_multiple_alignment() is multiple
    assert multiple.source is first
    assert multiple.title().endswith("pUC19_M77789.2")
    assert multiple.candidates()[0].source.name == "SYNPUC19V"
    # Shown from the start page, it keeps its file.
    window.show_start_page()
    assert window.show_multiple_alignment().source is first
    # Its file closed, it says so until another file calls it up.
    assert window.close_file(first)
    assert multiple.notice.isVisibleTo(multiple)
    second = window.open_files.files[0]
    window.show_file(second)
    window.show_multiple_alignment()
    assert multiple.source is second and not multiple.notice.isVisibleTo(multiple)


def test_the_commands_act_on_the_tab_in_front(loaded: MainWindow, tmp_path: Path) -> None:
    window = loaded
    entries = {entry.action: entry for entry in window.commands.entries()}
    export = entries[window.multiple_export_action]
    assert export.path == f"Multiple Alignment{SEPARATOR}Export Alignment"
    assert entries[window.multiple_open_action].reason
    multiple = window.show_multiple_alignment()
    assert window.multiple_open_action.isEnabled()
    assert not window.multiple_export_action.isEnabled()
    path = tmp_path / "opened.aln"
    write_alignment(path, ROWS, AlignmentFormat.CLUSTAL)
    multiple.open_alignment(path)
    assert window.multiple_export_action.isEnabled()
    assert window.print_action.isEnabled()
    window.show_source(multiple)
    assert not window.multiple_export_action.isEnabled()


def test_no_key_is_taken_twice(opened) -> None:
    opened.view.select_block(Block(0, 1, 6, 8))
    assert opened.slide_selection(-1)
    assert opened.undo_action.isEnabled()
    assert not keys_taken_twice(opened.main_window, opened)


def test_what_is_in_view_prints(opened, tmp_path: Path) -> None:
    printer = QPrinter()
    printer.setOutputFormat(QPrinter.OutputFormat.PdfFormat)
    printer.setOutputFileName(str(tmp_path / "printed.pdf"))
    opened.view.print_to(printer)
    assert (tmp_path / "printed.pdf").stat().st_size > 300


@needs_mafft
def test_closing_the_tab_stops_mafft(window: MainWindow) -> None:
    multiple = window.show_multiple_alignment()
    multiple.session.set_program_path("")
    multiple.add_text(">a\nACGTACGTACGTAC\n>b\nACGTACGTTACGTAC\n")
    assert multiple.align()
    assert window.close_task(multiple)
    assert not multiple.session.running
