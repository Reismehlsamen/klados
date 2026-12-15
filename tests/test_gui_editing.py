"""Editing, undo, saving, searching, translation and printing in the main window."""

from __future__ import annotations

import datetime
import re
import shutil
from pathlib import Path

import pytest
from PySide6.QtCore import QCoreApplication, QEvent, Qt
from PySide6.QtGui import QKeyEvent
from PySide6.QtPrintSupport import QPrinter
from PySide6.QtWidgets import QApplication, QDialog, QFileDialog, QMessageBox, QWidget

from core.analysis import FRAMES
from core.analysis.translation import translate_feature
from core.io import FileFormat, read_file
from core.model import Feature, Location, Qualifier, Segment, SequenceRecord, Strand
from gui import main_window as main_window_module
from gui.dialogs import FeatureDialog
from gui.find_bar import FEATURE_MODE, SEQUENCE_MODE
from gui.main_window import OWN_FRAMES, MainWindow
from gui.selection import Selection
from gui.sequence_view import SequenceView
from gui.translation_dialog import TranslationDialog

# Rows of the feature table for tests/reference/synthetic_circular.gb
FORWARD_BLOCK, REV_A, SPANS_ORIGIN = 2, 3, 4
MIXED_STRANDS = 9


def _location_of(window: MainWindow, label: str) -> str:
    record = window.current_record
    assert record is not None
    (feature,) = [f for f in record.features if f.label == label]
    return feature.location.to_insdc()


def _press(widget, key: Qt.Key, text: str = "", modifiers=Qt.KeyboardModifier.NoModifier) -> None:
    QApplication.sendEvent(widget, QKeyEvent(QEvent.Type.KeyPress, key, modifiers, text))


@pytest.fixture
def editable(window: MainWindow, reference_dir: Path, tmp_path: Path, qapp) -> MainWindow:
    """The reference construct, opened from a copy that tests may overwrite."""
    copy = tmp_path / "construct.gb"
    shutil.copyfile(reference_dir / "synthetic_circular.gb", copy)
    window.load_file(copy)
    qapp.processEvents()
    return window


@pytest.fixture
def holder(qapp):
    """A parent for dialogs, as they have in the program.

    Dialogs without a parent would be destroyed by Python the moment a test ends, which
    crashes Qt at exit on macOS; with a parent Qt disposes of them itself.
    """
    widget = QWidget()
    yield widget
    widget.deleteLater()
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)


# --------------------------------------------------------------------------- bases


def test_insert_at_the_cursor_and_undo(loaded: MainWindow, reference_sequence: str) -> None:
    window = loaded
    stack = window.document.undo_stack
    assert not window.undo_action.isEnabled()

    window.selection.select_range(45, 45)
    window.insert_bases("ggg")

    record = window.current_record
    assert record.sequence == reference_sequence[:45] + "GGG" + reference_sequence[45:]
    assert window.header.details_label.text().startswith("123 bp")
    assert _location_of(window, "revA") == "complement(54..83)"
    assert window.feature_model.data(window.feature_model.index(REV_A, 2)) == "complement(54..83)"
    assert window.map_view.record is record
    assert window.sequence_view.record is record
    # the new bases are selected, and the window shows that there are unsaved changes
    assert window.selection.location == Location.simple(45, 48)
    assert window.isWindowModified()
    assert window.undo_action.isEnabled()
    assert window.undo_action.text() == "&Undo Insert 3 bp"

    window.undo_action.trigger()
    assert window.current_record.sequence == reference_sequence
    assert _location_of(window, "revA") == "complement(51..80)"
    assert not window.isWindowModified()
    assert window.selection.location is None
    assert not window.undo_action.isEnabled()
    assert window.redo_action.text() == "&Redo Insert 3 bp"

    window.redo_action.trigger()
    assert len(window.current_record) == 123
    assert window.isWindowModified()
    assert stack.count() == 1


def test_replace_the_selected_bases(loaded: MainWindow) -> None:
    loaded.selection.select_range(20, 30)
    loaded.insert_bases("NNNN")
    assert _location_of(loaded, "forward block") == "11..34"
    assert loaded.selected_sequence() == "NNNN"
    assert loaded.undo_action.text() == "&Undo Replace 10 bp"


def test_insert_needs_a_place(loaded: MainWindow) -> None:
    with pytest.raises(ValueError, match="Click into the sequence first"):
        loaded.insert_bases("ACGT")
    # a selection with several parts has no single place to put bases
    loaded.feature_view.selectRow(SPANS_ORIGIN)
    assert loaded.edit_range() is None
    assert not loaded.paste_action.isEnabled()
    with pytest.raises(ValueError, match="Click into the sequence first"):
        loaded.insert_bases("ACGT")

    loaded.selection.select_range(5, 5)
    assert loaded.paste_action.isEnabled()
    with pytest.raises(ValueError, match="unexpected symbols"):
        loaded.insert_bases("not a sequence")
    assert not loaded.isWindowModified()
    loaded.insert_bases("  ")  # nothing to insert
    assert not loaded.isWindowModified()


def test_delete_the_selection(loaded: MainWindow, reference_sequence: str) -> None:
    loaded.selection.select_range(20, 30)
    loaded.delete_action.trigger()
    assert loaded.current_record.sequence == reference_sequence[:20] + reference_sequence[30:]
    assert _location_of(loaded, "forward block") == "11..30"
    # the cursor stays where the bases were
    assert loaded.selection.location == Location.simple(20, 20)
    assert loaded.undo_action.text() == "&Undo Delete 10 bp"


def test_delete_a_feature_across_the_origin_with_its_bases(
    loaded: MainWindow, reference_sequence: str
) -> None:
    loaded.feature_view.selectRow(SPANS_ORIGIN)
    loaded.delete_selection()
    record = loaded.current_record
    assert record.sequence == reference_sequence[10:110]
    assert "spans origin" not in [feature.label for feature in record.features]
    assert _location_of(loaded, "forward block") == "1..30"
    assert loaded.selection.location == Location.simple(0, 0)

    loaded.undo_action.trigger()
    assert loaded.current_record.sequence == reference_sequence
    assert loaded.feature_model.rowCount() == 11


def test_delete_single_bases_at_the_cursor(loaded: MainWindow, reference_sequence: str) -> None:
    loaded.selection.select_range(10, 10)
    loaded.delete_at_cursor(forward=False)  # Backspace: the base in front of the cursor
    assert loaded.current_record.sequence == reference_sequence[:9] + reference_sequence[10:]
    assert loaded.selection.location == Location.simple(9, 9)

    loaded.delete_at_cursor(forward=True)  # Delete: the base behind it
    assert loaded.current_record.sequence == reference_sequence[:9] + reference_sequence[11:]

    # nothing in front of the first base, nothing behind the last
    loaded.selection.select_range(0, 0)
    loaded.delete_at_cursor(forward=False)
    length = len(loaded.current_record)
    loaded.selection.select_range(length, length)
    loaded.delete_at_cursor(forward=True)
    assert len(loaded.current_record) == 118


def test_cut_and_paste(loaded: MainWindow, reference_sequence: str) -> None:
    clipboard = QApplication.clipboard()
    loaded.selection.select_range(10, 40)
    loaded.cut_action.trigger()
    assert clipboard.text() == "TTACGCCAAGCTTGCATGCCTGCAGGTCGA"
    assert len(loaded.current_record) == 90
    assert loaded.selection.location == Location.simple(10, 10)

    loaded.paste_action.trigger()
    assert loaded.current_record.sequence == reference_sequence
    assert loaded.selection.location == Location.simple(10, 40)
    # the bases are back; the annotation that was cut away with them is not
    assert "forward block" not in [f.label for f in loaded.current_record.features]

    clipboard.setText("        1 acgt acgt\n")  # a numbered listing pastes cleanly
    loaded.selection.select_range(0, 0)
    loaded.paste()
    assert loaded.current_record.sequence.startswith("ACGTACGTATGACC")

    clipboard.setText("hello!")
    loaded.selection.select_range(0, 0)
    with pytest.raises(ValueError, match="unexpected symbols"):
        loaded.paste()


# --------------------------------------------------------------------------- keyboard


def test_cursor_keys_move_and_extend(loaded: MainWindow) -> None:
    view = loaded.sequence_view
    row_length = view.bases_per_row
    loaded.selection.select_range(4, 4)

    _press(view, Qt.Key.Key_Right)
    assert loaded.selection.location == Location.simple(5, 5)
    _press(view, Qt.Key.Key_Right, modifiers=Qt.KeyboardModifier.ShiftModifier)
    _press(view, Qt.Key.Key_Right, modifiers=Qt.KeyboardModifier.ShiftModifier)
    assert loaded.selection.location == Location.simple(5, 7)
    _press(view, Qt.Key.Key_Left, modifiers=Qt.KeyboardModifier.ShiftModifier)
    assert loaded.selection.location == Location.simple(5, 6)
    _press(view, Qt.Key.Key_Left)
    assert loaded.selection.location == Location.simple(5, 5)

    _press(view, Qt.Key.Key_Down)
    assert loaded.selection.location == Location.simple(5 + row_length, 5 + row_length)
    _press(view, Qt.Key.Key_Up)
    _press(view, Qt.Key.Key_Up)  # cannot go above the first base
    assert loaded.selection.location == Location.simple(0, 0)
    _press(view, Qt.Key.Key_End, modifiers=Qt.KeyboardModifier.ControlModifier)
    assert loaded.selection.location == Location.simple(120, 120)
    _press(view, Qt.Key.Key_Right)
    assert loaded.selection.location == Location.simple(120, 120)
    _press(view, Qt.Key.Key_Home, modifiers=Qt.KeyboardModifier.ControlModifier)
    assert loaded.selection.location == Location.simple(0, 0)


def test_delete_keys(loaded: MainWindow, reference_sequence: str) -> None:
    view = loaded.sequence_view
    loaded.selection.select_range(20, 30)
    _press(view, Qt.Key.Key_Delete)
    assert loaded.current_record.sequence == reference_sequence[:20] + reference_sequence[30:]
    _press(view, Qt.Key.Key_Backspace)
    assert loaded.current_record.sequence == reference_sequence[:19] + reference_sequence[30:]


def test_typing_reports_the_base_without_changing_anything(qapp) -> None:
    selection = Selection()
    view = SequenceView(selection)
    view.resize(700, 400)
    typed = []
    view.bases_typed.connect(typed.append)
    from core.model import SequenceRecord

    record = SequenceRecord("r", "ACGT" * 10)
    view.set_record(record)
    selection.select_range(3, 3)

    _press(view, Qt.Key.Key_G, "g")
    _press(view, Qt.Key.Key_N, "N", Qt.KeyboardModifier.ShiftModifier)
    _press(view, Qt.Key.Key_X, "x")  # not a nucleotide code
    _press(view, Qt.Key.Key_C, "c", Qt.KeyboardModifier.ControlModifier)  # a shortcut
    assert typed == ["G", "N"]
    assert view.record is record


# --------------------------------------------------------------------------- features


def test_add_edit_and_delete_a_feature(loaded: MainWindow, reference_sequence: str) -> None:
    window = loaded
    new = Feature("CDS", Location.simple(40, 50), (Qualifier("label", "new one"),))
    window.add_feature(new)
    assert window.feature_model.rowCount() == 12
    assert window.selection.feature_index == 11
    assert window.map_view.feature_anchor(11) is not None
    assert window.header.details_label.text().endswith("Features: 12")
    assert window.undo_action.text() == "&Undo Add feature new one"

    renamed = Feature(
        "gene", Location.simple(40, 50, Strand.REVERSE), (Qualifier("label", "renamed"),)
    )
    window.update_feature(11, renamed)
    assert window.current_record.features[11] == renamed
    assert window.feature_model.data(window.feature_model.index(11, 1)) == "renamed"
    assert window.selection.feature_index == 11

    # confirming the dialog without a change is not an edit
    count = window.document.undo_stack.count()
    window.update_feature(11, renamed)
    assert window.document.undo_stack.count() == count

    window.delete_feature(REV_A)
    assert window.feature_model.rowCount() == 11
    assert "revA" not in [feature.label for feature in window.current_record.features]
    # only the annotation is gone
    assert window.current_record.sequence == reference_sequence

    for _ in range(3):
        window.undo_action.trigger()
    assert window.feature_model.rowCount() == 11
    assert not window.isWindowModified()


def test_feature_actions_follow_the_selection(loaded: MainWindow) -> None:
    assert loaded.new_feature_action.isEnabled()
    assert not loaded.edit_feature_action.isEnabled()
    assert not loaded.delete_feature_action.isEnabled()
    loaded.feature_view.selectRow(REV_A)
    assert loaded.edit_feature_action.isEnabled()
    loaded.delete_feature_action.trigger()
    assert loaded.feature_model.rowCount() == 10
    assert not loaded.delete_feature_action.isEnabled()


def test_new_feature_dialog(holder) -> None:
    dialog = FeatureDialog(120, True, location=Location.simple(10, 40), parent=holder)
    assert dialog.location_edit.text() == "11..40"
    assert dialog.forward_button.isChecked()
    assert dialog.type_combo.currentText() == "misc_feature"

    dialog.name_edit.setText("my gene")
    dialog.type_combo.setCurrentText("CDS")
    dialog.accept()
    assert dialog.result() == QDialog.DialogCode.Accepted
    assert dialog.feature() == Feature(
        "CDS", Location.simple(10, 40), (Qualifier("label", "my gene"),)
    )

    reverse = FeatureDialog(120, True, location=Location.simple(10, 40), parent=holder)
    reverse.reverse_button.setChecked(True)
    reverse.location_edit.setText("111..10")  # across the origin
    reverse.accept()
    assert reverse.feature().location.to_insdc() == "complement(join(111..120,1..10))"
    assert reverse.feature().qualifiers == ()


def test_feature_dialog_refuses_what_does_not_fit(holder) -> None:
    dialog = FeatureDialog(120, False, location=Location.simple(10, 40), parent=holder)
    dialog.location_edit.setText("5..200")
    dialog.accept()
    assert dialog.result() != QDialog.DialogCode.Accepted
    assert "lies outside the sequence" in dialog.location_hint.text()
    assert not dialog.error_label.text()
    with pytest.raises(ValueError, match="not accepted"):
        dialog.feature()

    dialog.location_edit.setText("111..10")  # only a circular molecule wraps
    dialog.accept()
    assert "not a valid location" in dialog.location_hint.text()

    dialog.location_edit.setText("11..40")
    dialog.type_combo.setCurrentText("two words")
    dialog.accept()
    assert "feature type" in dialog.error_label.text()

    dialog.type_combo.setCurrentText("gene")
    dialog.accept()
    assert dialog.result() == QDialog.DialogCode.Accepted


def test_editing_a_feature_without_changes_returns_it_unchanged(loaded: MainWindow, holder) -> None:
    record = loaded.current_record
    for feature in record.features:
        dialog = FeatureDialog(len(record), record.is_circular, feature=feature, parent=holder)
        dialog.accept()
        assert dialog.feature() == feature, feature.label

    mixed = FeatureDialog(120, True, feature=record.features[MIXED_STRANDS], parent=holder)
    assert mixed.location_edit.text() == "join(complement(1..5),21..25)"
    assert not mixed.strand_switch.isEnabled()

    reverse = FeatureDialog(120, True, feature=record.features[REV_A], parent=holder)
    assert reverse.location_edit.text() == "51..80"
    assert reverse.reverse_button.isChecked()
    assert reverse.name_edit.text() == "revA"
    # /gene gives the name, so it is not listed again; /pseudo is
    assert reverse.qualifier_table.rowCount() == 1
    assert reverse.qualifier_table.item(0, 0).text() == "pseudo"


# --------------------------------------------------------------------------- saving


def test_save_writes_the_edit_and_stamps_the_date(editable: MainWindow) -> None:
    window = editable
    path = window.document.path
    window.selection.select_range(45, 45)
    window.insert_bases("GGG")
    assert window.isWindowModified()

    window.save_action.trigger()
    assert not window.isWindowModified()
    (saved,) = read_file(path).records
    assert len(saved) == 123
    assert saved.metadata.date == datetime.date.today()
    assert saved == window.current_record

    # undoing behind the saved state counts as a change again
    window.undo_action.trigger()
    assert window.isWindowModified()
    assert len(window.current_record) == 120
    window.redo_action.trigger()
    assert not window.isWindowModified()


def test_saving_without_changes_keeps_the_date(editable: MainWindow) -> None:
    editable.save()
    (saved,) = read_file(editable.document.path).records
    assert saved.metadata.date == datetime.date(2026, 11, 11)


def test_save_as_switches_to_the_new_file(editable: MainWindow, tmp_path: Path) -> None:
    original = editable.document.path
    before = original.read_bytes()
    editable.selection.select_range(0, 0)
    editable.insert_bases("A")

    target = tmp_path / "renamed.gb"
    editable.save_as(target, FileFormat.GENBANK)
    assert editable.document.path == target
    assert editable.windowTitle() == "renamed.gb[*] - Klados"
    assert not editable.isWindowModified()
    assert len(read_file(target).records[0]) == 121
    assert original.read_bytes() == before


def test_unsaved_changes_are_not_dropped_silently(
    editable: MainWindow, monkeypatch: pytest.MonkeyPatch
) -> None:
    window = editable
    buttons = QMessageBox.StandardButton
    answers: list[QMessageBox.StandardButton] = []
    asked = []

    def question(*args, **kwargs):
        asked.append(args[2])
        return answers.pop(0)

    monkeypatch.setattr(QMessageBox, "question", question)

    assert window.may_discard_changes()  # nothing changed: no question
    assert asked == []

    window.selection.select_range(0, 0)
    window.insert_bases("A")
    answers.append(buttons.Cancel)
    assert not window.close()  # cancelled: the window stays open
    assert asked == ["construct.gb has unsaved changes. Save them?"]
    assert window.isVisible()

    answers.append(buttons.Discard)
    assert window.may_discard_changes()
    assert len(read_file(window.document.path).records[0]) == 120

    answers.append(buttons.Save)
    assert window.may_discard_changes()
    assert len(read_file(window.document.path).records[0]) == 121
    assert not window.isWindowModified()


def test_formats_that_cannot_be_written_are_saved_under_a_new_name(
    window: MainWindow, reference_dir: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    window.load_file(reference_dir / "synthetic_circular.embl")
    asked = []
    monkeypatch.setattr(window, "_choose_and_save", lambda: asked.append(True) or False)
    window.save_action.trigger()
    assert asked == [True]


# --------------------------------------------------------------------------- search


def test_find_selects_the_match(loaded: MainWindow) -> None:
    window = loaded
    match = window.find("GAATTC")  # EcoRI
    assert match is not None
    assert window.selection.location == Location.simple(68, 74)
    assert window.selection.feature_index is None
    fields = window.selection_fields.fields()
    assert fields[:3] == ["69..74", "6 bp", "2 aa"] and fields[3].startswith("GC ")
    assert window.find_bar.status_label.text() == "1 of 1"
    assert window.selected_sequence() == "GAATTC"

    # on the bottom strand, and across the origin
    window.find("GCCAGTGAAT")
    assert window.selection.location == Location.simple(70, 80, Strand.REVERSE)
    window.find("GCGTTATGAC")
    assert window.selection.location == Location((Segment(115, 120), Segment(0, 5)))
    assert window.selected_sequence() == "GCGTTATGAC"

    assert window.find("AAAAAAAAAA") is None
    assert window.find_bar.status_label.text() == "Not found"
    with pytest.raises(ValueError, match="unexpected symbols"):
        window.find("GAAT?C")


def test_find_next_and_previous_cycle_through_the_matches(loaded: MainWindow) -> None:
    window = loaded
    window.selection.clear()
    # GTCG occurs three times on the top strand: in GGTCGA, CGTCGT and ACGTCGT
    spans = []
    for _ in range(4):
        window.find("GTCG", both_strands=False)
        spans.append(window.selection.location.to_insdc())
    assert spans == ["36..39", "82..85", "95..98", "36..39"]
    assert window.find_bar.status_label.text() == "1 of 3"

    window.find("GTCG", both_strands=False, backwards=True)
    assert window.selection.location.to_insdc() == "95..98"
    assert window.find_bar.status_label.text() == "3 of 3"
    window.find("GTCG", both_strands=False, backwards=True)
    assert window.selection.location.to_insdc() == "82..85"


def test_find_starts_at_the_cursor(loaded: MainWindow) -> None:
    loaded.selection.select_range(40, 40)
    loaded.find("GTCG", both_strands=False)
    assert loaded.selection.location.to_insdc() == "82..85"  # the first hit behind the cursor

    # behind the last hit the search starts again at the beginning
    loaded.selection.select_range(100, 100)
    loaded.find("GTCG", both_strands=False)
    assert loaded.selection.location.to_insdc() == "36..39"


def test_find_with_mismatches(loaded: MainWindow) -> None:
    assert loaded.find("GAATTA") is None
    match = loaded.find("GAATTA", max_mismatches=1, both_strands=False)
    assert match is not None
    assert match.location == Location.simple(68, 74)
    assert "Mismatches: 1" in loaded.find_bar.status_label.text()


def test_find_bar(loaded: MainWindow) -> None:
    bar = loaded.find_bar
    assert bar.isHidden()
    loaded.find_action.trigger()
    assert not bar.isHidden()

    bar.pattern_edit.setText("gaattc")
    bar.find_next.emit()
    assert loaded.selection.location == Location.simple(68, 74)

    bar.pattern_edit.setText("no sequence")
    bar.find_next.emit()
    assert bar.status_label.text().startswith("Not a sequence")

    _press(bar, Qt.Key.Key_Escape)
    assert bar.isHidden()


# --------------------------------------------------------------------------- views


def test_translation_frames(loaded: MainWindow) -> None:
    view = loaded.sequence_view
    plain_height = view.layout_.row_height(0)
    line_height = view.layout_.metrics.line_height

    loaded.translation_actions[3].trigger()
    assert view.translation_frames == (1, 2, 3)
    assert view.layout_.row_height(0) == pytest.approx(plain_height + 3 * line_height)
    assert not view.grab().isNull()

    loaded.set_translation(6)
    assert view.translation_frames == FRAMES
    assert view.layout_.row_height(0) == pytest.approx(plain_height + 6 * line_height)
    assert loaded.translation_actions[6].isChecked()
    assert not view.grab().isNull()

    # the translation follows an edit
    loaded.selection.select_range(0, 0)
    loaded.insert_bases("A")
    assert view.translation_frames == FRAMES
    assert not view.grab().isNull()

    # The edit may move features into the first row; measured against the edited record.
    with_frames = view.layout_.row_height(0)
    loaded.set_translation(0)
    assert view.translation_frames == ()
    assert view.layout_.row_height(0) == pytest.approx(with_frames - 6 * line_height)


def test_every_gene_in_its_own_frame(window: MainWindow, tmp_path: Path) -> None:
    window.load_file(Path(__file__).parent / "reference" / "pBR322_J01749.1.gb")
    view = window.sequence_view
    plain_height = view.layout_.row_height(0)
    line_height = view.layout_.metrics.line_height

    window.translation_combo.activated.emit(window.translation_combo.findData(OWN_FRAMES))
    assert window.translation_actions[OWN_FRAMES].isChecked()
    assert window.translation_combo.currentData() == OWN_FRAMES
    (line,) = view.gene_lines
    assert line.residues_between(85, 95) == [(86, "M"), (89, "K"), (92, "S")]
    assert view.layout_.row_height(0) == pytest.approx(plain_height + line_height)
    assert window.sequence_panel.legend == ""
    assert not view.grab().isNull()
    assert window.print_sequence(_pdf_printer(tmp_path / "genes.pdf")) >= 1

    # It follows an edit and undo, and does not need the ORFs to be shown.
    window.selection.select_range(0, 0)
    window.insert_bases("A")
    assert view.gene_lines[0].residues_between(86, 88) == [(87, "M")]
    window.undo_action.trigger()
    assert view.gene_lines == (line,)
    window.set_orfs_shown(True)
    window.set_orfs_shown(False)
    assert view.gene_lines == (line,)

    window.set_translation(3)
    assert view.gene_lines == () and view.translation_frames == (1, 2, 3)

    # Without a gene there is no line, and the legend says so.
    path = tmp_path / "none.fasta"
    path.write_text(">none\n" + "ACGT" * 20 + "\n", encoding="utf-8")
    window.load_file(path)
    window.set_translation(OWN_FRAMES)
    assert view.translations == ()
    assert "No CDS or ORF" in window.sequence_panel.legend_label.text()


def test_edit_keeps_the_scroll_position(window: MainWindow, tmp_path: Path, qapp) -> None:
    path = tmp_path / "long.fasta"
    path.write_text(">long\n" + "ACGT" * 1500 + "\n", encoding="utf-8")
    window.load_file(path)
    view = window.sequence_view
    window.selection.select_range(5000, 5000)
    scrolled = view.verticalScrollBar().value()
    assert scrolled > 0

    window.insert_bases("GGG")
    assert view.verticalScrollBar().value() == scrolled
    assert len(window.current_record) == 6003


def test_print_map(loaded: MainWindow, tmp_path: Path) -> None:
    target = tmp_path / "printed.pdf"
    printer = QPrinter(QPrinter.PrinterMode.HighResolution)
    printer.setOutputFormat(QPrinter.OutputFormat.PdfFormat)
    printer.setOutputFileName(str(target))
    loaded.print_map(printer)
    assert target.read_bytes().startswith(b"%PDF")
    assert target.stat().st_size > 1000


def _pdf_printer(path: Path) -> QPrinter:
    printer = QPrinter(QPrinter.PrinterMode.HighResolution)
    printer.setOutputFormat(QPrinter.OutputFormat.PdfFormat)
    printer.setOutputFileName(str(path))
    return printer


def _pdf_pages(path: Path) -> int:
    """Pages of a PDF written by Qt: one page object each (checked with PySide6 6.12)."""
    data = path.read_bytes()
    assert data.startswith(b"%PDF")
    return len(re.findall(rb"/Type\s*/Page[^s]", data))


def test_print_sequence_puts_the_reference_construct_on_one_page(
    loaded: MainWindow, tmp_path: Path
) -> None:
    window = loaded
    window.set_translation(6)
    assert window.sequence_view.cut_sites  # the cut sites are printed as well
    window.selection.select_range(10, 40)  # not printed, and no reason for another page
    target = tmp_path / "sequence.pdf"
    assert window.print_sequence(_pdf_printer(target)) == 1
    assert _pdf_pages(target) == 1
    assert target.stat().st_size > 1000


def test_print_sequence_runs_over_pages_without_losing_any(
    window: MainWindow, tmp_path: Path
) -> None:
    path = tmp_path / "long.fasta"
    path.write_text(">long\n" + "ACGT" * 1500 + "\n", encoding="utf-8")
    window.load_file(path)

    plain = tmp_path / "plain.pdf"
    pages = window.print_sequence(_pdf_printer(plain))
    assert pages > 1
    assert _pdf_pages(plain) == pages

    # The printout shows what the view shows: six lines of protein make every row
    # taller, so the same bases need more pages.
    window.set_translation(6)
    translated = tmp_path / "translated.pdf"
    more = window.print_sequence(_pdf_printer(translated))
    assert more > pages
    assert _pdf_pages(translated) == more

    # A page range chosen in the print dialog is honoured.
    ranged = tmp_path / "ranged.pdf"
    printer = _pdf_printer(ranged)
    printer.setFromTo(2, 3)
    assert window.print_sequence(printer) == 2
    assert _pdf_pages(ranged) == 2
    printer = _pdf_printer(tmp_path / "beyond.pdf")
    printer.setFromTo(more, more + 5)
    assert window.print_sequence(printer) == 1


def test_print_sequence_needs_a_record(window: MainWindow, tmp_path: Path) -> None:
    assert not window.print_sequence_action.isEnabled()
    with pytest.raises(ValueError):
        window.print_sequence(_pdf_printer(tmp_path / "nothing.pdf"))


def test_find_bar_searches_feature_names(loaded: MainWindow) -> None:
    bar = loaded.find_bar
    loaded.find_bar.open_bar()
    bar.set_mode(FEATURE_MODE)
    assert bar.mismatch_spin.isHidden() and bar.both_strands_check.isHidden()
    bar.pattern_edit.setText("origin")
    bar.next_button.click()
    first = loaded.selection.feature_index
    assert loaded.current_record.features[first].label == "spans origin"
    assert bar.status_label.text().startswith("1 of 2")
    bar.next_button.click()
    assert loaded.current_record.features[loaded.selection.feature_index].label == (
        "spans origin, reverse"
    )
    bar.next_button.click()  # wraps around
    assert loaded.selection.feature_index == first
    bar.previous_button.click()
    assert loaded.selection.feature_index != first

    bar.pattern_edit.setText("nothing like this")
    bar.next_button.click()
    assert bar.status_label.text() == "Not found"
    # "cat" is a valid sequence, so the mode decides; in feature mode it is a name.
    assert loaded.find_feature("cat") is None
    bar.set_mode(SEQUENCE_MODE)
    assert not bar.mismatch_spin.isHidden()


def test_copy_and_show_the_translation_of_a_feature(
    loaded: MainWindow, monkeypatch: pytest.MonkeyPatch
) -> None:
    assert not loaded.copy_translation_action.isEnabled()
    (index,) = [i for i, f in enumerate(loaded.current_record.features) if f.type == "CDS"]
    loaded.selection.select_feature(index, loaded.current_record.features[index].location)
    assert loaded.copy_translation_action.isEnabled()
    loaded.copy_translation()
    # The /translation of the reference file (tests/reference/README.md).
    protein = "MTMITPSLHACRSTLEDPRVPSSNSLAVVLQRRDWENPGV"
    assert QApplication.clipboard().text() == protein

    shown = []

    class FakeDialog:
        def __init__(self, name, translation, parent, **kwargs):
            shown.append((name, translation.protein))

        def exec(self):
            return 0

        def deleteLater(self):
            pass

    monkeypatch.setattr(main_window_module, "TranslationDialog", FakeDialog)
    loaded.feature_translation_action.trigger()
    assert shown == [(loaded.current_record.features[index].label, protein)]


def test_translation_dialog_saves_the_feature_protein(
    loaded: MainWindow, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    (index,) = [i for i, f in enumerate(loaded.current_record.features) if f.type == "CDS"]
    loaded.selection.select_feature(index, loaded.current_record.features[index].location)
    captured = {}

    class FakeDialog:
        def __init__(self, name, translation, parent, **kwargs):
            captured.update(kwargs)

        def exec(self):
            return 0

        def deleteLater(self):
            pass

    monkeypatch.setattr(main_window_module, "TranslationDialog", FakeDialog)
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: (str(tmp_path / "out"), ""))
    loaded.feature_translation_action.trigger()
    path = captured["save"]()
    assert path == tmp_path / "out.fasta"
    label = "_".join(loaded.current_record.features[index].label.split())
    header, *lines = path.read_text(encoding="utf-8").splitlines()
    assert header == f">{label} {loaded.current_record.name}"
    assert "".join(lines) == "MTMITPSLHACRSTLEDPRVPSSNSLAVVLQRRDWENPGV"


def test_save_protein_fasta_reports_write_errors(
    window: MainWindow, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    missing = tmp_path / "missing" / "x.fasta"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: (str(missing), ""))
    errors = []
    monkeypatch.setattr(QMessageBox, "critical", lambda *a: errors.append(a[2]))
    assert window.save_protein_fasta("x", "", "MK") is None
    assert len(errors) == 1 and "x.fasta" in errors[0]


def test_save_protein_fasta_asks_in_front_of_the_dialog_that_wants_it(
    window: MainWindow, monkeypatch: pytest.MonkeyPatch
) -> None:
    parents = []

    def cancel(parent, *args):
        parents.append(parent)
        return "", ""

    monkeypatch.setattr(QFileDialog, "getSaveFileName", cancel)
    dialog = QDialog(window)
    dialog.open()
    window.save_protein_fasta("x", "", "MK")
    dialog.reject()
    window.save_protein_fasta("x", "", "MK")
    assert parents == [dialog, window]


def test_save_protein_fasta_suggests_a_file_name_windows_accepts(
    window: MainWindow, monkeypatch: pytest.MonkeyPatch
) -> None:
    suggested = []

    def cancel(parent, title, suggestion, *args):
        suggested.append(Path(suggestion))
        return "", ""

    monkeypatch.setattr(QFileDialog, "getSaveFileName", cancel)
    assert window.save_protein_fasta('lacZ/alpha: "new"', "", "MK") is None
    assert suggested == [window._last_directory / "lacZ_alpha_new.fasta"]


def test_save_protein_fasta_shortens_a_long_name(
    window: MainWindow, monkeypatch: pytest.MonkeyPatch
) -> None:
    suggested = []

    def cancel(parent, title, suggestion, *args):
        suggested.append(Path(suggestion).name)
        return "", ""

    monkeypatch.setattr(QFileDialog, "getSaveFileName", cancel)
    # A feature without a name shows its note; a file name has at most 255 characters.
    window.save_protein_fasta("a" * 79 + " " + "b" * 200, "", "MK")
    assert suggested == ["a" * 79 + ".fasta"]


def test_translation_dialog_shows_numbered_lines(holder: QWidget) -> None:
    translation = translate_feature(
        SequenceRecord("t", "ATG" + "GCT" * 69 + "TAA"),
        Feature("CDS", Location.simple(0, 213)),
    )
    dialog = TranslationDialog("test", translation, holder, save=lambda: None)
    lines = dialog.text.toPlainText().splitlines()
    assert lines[0] == " 1  MAAAAAAAAA " + " ".join(["AAAAAAAAAA"] * 5)
    assert lines[1].startswith("61  ")
    assert "70 aa" in dialog.facts_label.text()
    assert not dialog.problems_label.isVisibleTo(dialog)
