"""Typing bases into a field at the caret instead of a dialog: Enter takes them in one
undo step, Esc or leaving the field changes nothing."""

from __future__ import annotations

from PySide6.QtCore import QEvent, Qt
from PySide6.QtGui import QFocusEvent, QKeyEvent
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QWidget

from core.model import IUPAC_DNA, IUPAC_RNA, Location
from gui.insert_field import InsertField
from gui.main_window import MainWindow


def _press(widget, key: Qt.Key, text: str = "", modifiers=Qt.KeyboardModifier.NoModifier) -> None:
    QApplication.sendEvent(widget, QKeyEvent(QEvent.Type.KeyPress, key, modifiers, text))


def _open_at(window: MainWindow, start: int, end: int, key: Qt.Key, text: str) -> InsertField:
    window.selection.select_range(start, end)
    _press(window.sequence_view, key, text)
    field = window.insert_field
    assert field is not None
    return field


def test_typing_opens_the_field_with_the_letter(loaded: MainWindow, reference_sequence) -> None:
    field = _open_at(loaded, 45, 45, Qt.Key.Key_G, "g")
    assert field.isVisible()
    assert field.text() == "G"
    assert loaded.current_record.sequence == reference_sequence
    # It stands at the caret, inside the sequence view.
    caret = loaded.sequence_view.caret_rect()
    assert field.parentWidget() is loaded.sequence_view
    assert abs(field.geometry().left() - caret.left()) <= 2
    # Beside the strands, not on them: the bases after the caret stay readable.
    assert not field.geometry().intersects(caret)
    assert field.geometry().intersects(caret.adjusted(-2, -40, 2, 40))


def test_enter_inserts_one_undo_step(loaded: MainWindow, reference_sequence) -> None:
    field = _open_at(loaded, 45, 45, Qt.Key.Key_G, "g")
    QTest.keyClicks(field, "ga")
    assert field.text() == "GGA"
    stack = loaded.document.undo_stack
    steps = stack.count()
    _press(field, Qt.Key.Key_Return)
    assert loaded.current_record.sequence == (
        reference_sequence[:45] + "GGA" + reference_sequence[45:]
    )
    assert stack.count() == steps + 1
    assert loaded.insert_field is None or not loaded.insert_field.isVisible()
    stack.undo()
    assert loaded.current_record.sequence == reference_sequence


def test_escape_changes_nothing(loaded: MainWindow, reference_sequence) -> None:
    field = _open_at(loaded, 45, 45, Qt.Key.Key_T, "t")
    _press(field, Qt.Key.Key_Escape)
    assert not field.isVisible()
    assert loaded.current_record.sequence == reference_sequence

    # Leaving the field throws it away as well.
    field = _open_at(loaded, 45, 45, Qt.Key.Key_T, "t")
    QApplication.sendEvent(field, QFocusEvent(QEvent.Type.FocusOut))
    assert not field.isVisible()
    assert loaded.current_record.sequence == reference_sequence
    assert loaded.selection.location == Location.simple(45, 45)


def test_invalid_letters_are_refused(qapp) -> None:
    holder = QWidget()
    dna = InsertField(IUPAC_DNA, holder)
    QTest.keyClicks(dna, "acxgj u1 t")
    assert dna.text() == "ACGT"
    rna = InsertField(IUPAC_RNA, holder)
    QTest.keyClicks(rna, "acgut")
    assert rna.text() == "ACGU"
    # Pasted listings keep their bases; blanks and numbers fall away.
    dna.clear()
    dna.insert("1 acgt nnnn\n")
    assert dna.text() == "ACGTNNNN"
    holder.deleteLater()


def test_selection_is_replaced(loaded: MainWindow, reference_sequence) -> None:
    field = _open_at(loaded, 10, 20, Qt.Key.Key_A, "a")
    assert field.text() == "A"
    _press(field, Qt.Key.Key_Enter)
    assert loaded.current_record.sequence == reference_sequence[:10] + "A" + reference_sequence[20:]
    assert loaded.selection.location == Location.simple(10, 11)


def test_insert_action_opens_the_field(loaded: MainWindow) -> None:
    loaded.selection.select_range(30, 30)
    loaded.insert_action.trigger()
    field = loaded.insert_field
    assert field is not None and field.isVisible()
    assert field.text() == ""
    _press(field, Qt.Key.Key_Escape)


def test_selection_bar_steps_aside_for_the_field(loaded: MainWindow, qapp) -> None:
    loaded.selection.select_range(10, 20)
    qapp.processEvents()
    assert loaded.selection_bar.isVisible()
    field = _open_at(loaded, 10, 20, Qt.Key.Key_A, "a")
    qapp.processEvents()
    assert not loaded.selection_bar.isVisible()
    # Scrolling would place the bar anew; it stays away while the field is open.
    loaded.selection_bar.update_position()
    assert not loaded.selection_bar.isVisible()
    _press(field, Qt.Key.Key_Escape)
    qapp.processEvents()
    assert loaded.selection_bar.isVisible()


def test_own_menu_or_another_window_keeps_the_field(loaded: MainWindow) -> None:
    """The field's right-click menu (to paste) and switching to another window to copy
    bases take the focus for a moment; what was typed stays."""
    field = _open_at(loaded, 45, 45, Qt.Key.Key_G, "g")
    for reason in (Qt.FocusReason.PopupFocusReason, Qt.FocusReason.ActiveWindowFocusReason):
        QApplication.sendEvent(field, QFocusEvent(QEvent.Type.FocusOut, reason))
        assert field.isVisible()
        assert field.text() == "G"
    _press(field, Qt.Key.Key_Escape)


def test_another_selection_discards_the_field(loaded: MainWindow, reference_sequence) -> None:
    """A feature chosen in the palette (or Select All from the menu) while the field
    waits: Enter would replace those bases, so the field goes without inserting."""
    field = _open_at(loaded, 45, 45, Qt.Key.Key_G, "g")
    loaded.palette_finds()[0].run()
    assert loaded.insert_field is None
    assert not field.isVisible()
    assert loaded.current_record.sequence == reference_sequence


def test_another_file_discards_the_field(window: MainWindow, reference_dir, tmp_path) -> None:
    import shutil

    paths = [tmp_path / "a.gb", tmp_path / "b.gb"]
    for path in paths:
        shutil.copy(reference_dir / "synthetic_circular.gb", path)
        window.load_file(path)
    first, second = window.open_files.files
    window.show_file(first)
    sequences = [file.document.records[0].sequence for file in (first, second)]
    field = _open_at(window, 45, 45, Qt.Key.Key_G, "g")
    window.show_file(second)
    # The new file's own status line stays.
    assert window.statusBar().currentMessage().startswith("b.gb")
    window.selection.select_range(10, 10)
    _press(field, Qt.Key.Key_Return)
    assert window.insert_field is None
    assert [file.document.records[0].sequence for file in (first, second)] == sequences


def test_status_bar_says_how_to_finish(loaded: MainWindow) -> None:
    before = loaded.statusBar().currentMessage()
    assert before  # the file's name and format
    field = _open_at(loaded, 45, 45, Qt.Key.Key_G, "g")
    assert loaded.statusBar().currentMessage() == field.toolTip()
    _press(field, Qt.Key.Key_Escape)
    assert loaded.statusBar().currentMessage() == before


def test_other_analysis_changes_keep_the_field(loaded: MainWindow) -> None:
    """A ladder picked in the digest window moves nothing Enter acts on."""
    field = _open_at(loaded, 45, 45, Qt.Key.Key_G, "g")
    loaded.analysis.changed.emit()
    assert loaded.insert_field is field
    assert field.isVisible()
    _press(field, Qt.Key.Key_Escape)


def test_an_undo_under_the_field_discards_it(loaded: MainWindow, reference_sequence) -> None:
    loaded.selection.select_range(10, 12)
    loaded.delete_selection()
    field = _open_at(loaded, 45, 45, Qt.Key.Key_G, "g")
    loaded.document.undo_stack.undo()
    assert loaded.insert_field is None
    assert not field.isVisible()
    assert loaded.current_record.sequence == reference_sequence
