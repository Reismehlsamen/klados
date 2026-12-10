"""Edits in the main window leave steps in the history of the construct, undo and redo
carry the history along, and saving writes it (gui/document.py, core/model/history.py)."""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from core.io import read_file
from core.model import Feature, Location, Qualifier, SequenceChange
from core.model.history import (
    OPERATION_ADD_FEATURE,
    OPERATION_DELETE,
    OPERATION_EDIT_FEATURE,
    OPERATION_IMPORT,
    OPERATION_INSERT,
    OPERATION_REMOVE_FEATURE,
)
from gui.main_window import MainWindow


def _operations(window: MainWindow) -> list[str]:
    record = window.current_record
    assert record is not None
    return [entry.operation for entry in record.history]


@pytest.fixture
def editable(window: MainWindow, reference_dir: Path, tmp_path: Path, qapp) -> MainWindow:
    copy = tmp_path / "construct.gb"
    shutil.copyfile(reference_dir / "synthetic_circular.gb", copy)
    window.load_file(copy)
    qapp.processEvents()
    return window


def test_typing_is_one_step_of_history_but_many_steps_of_undo(loaded: MainWindow) -> None:
    window = loaded
    assert _operations(window) == [OPERATION_IMPORT]
    for offset, base in enumerate("GATC"):
        window.selection.select_range(45 + offset, 45 + offset)
        window.insert_bases(base)
    record = window.current_record
    assert _operations(window) == [OPERATION_IMPORT, OPERATION_INSERT]
    assert record.history[-1].change == SequenceChange(45, 45, 4)
    assert window.document.undo_stack.count() == 4

    # Undo takes back one base at a time, and the history follows.
    window.undo_action.trigger()
    assert window.current_record.history[-1].change == SequenceChange(45, 45, 3)
    window.undo_action.trigger()
    window.undo_action.trigger()
    assert window.current_record.history[-1].change == SequenceChange(45, 45, 1)
    window.undo_action.trigger()
    assert _operations(window) == [OPERATION_IMPORT]
    # Redo brings every step back exactly as it was; nothing is doubled.
    for _ in range(4):
        window.redo_action.trigger()
    assert window.current_record.history == record.history


def test_backspace_runs_are_one_step(loaded: MainWindow, reference_sequence: str) -> None:
    window = loaded
    window.selection.select_range(50, 50)
    for _ in range(3):
        window.delete_at_cursor(forward=False)
    assert window.current_record.sequence == reference_sequence[:47] + reference_sequence[50:]
    assert _operations(window) == [OPERATION_IMPORT, OPERATION_DELETE]
    assert window.current_record.history[-1].summary == "Deleted 3 bp at 48..50"


def test_typing_and_deleting_again_into_a_cds_keeps_its_steps(loaded: MainWindow) -> None:
    # The CDS of the construct covers every base and has a /translation, which typing
    # removes and deleting does not bring back: the bases cancel out, the record does not,
    # so the history keeps both steps: the first backspace still joins the insertion,
    # the second would empty it and stands as a deletion of its own.
    window = loaded
    before = window.current_record
    window.selection.select_range(2, 2)
    window.insert_bases("G")
    window.selection.select_range(3, 3)
    window.insert_bases("G")
    window.selection.select_range(4, 4)
    window.delete_at_cursor(forward=False)
    window.delete_at_cursor(forward=False)
    record = window.current_record
    assert record.sequence == before.sequence and record.features != before.features
    assert _operations(window) == [OPERATION_IMPORT, OPERATION_INSERT, OPERATION_DELETE]
    assert record.history[1].change == SequenceChange(2, 2, 1)
    assert record.history[2].change == SequenceChange(2, 3, 0)


def test_an_edit_after_undo_replaces_the_undone_step(loaded: MainWindow) -> None:
    window = loaded
    window.selection.select_range(10, 10)
    window.insert_bases("AA")
    window.undo_action.trigger()
    window.selection.select_range(80, 80)
    window.insert_bases("C")
    history = window.current_record.history
    assert [entry.change for entry in history[1:]] == [SequenceChange(80, 80, 1)]


def test_editing_features_leaves_steps(loaded: MainWindow) -> None:
    window = loaded
    feature = Feature("misc_feature", Location.simple(5, 15), (Qualifier("label", "tag"),))
    window.add_feature(feature)
    index = len(window.current_record.features) - 1
    longer = Feature("misc_feature", Location.simple(5, 18), feature.qualifiers)
    window.update_feature(index, longer)
    window.delete_feature(index)
    assert _operations(window) == [
        OPERATION_IMPORT,
        OPERATION_ADD_FEATURE,
        OPERATION_EDIT_FEATURE,
        OPERATION_REMOVE_FEATURE,
    ]
    assert window.current_record.history[2].summary == (
        "Changed feature tag (misc_feature, 6..15): location 6..15 -> 6..18"
    )
    window.undo_action.trigger()
    assert _operations(window)[-1] == OPERATION_EDIT_FEATURE


def test_saved_steps_are_not_merged_and_come_back(editable: MainWindow) -> None:
    window = editable
    window.selection.select_range(45, 45)
    window.insert_bases("GG")
    result = window.save()
    assert not result.warnings
    # Typing on after saving starts a new step: the saved one stays as the file says.
    window.selection.select_range(47, 47)
    window.insert_bases("T")
    window.selection.select_range(48, 48)
    window.insert_bases("T")
    history = window.current_record.history
    assert [entry.change for entry in history[1:]] == [
        SequenceChange(45, 45, 2),
        SequenceChange(47, 47, 2),
    ]
    window.save()
    (read,) = read_file(window.document.path).records
    assert read.history == history
    assert [entry.change for entry in read.history] == [entry.change for entry in history]


def test_a_saved_step_stays_saved_after_undo_and_redo(editable: MainWindow) -> None:
    window = editable
    window.selection.select_range(45, 45)
    window.insert_bases("GG")
    window.save()
    window.undo_action.trigger()
    window.redo_action.trigger()
    assert not window.document.is_modified
    window.selection.select_range(47, 47)
    window.insert_bases("T")
    history = window.current_record.history
    assert [entry.change for entry in history[1:]] == [
        SequenceChange(45, 45, 2),
        SequenceChange(47, 47, 1),
    ]
