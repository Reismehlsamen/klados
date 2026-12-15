"""The ligation dialog in the main window (gui/ligation_dialog.py, ligation_commands.py).

The products and the amounts are checked in tests/test_cloning_ligation.py and
tests/test_cloning_ends.py; here it is about what the dialog offers, shows and hands to
the window. The directional case is the one of ``test_two_enzymes_give_one_directed_product``;
the amounts are NEB's T4 DNA ligase example (tests/reference/README.md): 50 ng of a 4 kb
vector with a 1 kb insert at 3:1 is 37.5 ng of insert.
"""

from __future__ import annotations

import random
from pathlib import Path

import pytest
from PySide6.QtCore import QLocale
from PySide6.QtWidgets import QFileDialog

from core.analysis import rebase_enzymes
from core.cloning.construct import Blunting
from core.io import FileFormat, read_file, write_file
from core.model import SequenceRecord, Topology
from gui.ligation_dialog import MAX_INSERTS, LigationDialog
from gui.main_window import MainWindow

CORE = "ATGGCCATGGT"


@pytest.fixture(scope="module")
def enzymes():
    return {enzyme.name: enzyme for enzyme in rebase_enzymes().enzymes}


def _open(window: MainWindow, tmp_path: Path, name: str, sequence: str, circular: bool) -> None:
    topology = Topology.CIRCULAR if circular else Topology.LINEAR
    path = tmp_path / f"{name}.gb"
    write_file([SequenceRecord(name, sequence, topology)], path, FileFormat.GENBANK)
    assert window.open_path(path)


@pytest.fixture
def directional(window: MainWindow, tmp_path: Path) -> MainWindow:
    _open(window, tmp_path, "vector", "ACGTACGAATTCTTTTAAGCTTCATGCATGCA", True)
    _open(window, tmp_path, "insert", "TTGAATTC" + CORE + "AAGCTTAA", False)
    return window


def _cut(box, monkeypatch, enzymes, names: str) -> None:
    chosen = tuple(enzymes[name] for name in names.split())
    monkeypatch.setattr("gui.ligation_dialog.ask_for_lanes", lambda *a, **k: [chosen])
    box._choose_enzymes()


def _dialog(window: MainWindow, monkeypatch, enzymes, vector_cut: str, insert_cut: str):
    dialog = LigationDialog(window)
    dialog.vector_box.record_combo.setCurrentIndex(0)
    insert = dialog.insert_boxes[0]
    insert.record_combo.setCurrentIndex(1)
    _cut(dialog.vector_box, monkeypatch, enzymes, vector_cut)
    if insert_cut:
        _cut(insert, monkeypatch, enzymes, insert_cut)
    return dialog


def _column(table, column: int) -> list[str]:
    return [table.item(row, column).text() for row in range(table.rowCount())]


def test_the_command_is_in_the_cloning_menu_and_needs_a_file(window: MainWindow) -> None:
    menu = next(a.menu() for a in window.menuBar().actions() if a.text() == "&Cloning")
    assert window.ligation_action in menu.actions()
    assert not window.ligation_action.isEnabled()


def test_directional_cloning_through_the_four_steps(
    directional: MainWindow, monkeypatch, enzymes
) -> None:
    assert directional.ligation_action.isEnabled()
    dialog = _dialog(directional, monkeypatch, enzymes, "EcoRI HindIII", "EcoRI HindIII")
    # The vector is the largest piece; the insert of a linear record too, so choose the middle.
    assert dialog.vector_box.fragment_combo.count() == 2
    insert = dialog.insert_boxes[0]
    assert insert.fragment_combo.count() == 3
    insert.fragment_combo.setCurrentIndex(1)

    dialog.next_step()
    assert dialog.current_step() == dialog.ENDS
    # Of the five pairs (the vector's own two ends, and each vector end with each insert end)
    # the EcoRI ends fit each other, and so do the HindIII ends; the other three do not.
    results = _column(dialog.fit_table, 2)
    assert len(results) == 5 and results.count("Fits") == 2
    assert sum("are not complementary" in text for text in results) == 3
    assert all(text[0].isupper() for text in results)

    dialog.next_step()
    table = dialog.products_table
    assert table.rowCount() == 1
    assert [table.item(0, c).text() for c in (0, 1, 2, 3)] == [
        "Construct",
        "Insert 1 forward",
        str(len("AGCTTCATGCATGCAACGTACGAATTC" + CORE + "A")),
        "-",
    ]
    assert "cannot close on itself" in dialog.advice_label.text()

    dialog.next_step()
    assert [dialog.amounts_table.item(r, 0).text() for r in range(2)] == ["Vector", "Insert 1"]
    assert dialog.construct().sequence == "AGCTTCATGCATGCAACGTACGAATTC" + CORE + "A"


def test_a_part_that_cannot_be_taken_says_why_and_stops_the_dialog(
    directional: MainWindow, monkeypatch, enzymes
) -> None:
    dialog = _dialog(directional, monkeypatch, enzymes, "", "EcoRI HindIII")
    assert "is not cut" in dialog.vector_box.problem()
    dialog.next_step()
    assert dialog.current_step() == dialog.PARTS
    assert dialog.message.text().startswith("Vector: vector is not cut")


def test_blunting_lets_an_overhang_meet_a_blunt_end(
    window: MainWindow, tmp_path: Path, monkeypatch, enzymes
) -> None:
    _open(window, tmp_path, "vector", "ACGTACGAATTCCATGCATGCA", True)
    _open(window, tmp_path, "pcr", "ATGAAATTTGGC", False)
    dialog = _dialog(window, monkeypatch, enzymes, "EcoRI", "")
    dialog.next_step()
    reasons = _column(dialog.fit_table, 2)
    assert "A blunt end does not fit an overhang" in reasons
    # Leaving it as it is: no product, and the dialog stays where the ends can be changed.
    dialog.next_step()
    assert dialog.current_step() == dialog.ENDS
    assert dialog.message.text().startswith("no molecule forms")

    for side in ("left", "right"):
        combo = dialog._combos[(0, side)]
        combo.setCurrentIndex(combo.findData(Blunting.FILL_IN))
    assert "a blunt end does not fit an overhang" not in _column(dialog.fit_table, 2)
    dialog.next_step()
    table = dialog.products_table
    kinds = _column(table, 0)
    assert kinds.count("Construct") == 1 and "Vector alone (background)" in kinds
    # Fill-in keeps the span: the vector's 22 bases and the four of its overhang, plus the insert.
    wanted = _column(table, 2)[kinds.index("Construct")]
    assert wanted == str(22 + 4 + 12)
    # The PCR insert has no 5' phosphate: dephosphorylating the vector would leave none.
    assert "phosphorylate the insert" in dialog.advice_label.text()
    # The treated part carries its treatment into the history of the construct.
    record = dialog.construct()
    assert "left end filled in, right end filled in" in record.history[0].inputs[0]


def test_amounts_follow_neb_for_a_4_kb_vector_and_a_1_kb_insert(
    window: MainWindow, tmp_path: Path, monkeypatch, enzymes
) -> None:
    random.seed(7)
    filler = "".join(random.choices("ACGT", k=3994))
    assert "GATATC" not in filler
    # One EcoRV site (GAT^ATC, blunt): the ring is cut once and the span is the 4000 bases.
    _open(window, tmp_path, "vector", filler[:2000] + "GATATC" + filler[2000:], True)
    pcr = "".join(random.choices("ACGT", k=1000))
    _open(window, tmp_path, "pcr", pcr, False)
    dialog = _dialog(window, monkeypatch, enzymes, "EcoRV", "")
    for _ in range(3):
        dialog.next_step()
    assert dialog.current_step() == dialog.AMOUNTS
    table = dialog.amounts_table
    number = QLocale().toString  # the spin boxes beside the table write numbers this way
    assert [table.item(0, c).text() for c in (1, 2, 3)] == [
        number(4000),
        number(50.0, "f", 1),
        number(0.0192, "f", 4),
    ]
    assert [table.item(1, c).text() for c in (1, 2, 3)] == [
        number(1000),
        number(37.5, "f", 1),
        number(0.0577, "f", 4),
    ]
    dialog.ratio_box.setValue(1)
    assert table.item(1, 2).text() == number(12.5, "f", 1)


def test_a_pcr_insert_needs_a_phosphate_and_the_dialog_shows_the_nicks(
    window: MainWindow, tmp_path: Path, monkeypatch, enzymes
) -> None:
    _open(window, tmp_path, "vector", "TTAACCCGGGAATT", True)
    _open(window, tmp_path, "pcr", "ATGAAATTTGGC", False)
    dialog = _dialog(window, monkeypatch, enzymes, "SmaI", "")
    for _ in range(2):
        dialog.next_step()
    table = dialog.products_table
    assert _column(table, 1)[:2] == ["Insert 1 forward", "Insert 1 reversed"]
    assert _column(table, 3)[:2] == ["2", "2"]
    assert "only one strand has a 5' phosphate" in dialog.nicks_label.text()

    dialog.back()
    dialog.back()
    dialog.insert_boxes[0].phosphate_box.setChecked(True)
    dialog.next_step()
    dialog.next_step()
    assert _column(dialog.products_table, 3)[:2] == ["-", "-"]


def test_a_t_tail_turns_the_blunt_pair_into_a_ta_ligation(
    window: MainWindow, tmp_path: Path, monkeypatch, enzymes
) -> None:
    _open(window, tmp_path, "vector", "TTAACCCGGGAATT", True)
    _open(window, tmp_path, "pcr", "ATGAAATTTGGC", False)
    dialog = _dialog(window, monkeypatch, enzymes, "SmaI", "")
    dialog.next_step()
    # Both parts are blunt at both ends, so both are offered a tail.
    for index, base in ((0, "T"), (1, "A")):
        combo = dialog._combos[(index, "tail")]
        assert [combo.itemData(row) for row in range(combo.count())] == [None, "A", "T"]
        combo.setCurrentIndex(combo.findData(base))
    assert "The overhangs T and T are not complementary" in _column(dialog.fit_table, 2)

    dialog.next_step()
    kinds = _column(dialog.products_table, 0)
    # A T-vector cannot close on itself, so there is no background.
    assert kinds == ["Construct", "Construct, other orientation"]
    # The vector's 14 bases, the insert's 12 and the two T/A base pairs of the junctions.
    assert _column(dialog.products_table, 2)[0] == str(14 + 12 + 2)
    assert "one-base overhang" in dialog.advice_label.text()
    assert "T-tailed" in dialog.construct().history[0].inputs[0]


def test_inserts_can_be_added_removed_and_are_limited(directional: MainWindow) -> None:
    dialog = LigationDialog(directional)
    while dialog.add_insert_button.isEnabled():
        dialog._add_insert()
    assert len(dialog.insert_boxes) == MAX_INSERTS
    dialog._remove_insert(dialog.insert_boxes[0])
    assert [box.title_label.text() for box in dialog.insert_boxes] == ["Insert 1", "Insert 2"]
    assert dialog.add_insert_button.isEnabled()


def test_the_construct_is_saved_and_opened_as_a_file(
    directional: MainWindow, monkeypatch, enzymes, tmp_path: Path
) -> None:
    dialog = _dialog(directional, monkeypatch, enzymes, "EcoRI HindIII", "EcoRI HindIII")
    dialog.insert_boxes[0].fragment_combo.setCurrentIndex(1)
    for _ in range(3):
        dialog.next_step()
    dialog.name_edit.setText("clone")
    target = tmp_path / "clone.gb"

    # Cancelling the file dialog keeps the dialog open and writes nothing.
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: ("", ""))
    dialog.finish()
    assert dialog.result() == 0 and not target.exists()

    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: (str(target), ""))
    dialog.finish()
    assert dialog.result() == 1
    (record,) = read_file(target).records
    assert record.name == "clone" and record.is_circular
    assert record.sequence == "AGCTTCATGCATGCAACGTACGAATTC" + CORE + "A"
    assert directional.open_files.find(target) is not None
