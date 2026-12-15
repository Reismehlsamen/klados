"""The Golden Gate dialog in the main window (gui/golden_gate_dialog.py).

The calculations are checked in tests/test_cloning_golden_gate.py; here it is about what
the dialog offers, what it puts on the primer list and which file it makes. The vector is
the ring of that test: ``TACT`` + backbone + ``AATG`` between two sites of BsaI that point
out of it, so its overhangs are ``TACT`` and ``AATG``.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from PySide6.QtWidgets import QFileDialog, QMessageBox

from core.io import read_file, write_file
from core.model import SequenceRecord, Topology, reverse_complement
from gui.golden_gate_dialog import GoldenGateDialog
from gui.main_window import MainWindow

BACKBONE = "CCTGCAGGTCGACTCTAGAGGATCCCCGGGTACCGAGCTCGAATTCACTGGCCGTCGTTTT"
DROPOUT = "ATATCGCGATATCGCGATAT"
INSERT1 = (
    "ATGAAACTGACCGTTAAAGGTCAAGACCTGAACGAAGTTTTCAAACTGGCTGGTAAAGAA"
    "GTTGCTGAAGCTCTGGGTATCGACCTGAAAGCTGTTGACGCTACCGTTGAAAAACTGGAA"
    "GCTCTGGGTATCAAAGTTACCGTTGACGAAGCTAAAGAACTGATCGACAAAGTTAAAGCT"
)
INSERT2 = (
    "ATGTCTAAAGGTGAAGAACTGTTCACCGGTGTTGTTCCAATCCTGGTTGAACTGGACGGT"
    "GACGTTAACGGTCACAAATTCTCTGTTTCTGGTGAAGGTGAAGGTGACGCTACCTACGGT"
    "AAACTGACCCTGAAATTCATCTGCACCACCGGTAAACTGCCAGTTCCATGGCCAACCCTG"
)
BSAI = "GGTCTC"


def _write(path: Path, name: str, sequence: str, topology: Topology = Topology.LINEAR) -> Path:
    write_file([SequenceRecord(name, sequence, topology)], path)
    return path


@pytest.fixture
def gg(window: MainWindow, tmp_path: Path) -> MainWindow:
    """pDest, gfp and mcherry open, in this order; the last one is shown."""
    window.primer_library.set_path(tmp_path / "Primers.fasta")
    ring = "TACT" + BACKBONE + "AATG" + "A" + reverse_complement(BSAI) + DROPOUT + BSAI + "A"
    for name, sequence, topology in (
        ("pDest", ring, Topology.CIRCULAR),
        ("gfp", INSERT1, Topology.LINEAR),
        ("mcherry", INSERT2, Topology.LINEAR),
    ):
        assert window.open_path(_write(tmp_path / f"{name}.gb", name, sequence, topology))
    window.selection.clear()
    return window


def _dialog(window: MainWindow) -> GoldenGateDialog:
    dialog = GoldenGateDialog(window.primer_planner, window)
    window.may_discard_changes = lambda: True
    return dialog


def _choose(combo, text: str) -> None:
    combo.setCurrentIndex(combo.findText(text))


def _go_to_construct(dialog: GoldenGateDialog) -> None:
    while dialog.current_step() < dialog.PAIRS:  # the last step on the way is the design
        before = dialog.current_step()
        dialog.next_step()
        assert dialog.current_step() > before, dialog.message.text()
    dialog.next_step()
    assert dialog.current_step() == dialog.CONSTRUCT


def test_the_menu_offers_it_wherever_a_sequence_is_shown(gg: MainWindow) -> None:
    planner = gg.primer_planner
    menu = next(a.menu() for a in gg.menuBar().actions() if a.text() == "&Cloning")
    assert planner.golden_gate_action in menu.actions()
    assert planner.golden_gate_action.isEnabled()  # no region is needed, unlike the others
    assert not planner.restriction_action.isEnabled()
    gg.show_start_page()
    planner.update_actions()
    assert not planner.golden_gate_action.isEnabled()


def test_only_enzymes_that_can_do_golden_gate_are_offered(gg: MainWindow) -> None:
    dialog = _dialog(gg)
    names = [dialog.enzyme_combo.itemText(i) for i in range(dialog.enzyme_combo.count())]
    assert {"BsaI", "BbsI", "SapI"} <= set(names)
    assert "EcoRI" not in names
    assert dialog.enzyme_combo.currentText() == "BsaI"


def test_the_vector_says_where_the_parts_join(gg: MainWindow) -> None:
    dialog = _dialog(gg)
    assert dialog.vector_combo.currentText() == "pDest"
    assert "TACT" in dialog.vector_note.text() and "AATG" in dialog.vector_note.text()
    assert dialog.vector_part.sequence == "TACT" + BACKBONE + "AATG"


def test_a_vector_that_is_no_ring_is_refused(gg: MainWindow) -> None:
    dialog = _dialog(gg)
    _choose(dialog.vector_combo, "gfp")
    assert dialog.vector_part is None
    assert "must be a ring" in dialog.vector_note.text()
    dialog.next_step()
    assert dialog.current_step() == dialog.VECTOR
    assert "must be a ring" in dialog.message.text()


def test_one_part_makes_the_ring_and_a_file(gg: MainWindow, tmp_path: Path, monkeypatch) -> None:
    dialog = _dialog(gg)
    dialog.next_step()
    (row,) = dialog.part_rows
    assert row.source.currentText() == "mcherry"  # the record shown
    _choose(row.source, "gfp")
    assert row.name_edit.text() == "gfp"
    # The part starts with the vector's right overhang and ends with its left one.
    assert (row.left_label.text(), row.right_edit.text()) == ("AATG", "TACT")
    assert row.right_edit.isReadOnly()
    assert dialog.parts_note.text() == ""
    _go_to_construct(dialog)

    assert dialog.plan.problems == ()
    assert [dialog.construct_table.item(r, 0).text() for r in range(2)] == ["pDest", "gfp"]
    assert dialog.next_button.isEnabled()
    dialog.finish()  # no name yet
    assert dialog.isVisible() is False and dialog.result() == 0
    assert "name" in dialog.message.text()

    target = tmp_path / "pDest-GFP.gb"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: (str(target), ""))
    dialog.name_edit.setText("pDest-GFP")
    dialog.next_step()
    assert dialog.result() == 1
    record = read_file(target).records[0]
    assert record.name == "pDest-GFP" and record.is_circular
    assert record.sequence == "TACT" + BACKBONE + "AATG" + INSERT1
    assert gg.current_record.sequence == record.sequence  # opened in a tab of its own
    assert gg.document.path == target


def test_two_parts_join_by_the_overhang_between_them(gg: MainWindow, tmp_path: Path, monkeypatch):
    dialog = _dialog(gg)
    dialog.next_step()
    _choose(dialog.part_rows[0].source, "gfp")
    dialog.add_part_button.click()
    first, second = dialog.part_rows
    assert first.right_edit.text() == "" and not first.right_edit.isReadOnly()
    _choose(second.source, "mcherry")
    first.right_edit.setText("gctt")
    first.right_edit.textEdited.emit("gctt")
    assert second.left_label.text() == "GCTT"
    assert (second.right_edit.text(), second.right_edit.isReadOnly()) == ("TACT", True)
    assert dialog.parts_note.text() == ""
    _go_to_construct(dialog)

    target = tmp_path / "two.gb"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: (str(target), ""))
    dialog.name_edit.setText("two")
    dialog.next_step()
    expected = "TACT" + BACKBONE + "AATG" + INSERT1 + "GCTT" + INSERT2
    assert read_file(target).records[0].sequence == expected
    assert [dialog.construct_table.item(r, 0).text() for r in range(3)] == [
        "pDest",
        "gfp",
        "mcherry",
    ]


def test_overhangs_that_would_mispair_stop_the_dialog(gg: MainWindow) -> None:
    dialog = _dialog(gg)
    dialog.next_step()
    _choose(dialog.part_rows[0].source, "gfp")
    dialog.add_part_button.click()
    first = dialog.part_rows[0]
    first.right_edit.setText("AATG")  # the vector's own overhang
    first.right_edit.textEdited.emit("AATG")
    assert "the same overhang" in dialog.parts_note.text()
    dialog.next_step()
    assert dialog.current_step() == dialog.PARTS
    assert "the same overhang" in dialog.message.text()
    first.right_edit.setText("GC")  # too short for BsaI
    dialog.next_step()
    assert dialog.current_step() == dialog.PARTS and "4 bases" in dialog.message.text()


def test_a_site_inside_a_part_is_a_warning_and_then_a_problem(gg: MainWindow, tmp_path: Path):
    broken = INSERT1 + BSAI + "AGCTC" + INSERT2
    assert gg.open_path(_write(tmp_path / "broken.gb", "broken", broken))
    dialog = _dialog(gg)
    dialog.next_step()
    assert "1 site(s) of BsaI inside it" in dialog.parts_note.text()
    _go_to_construct(dialog)  # a warning does not stop the design
    assert any("inside it" in problem for problem in dialog.plan.problems)
    assert not dialog.next_button.isEnabled()
    assert "inside it" in dialog.message.text()


def test_the_primers_go_to_the_list(gg: MainWindow) -> None:
    dialog = _dialog(gg)
    dialog.next_step()
    _choose(dialog.part_rows[0].source, "gfp")
    for _ in range(2):
        dialog.next_step()
    primers = dialog.primers()
    assert [primer.name for primer in primers] == ["gfp-F", "gfp-R"]
    assert BSAI in primers[0].sequence  # the site of the enzyme is in the tail
    dialog.add_to_list()
    assert [(p.name, p.sequence) for p in gg.primer_list()] == [
        (p.name, p.sequence) for p in primers
    ]
    assert not dialog.list_button.isEnabled()  # once is enough


def test_a_file_that_is_open_is_not_overwritten(gg: MainWindow, tmp_path: Path, monkeypatch):
    dialog = _dialog(gg)
    dialog.next_step()
    _choose(dialog.part_rows[0].source, "gfp")
    _go_to_construct(dialog)
    dialog.name_edit.setText("x")
    target = tmp_path / "gfp.gb"  # open in a tab
    before = target.read_bytes()
    shown = []
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: (str(target), ""))
    monkeypatch.setattr(QMessageBox, "critical", lambda *args: shown.append(args[2]))
    dialog.next_step()
    assert dialog.result() == 0
    assert target.read_bytes() == before
    assert "open in another tab" in shown[0]
