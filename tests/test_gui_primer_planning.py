"""Primer planning in the main window: designed pairs checked on the whole record, the
check in the properties, pairs for several regions, and sequencing primers.

pBR322 (J01749.1): tet is 86..1276, bla complement(3293..4153); the calculations are
checked in tests/test_primer_plan.py.
"""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import pytest
from PySide6.QtCore import QLocale, Qt
from PySide6.QtWidgets import QApplication, QDialog

from core.analysis.primer_check import PairCheck, SiteCheck
from core.analysis.sequencing_primers import WalkSettings
from core.io import read_file
from core.model import Location, Primer, Strand, reverse_complement
from gui.main_window import MainWindow
from gui.primer_dialogs import DesignDialog, PrimerPropertiesDialog
from gui.primer_plan_dialogs import (
    BatchDesignDialog,
    SequencingPrimersDialog,
    base_number,
    primer_table_text,
)

REFERENCE = Path(__file__).parent / "reference"
PBR322 = read_file(REFERENCE / "pBR322_J01749.1.gb").records[0].sequence
TET_F = PBR322[85:105]
TET_R = reverse_complement(PBR322[1256:1276])


@pytest.fixture
def pbr(window: MainWindow, tmp_path: Path) -> MainWindow:
    window.primer_library.set_path(tmp_path / "Primers.fasta")
    assert window.open_path(REFERENCE / "pBR322_J01749.1.gb")
    return window


def test_planning_needs_a_sequence(window: MainWindow) -> None:
    assert not window.sequencing_primers_action.isEnabled()
    assert not window.design_batch_action.isEnabled()
    assert window.primer_check(TET_F) is None


def test_planning_actions_are_in_the_primer_menu(pbr: MainWindow) -> None:
    assert pbr.sequencing_primers_action.isEnabled()
    assert pbr.design_batch_action.isEnabled()
    menu = next(a.menu() for a in pbr.menuBar().actions() if a.text() == "&Primers")
    assert pbr.design_batch_action in menu.actions()
    assert pbr.sequencing_primers_action in menu.actions()


def test_designed_pairs_come_with_their_check(pbr: MainWindow) -> None:
    pbr.selection.select_range(1000, 1500)
    design = pbr.design_primers()
    assert len(design.checks) == len(design.pairs)
    assert all(check.is_specific for check in design.checks)
    dialog = DesignDialog(
        "1001..1500",
        pbr.design_primers,
        pbr.add_designed_pair,
        pbr,
        conditions=pbr.primer_conditions,
    )
    dialog.run()
    assert dialog.table.item(0, 6).text() == "binds once, one product"
    details = dialog.details.toPlainText()
    assert "intended" in details and "only the intended one" in details
    dialog.deleteLater()


def test_the_check_of_a_primer_and_a_pair(pbr: MainWindow) -> None:
    single = pbr.primer_check(TET_F)
    assert isinstance(single, SiteCheck)
    assert single.intended.location == Location.simple(85, 105)
    pair = pbr.primer_check(TET_F, TET_R)
    assert isinstance(pair, PairCheck)
    assert [p.size for p in pair.products] == [1191]
    dialog = PrimerPropertiesDialog(
        TET_F,
        pbr.polymerase_profile,
        pbr.primer_report,
        pbr.primer_pair_structures,
        pbr,
        partner=TET_R,
        check=pbr.primer_check,
    )
    text = dialog.result.toPlainText()
    assert "On the sequence shown:" in text
    assert "First primer: binds once" in text
    assert "only the intended one" in text
    dialog.deleteLater()


def test_a_batch_for_two_features(pbr: MainWindow) -> None:
    dialog = BatchDesignDialog(pbr.primer_planner, pbr)
    names = [dialog.target_table.item(r, 0).text() for r in range(dialog.target_table.rowCount())]
    assert "tet" in names and "bla" in names
    dialog.set_checked(["bla", "ROP protein"])
    chosen = dialog.chosen_targets()
    assert {t.name for t in chosen} == {"bla", "ROP protein"}
    dialog.run()
    assert dialog.table.rowCount() == len(chosen)
    assert dialog.add_button.isEnabled()
    # A row shows its product in map and sequence.
    dialog.table.selectRow(0)
    assert pbr.selection.location is not None
    dialog.add_to_list()
    added = [p.name for p in pbr.primer_library.primers()]
    assert "bla-F" in added and "bla-R" in added
    dialog.copy()
    copied = QApplication.clipboard().text().splitlines()
    assert any(line.startswith("bla-F\t") for line in copied)
    dialog.deleteLater()


def test_the_batch_goes_through_its_steps(pbr: MainWindow) -> None:
    dialog = BatchDesignDialog(pbr.primer_planner, pbr)
    dialog.set_all_checked(False)
    dialog.next_step()  # nothing ticked: stays, and says why
    assert dialog.current_step() == dialog.CHOOSE
    assert "Tick the regions" in dialog.message.text()
    dialog.set_checked(["bla"])
    dialog.next_step()
    assert dialog.current_step() == dialog.SETTINGS
    assert dialog.next_button.text() == "Design"
    dialog.next_step()
    assert dialog.current_step() == dialog.RESULTS
    assert dialog.table.rowCount() == len(dialog.chosen_targets())
    assert dialog.add_button.text() == "Add to Primer List" and dialog.copy_button.isEnabled()
    dialog.next_step()  # adds the pairs and closes
    assert dialog.result() == QDialog.DialogCode.Accepted
    assert {"bla-F", "bla-R"} <= {p.name for p in pbr.primer_library.primers()}
    dialog.deleteLater()


def test_the_sequencing_primers_can_be_renamed_after_the_design(pbr: MainWindow) -> None:
    pbr.selection.select_range(1000, 1800)
    dialog = SequencingPrimersDialog(pbr.primer_planner, pbr)
    dialog.next_step()
    dialog.next_step()  # "Design"
    assert dialog.current_step() == dialog.RESULTS
    dialog.name_edit.setText("mine")
    assert dialog.table.item(0, 0).text() == "mine-F1"
    assert dialog.primers()[0].name == "mine-F1"
    dialog.deleteLater()


def test_the_batch_offers_the_selection_first(pbr: MainWindow) -> None:
    pbr.selection.select_range(2000, 2400)
    targets = pbr.primer_planner.batch_targets()
    assert targets[0][0].name == "selection"
    assert (targets[0][0].start, targets[0][0].end) == (2000, 2400)
    dialog = BatchDesignDialog(pbr.primer_planner, pbr)
    assert [t.name for t in dialog.chosen_targets()] == ["selection"]
    dialog.deleteLater()


def test_sequencing_primers_cover_the_whole_ring(pbr: MainWindow) -> None:
    dialog = SequencingPrimersDialog(pbr.primer_planner, pbr)
    assert dialog.whole_button.isChecked()
    dialog.name_edit.setText("pbr")
    dialog.run()
    assert dialog.table.rowCount() >= len(PBR322) // 700  # read once, the strands sharing it
    assert "without gaps" in dialog.summary_label.text()
    assert dialog.table.item(0, 0).text() == "pbr-F1"
    dialog.table.selectRow(0)
    assert pbr.selection.location is not None
    primers = dialog.primers()
    forward = [p for p in primers if "-F" in p.name]
    assert [p.name for p in forward] == [f"pbr-F{i}" for i in range(1, len(forward) + 1)]
    dialog.add_to_list()
    marks = {mark.name for mark in pbr.primer_sites()}
    assert {p.name for p in primers} <= marks
    dialog.deleteLater()


@pytest.mark.parametrize(
    ("end", "strands"),
    [(1800, {Strand.FORWARD}), (1801, {Strand.FORWARD, Strand.REVERSE})],
)
def test_regions_longer_than_a_read_get_both_strands(
    pbr: MainWindow, end: int, strands: set[Strand]
) -> None:
    pbr.selection.select_range(1000, end)  # the read length is 800
    dialog = SequencingPrimersDialog(pbr.primer_planner, pbr)
    assert dialog.selection_button.isChecked()
    dialog.run()
    plan = dialog._plans[0][1]
    assert plan.is_complete
    assert {p.strand for p in plan.primers} == strands
    dialog.deleteLater()


def test_a_feature_of_two_reads_gets_one_primer_per_end(pbr: MainWindow) -> None:
    pbr.selection.select_range(1000, 2000)
    dialog = SequencingPrimersDialog(pbr.primer_planner, pbr)
    assert dialog.overlap_box.value() == 100
    dialog.run()
    plan = dialog._plans[0][1]
    assert plan.is_complete and plan.single_strand == ()
    forward, reverse = (
        [p for p in plan.primers if p.strand is strand]
        for strand in (Strand.FORWARD, Strand.REVERSE)
    )
    assert len(forward) == 1 and len(reverse) == 1
    assert forward[0].three_prime_end <= 1000 <= 2000 <= reverse[0].three_prime_end
    dialog.deleteLater()


def test_sequencing_primers_for_features(pbr: MainWindow) -> None:
    dialog = SequencingPrimersDialog(pbr.primer_planner, pbr)
    dialog.features_button.setChecked(True)
    dialog.run()
    assert "Tick the features" in dialog.message.text()
    dialog.set_features_ticked(["ROP protein", "mobile_element"])
    assert not dialog.name_edit.isEnabled()
    dialog.run()
    assert [prefix for prefix, _ in dialog._plans] == ["ROP protein", "mobile_element"]
    rop, mobile = (plan for _, plan in dialog._plans)
    assert rop.is_complete and mobile.is_complete
    assert {p.strand for p in rop.primers} == {Strand.FORWARD}  # 192 bp, one read
    assert {p.strand for p in mobile.primers} == {Strand.FORWARD, Strand.REVERSE}  # 1214 bp
    names = [p.name for p in dialog.primers()]
    assert "ROP_protein-F1" in names and "mobile_element-R1" in names
    assert len(names) == len(rop.primers) + len(mobile.primers)
    assert dialog.summary_label.text().splitlines()[0].startswith("ROP protein: ")
    dialog.deleteLater()


def _answer(dialog: SequencingPrimersDialog, answer: bool) -> list[str]:
    """Answer the offer of recommended values with ``answer``; collects the questions."""
    asked: list[str] = []
    dialog._confirm = lambda text: asked.append(text) is None and answer  # type: ignore[method-assign]
    return asked


def test_walk_on_an_empty_circular_record_is_refused(
    pbr: MainWindow, monkeypatch: pytest.MonkeyPatch
) -> None:
    empty = replace(pbr.current_record, sequence="", features=())
    assert empty.is_circular
    monkeypatch.setattr(pbr.primer_planner, "record", lambda: empty)
    with pytest.raises(ValueError, match="empty"):
        pbr.primer_planner.design_sequencing(None)


def test_contradicting_walk_settings_are_reported(pbr: MainWindow) -> None:
    dialog = SequencingPrimersDialog(pbr.primer_planner, pbr)
    asked = _answer(dialog, False)
    dialog.max_spacing.setValue(900)
    dialog.run()
    assert len(asked) == 1
    assert "gaps" in dialog.message.text()
    assert dialog.table.rowCount() == 0
    dialog.deleteLater()
    with pytest.raises(ValueError):
        WalkSettings(max_spacing=900)


def test_contradicting_settings_can_be_put_right(pbr: MainWindow) -> None:
    dialog = SequencingPrimersDialog(pbr.primer_planner, pbr)
    asked = _answer(dialog, True)
    dialog.max_spacing.setValue(900)
    dialog.settings_box.opt_tm.setValue(58.0)  # works, so it stays
    dialog.run()
    assert len(asked) == 1
    assert "900 bp → 700 bp" in asked[0] and "Tm" not in asked[0]
    assert dialog.max_spacing.value() == 700
    assert dialog.settings_box.opt_tm.value() == 58.0
    assert dialog._plans[0][1].is_complete
    dialog.deleteLater()


def test_settings_that_find_no_primers_can_be_put_right(pbr: MainWindow) -> None:
    dialog = SequencingPrimersDialog(pbr.primer_planner, pbr)
    asked = _answer(dialog, True)
    for box, value in ((dialog.settings_box.max_tm, 85.0), (dialog.settings_box.opt_tm, 84.0)):
        box.setValue(value)
    dialog.settings_box.min_tm.setValue(83.0)
    dialog.run()
    assert len(asked) == 1 and "gaps" in asked[0]
    assert dialog.settings_box.min_tm.value() == WalkSettings().design.min_tm
    assert dialog._plans[0][1].is_complete
    dialog.deleteLater()


def test_working_settings_are_not_questioned(pbr: MainWindow) -> None:
    dialog = SequencingPrimersDialog(pbr.primer_planner, pbr)
    asked = _answer(dialog, True)
    dialog.read_box.setValue(1000)
    dialog.run()
    assert asked == [] and dialog.read_box.value() == 1000
    dialog.deleteLater()


def test_numbers_shown_for_three_prime_ends() -> None:
    # Forward: the base before the position; reverse: the base after it; 1-based.
    assert base_number(105, Strand.FORWARD, 4361, False) == 105
    assert base_number(1256, Strand.REVERSE, 4361, False) == 1257
    assert base_number(4361, Strand.REVERSE, 4361, True) == 1
    assert primer_table_text([Primer("a", "ACGT")]) == "a\tACGT\n"


def test_targets_are_ticked_by_hand(pbr: MainWindow) -> None:
    dialog = BatchDesignDialog(pbr.primer_planner, pbr)
    dialog.set_all_checked(True)
    assert len(dialog.chosen_targets()) == dialog.target_table.rowCount()
    dialog.target_table.item(0, 0).setCheckState(Qt.CheckState.Unchecked)
    assert len(dialog.chosen_targets()) == dialog.target_table.rowCount() - 1
    dialog.set_all_checked(False)
    dialog.run()
    assert "Tick the regions" in dialog.message.text()
    dialog.deleteLater()


def _seq_dialog(pbr: MainWindow, stock: list[Primer], name: str = "pbr"):
    pbr.add_primers(stock)
    pbr.selection.select_range(1000, 1800)  # one read long: forward only
    dialog = SequencingPrimersDialog(pbr.primer_planner, pbr)
    dialog.name_edit.setText(name)
    dialog.run()
    return dialog


def test_the_sequencing_report_tells_the_list_from_the_order(pbr: MainWindow) -> None:
    stock = Primer("M13-like", PBR322[880:900], "from the freezer")
    dialog = _seq_dialog(pbr, [stock])
    plan = dialog._plans[0][1]
    assert plan is not None and plan.primers[0].existing is not None
    assert dialog.table.horizontalHeaderItem(2).text() == "Primer"
    assert dialog.table.item(0, 0).text() == "M13-like"  # its own name from the list
    assert dialog.table.item(0, 2).text() == "in your list"
    assert dialog.table.item(1, 2).text() == "to order"
    assert dialog.table.item(1, 0).text() == "pbr-F1"  # numbering covers the new ones only
    assert "1 are in your primer list" in dialog.summary_label.text()
    dialog.deleteLater()


def test_copy_and_add_leave_out_the_primers_of_the_list(pbr: MainWindow) -> None:
    stock = Primer("M13-like", PBR322[880:900])
    dialog = _seq_dialog(pbr, [stock])
    plan = dialog._plans[0][1]
    ordered = dialog.primers()
    assert [p.name for p in ordered] == [f"pbr-F{i}" for i in range(1, len(plan.primers))]
    assert all(p.sequence != stock.sequence for p in ordered)
    dialog.copy()
    text = QApplication.clipboard().text()
    assert text == primer_table_text(ordered)
    assert "M13-like" not in text and stock.sequence not in text
    assert f"Copied {len(ordered)} primers to order" in dialog.message.text()
    assert "1 primers from your list are not included" in dialog.message.text()
    before = len(pbr.primer_library.primers())
    dialog.add_to_list()
    assert len(pbr.primer_library.primers()) == before + len(ordered)  # no duplicate
    assert "not added again" in dialog.message.text()
    assert [p.name for p in pbr.primer_library.primers()].count("M13-like") == 1
    dialog.deleteLater()


def test_a_list_that_covers_everything_leaves_nothing_to_copy(pbr: MainWindow) -> None:
    first = _seq_dialog(pbr, [])
    stock = [Primer(f"s{i}", p.primer.sequence) for i, p in enumerate(first._plans[0][1].primers)]
    first.deleteLater()
    dialog = _seq_dialog(pbr, stock)
    assert dialog._plans[0][1].to_order == ()
    assert not dialog.copy_button.isEnabled() and not dialog.add_button.isEnabled()
    assert dialog.primers() == []
    assert "0 have to be ordered" in dialog.summary_label.text()
    dialog.deleteLater()


def test_the_list_can_be_switched_off(pbr: MainWindow) -> None:
    stock = Primer("M13-like", PBR322[880:900])
    pbr.add_primers([stock])
    pbr.selection.select_range(1000, 1800)
    dialog = SequencingPrimersDialog(pbr.primer_planner, pbr)
    dialog.use_list_box.setChecked(False)
    dialog.run()
    assert dialog._plans[0][1].from_list == ()
    assert pbr.primer_planner.walk_uses_primer_list is False
    dialog.deleteLater()


def test_a_designed_pair_comes_with_the_pcr_program(pbr: MainWindow) -> None:
    pbr.set_polymerase_profile("Q5 High-Fidelity")
    pbr.selection.select_range(1000, 1500)
    dialog = DesignDialog(
        "1001..1500",
        pbr.design_primers,
        pbr.add_designed_pair,
        pbr,
        annealing=pbr.pair_annealing,
        conditions=pbr.primer_conditions,
        profile=pbr.polymerase_profile,
    )
    dialog.run()
    pair = dialog.selected_pair()
    assert pair is not None
    details = dialog.details.toPlainText()
    # The check of the pair stays, the program of the profile comes after it.
    assert "only the intended one" in details
    assert "PCR program (Q5 High-Fidelity" in details
    suggested = pbr.pair_annealing(pair).temperature
    assert suggested is not None
    assert QLocale().toString(suggested, "f", 0) in details
    assert "98 °C" in details and "25\u201335 cycles" in details
    dialog.deleteLater()
