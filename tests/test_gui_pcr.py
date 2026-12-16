"""The PCR simulation in the window (gui/pcr_dialog.py, pcr_commands.py) and its lanes on the
gel of the digest tab (gui/tabs/digest.py).

What the primers make is checked in tests/test_cloning_pcr.py, the scale of the gel in
tests/test_gui_gel.py; here it is about what the dialog offers, shows and hands to the window,
and that a PCR lane is one more lane of the gel. The template is the one of the core tests:
300 random bases that no primer binds twice.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from PySide6.QtCore import QLocale

from core.analysis.polymerase import STANDARD_PROFILE
from core.analysis.primer import melting_temperature
from core.io import FileFormat, write_file
from core.model import Primer, SequenceRecord
from core.model.alphabet import reverse_complement
from gui.gel_layout import REFERENCE_MINUTES, GelRun
from gui.main_window import MainWindow
from gui.pcr_dialog import PcrDialog
from gui.tabs.digest import DigestTab
from tests.test_cloning_pcr import TEMPLATE

FORWARD_TAIL = "ACGGATCC"
REVERSE_TAIL = "CTGAATTCG"
FORWARD = FORWARD_TAIL + TEMPLATE[40:60]
REVERSE = REVERSE_TAIL + reverse_complement(TEMPLATE[230:250])
# 8 + (230 + 20 - 40) + 9, as in the core test of the overhang product.
PRODUCT = 227


@pytest.fixture
def templated(window: MainWindow, tmp_path: Path) -> MainWindow:
    """The window showing the template, with the primer list in a folder of its own."""
    window.primer_library.set_path(tmp_path / "Primers.fasta")
    path = tmp_path / "template.gb"
    write_file([SequenceRecord("template", TEMPLATE)], path, FileFormat.GENBANK)
    assert window.open_path(path)
    return window


def _digest_tab(window: MainWindow) -> DigestTab:
    return next(tab for tab in window.task_tabs if isinstance(tab, DigestTab))


def _dialog(window: MainWindow, first: str, second: str) -> PcrDialog:
    dialog = PcrDialog(window)
    dialog.first_combo.setEditText(first)
    dialog.second_combo.setEditText(second)
    dialog.simulate()
    return dialog


def test_the_command_is_in_the_cloning_menu_and_needs_a_file(window: MainWindow) -> None:
    menu = next(a.menu() for a in window.menuBar().actions() if a.text() == "&Cloning")
    assert window.pcr_action in menu.actions()
    assert not window.pcr_action.isEnabled()
    assert any(entry.action is window.pcr_action for entry in window.commands.entries())
    assert window.commands.shortcut_clashes() == {}


def test_a_pcr_lane_runs_on_the_gel_next_to_the_digests(templated: MainWindow) -> None:
    templated.add_pcr_lane(Primer("F", FORWARD), Primer("R", REVERSE))
    tab = _digest_tab(templated)
    assert templated._shown_task is tab
    assert tab.lanes == []
    lane = next(lane for lane in tab.gel.lanes if lane.title == "PCR F + R")
    assert lane.sizes == (PRODUCT,)
    assert tab.lane_list.count() == 1
    # The lane is chosen, it is not a digest: the lane commands know the difference.
    assert tab.current_lane() is None
    assert tab.current_pcr_lane() == 0
    assert templated.remove_lane_action.isEnabled()
    assert not templated.edit_lane_action.isEnabled()
    assert tab.pcr_text(tab.pcr_results[0]).startswith(f"{PRODUCT} bp, with overhangs of 8 bases")
    # Its products take the place of the fragments, and a digest brings the table back.
    assert not tab.pcr_label.isHidden() and tab.fragment_view.isHidden()
    assert tab.pcr_label.text() == tab.pcr_text(tab.pcr_results[0])
    tab.add_lane([])
    assert tab.pcr_label.isHidden() and not tab.fragment_view.isHidden()


def test_a_pair_that_makes_nothing_is_a_lane_without_bands_that_says_why(
    templated: MainWindow,
) -> None:
    templated.add_pcr_lane(Primer("F", FORWARD), Primer("same", FORWARD))
    tab = _digest_tab(templated)
    assert [lane.summary() for lane in tab.gel.lanes if lane.title.startswith("PCR")] == [
        "no bands"
    ]
    assert tab.pcr_results[0].problems


def test_a_pcr_lane_is_taken_off_again(templated: MainWindow) -> None:
    templated.add_pcr_lane(Primer("F", FORWARD), Primer("R", REVERSE))
    tab = _digest_tab(templated)
    tab.remove_current_lane()
    assert tab.pcr_lanes == []
    assert tab.lane_list.count() == 0
    assert all(not lane.title.startswith("PCR") for lane in tab.gel.lanes)


def test_a_second_pair_uses_the_same_tab(templated: MainWindow) -> None:
    templated.add_pcr_lane(Primer("F", FORWARD), Primer("R", REVERSE))
    templated.show_source(_digest_tab(templated))
    templated.add_pcr_lane(Primer("F", FORWARD), Primer("R2", REVERSE))
    assert len([tab for tab in templated.task_tabs if isinstance(tab, DigestTab)]) == 1
    assert len(_digest_tab(templated).pcr_lanes) == 2


def test_agarose_and_run_time_set_the_scale_of_the_gel(templated: MainWindow) -> None:
    templated.add_pcr_lane(Primer("F", FORWARD), Primer("R", REVERSE))
    tab = _digest_tab(templated)
    assert tab.run() is None
    assert not tab.minutes_box.isEnabled()
    tab.agarose_box.setValue(1.5)
    assert tab.run() == GelRun(1.5, REFERENCE_MINUTES)
    assert tab.minutes_box.isEnabled()
    tab.minutes_box.setValue(90)
    assert tab.run() == GelRun(1.5, 90)
    assert tab.gel._run == GelRun(1.5, 90)
    assert f"{QLocale().toString(1.5, 'f', 1)} % agarose, 90 min" in tab.gel._subtitle
    # Back below the least agarose there is data for: the scale follows the bands again.
    tab.agarose_box.setValue(tab.agarose_box.minimum())
    assert tab.run() is None
    assert tab.gel._run is None


def test_the_dialog_lists_the_product_with_its_overhangs(templated: MainWindow) -> None:
    dialog = _dialog(templated, FORWARD, REVERSE)
    table = dialog.products_table
    assert table.rowCount() == 1
    row = [table.item(0, column).text() for column in range(table.columnCount())]
    assert row[0] == QLocale().toString(PRODUCT)
    assert row[2] == FORWARD_TAIL
    assert row[4] == REVERSE_TAIL
    assert row[5] == "41..250"
    assert dialog.chosen() is dialog.result.products[0]
    assert dialog.advice_label.text() == ""


def test_primers_come_from_the_list_by_name(templated: MainWindow) -> None:
    templated.add_primers([Primer("fwd", FORWARD), Primer("rev", REVERSE)])
    dialog = PcrDialog(templated)
    dialog.first_combo.setCurrentIndex(0)
    dialog.second_combo.setCurrentIndex(1)
    dialog.simulate()
    product = dialog.chosen()
    assert (product.forward.name, product.reverse.name) == ("fwd", "rev")


def test_no_product_is_said_in_words_not_by_an_empty_table(templated: MainWindow) -> None:
    dialog = _dialog(templated, FORWARD, TEMPLATE[100:120])
    assert dialog.products_table.rowCount() == 0
    assert dialog.advice_label.text()


def test_a_text_that_is_no_primer_is_a_warning_in_the_footer(templated: MainWindow) -> None:
    dialog = _dialog(templated, "not a primer", REVERSE)
    assert dialog.products_table.rowCount() == 0
    assert dialog.result is None
    assert dialog.message.text()


def test_without_the_second_primer_the_dialog_asks_for_it(templated: MainWindow) -> None:
    dialog = _dialog(templated, FORWARD, "")
    assert dialog.result is None
    assert dialog.advice_label.text()
    dialog.add_to_gel()
    assert not any(isinstance(tab, DigestTab) for tab in templated.task_tabs)


def test_add_to_gel_closes_the_dialog_and_shows_the_lane(templated: MainWindow) -> None:
    dialog = _dialog(templated, FORWARD, REVERSE)
    dialog.add_to_gel()
    assert dialog.result is not None
    assert _digest_tab(templated).pcr_lanes[0][0].sequence == FORWARD


def test_create_record_hands_the_chosen_product_to_the_window(
    templated: MainWindow, monkeypatch
) -> None:
    made: list[SequenceRecord] = []
    monkeypatch.setattr(templated, "open_construct", lambda record: made.append(record) or True)
    dialog = _dialog(templated, FORWARD, REVERSE)
    dialog.finish()
    assert len(made) == 1
    assert made[0].sequence == FORWARD_TAIL + TEMPLATE[40:250] + reverse_complement(REVERSE_TAIL)


def test_a_lane_without_a_shown_file_says_so(window: MainWindow) -> None:
    window.add_pcr_lane(Primer("F", FORWARD), Primer("R", REVERSE))
    assert window.statusBar().currentMessage()
    assert not window.task_tabs


def test_the_dialog_shows_the_program_of_the_profile_for_the_chosen_product(
    templated: MainWindow,
) -> None:
    templated.set_polymerase_profile("Q5 High-Fidelity")
    profile = templated.polymerase_profile
    dialog = _dialog(templated, FORWARD, REVERSE)
    lines = dialog.program_pane.toPlainText().splitlines()
    assert profile.name in lines[0]
    assert QLocale().toString(PRODUCT) in lines[0]
    # The Ta is the one of the annealed parts, not of the primers with their tails.
    annealed = [FORWARD[len(FORWARD_TAIL) :], REVERSE[len(REVERSE_TAIL) :]]
    tms = [melting_temperature(part, templated.primer_conditions) for part in annealed]
    expected = profile.suggest_annealing(*tms).temperature
    assert expected is not None
    annealing = next(line for line in lines if "°C" in line and line.strip().startswith("Anneal"))
    assert QLocale().toString(expected, "f", 0) in annealing
    # 20-30 s/kb of 227 bp, each rounded up to the second, and the note of the protocol.
    extension = next(line for line in lines if line.strip().startswith("Extension"))
    assert extension.endswith("5\u20137 s")
    assert "10 s/kb" in dialog.program_note.text()


def test_without_a_product_there_is_no_program(templated: MainWindow) -> None:
    dialog = _dialog(templated, FORWARD, FORWARD)
    assert dialog.products_table.rowCount() == 0
    assert dialog.program_pane.toPlainText() == ""
    assert dialog.program_note.text() == ""


def test_a_profile_without_a_protocol_shows_no_program(templated: MainWindow) -> None:
    templated.set_polymerase_profile(STANDARD_PROFILE)
    dialog = _dialog(templated, FORWARD, REVERSE)
    assert dialog.products_table.rowCount() == 1
    assert dialog.program_pane.toPlainText() == ""
    assert not dialog.program_pane.isVisible()


def test_a_degenerate_primer_leaves_the_range_of_the_protocol(templated: MainWindow) -> None:
    """A degenerate primer has no Tm, so the annealing step keeps the protocol's range."""
    templated.set_polymerase_profile("Q5 High-Fidelity")
    annealed = FORWARD[len(FORWARD_TAIL) :]
    degenerate = FORWARD_TAIL + annealed[:10] + ("R" if annealed[10] in "AG" else "Y")
    degenerate += annealed[11:]
    dialog = _dialog(templated, degenerate, REVERSE)
    assert dialog.products_table.rowCount() == 1
    lines = dialog.program_pane.toPlainText().splitlines()
    annealing = next(line for line in lines if line.strip().startswith("Anneal"))
    assert "50\u201372 °C" in annealing
