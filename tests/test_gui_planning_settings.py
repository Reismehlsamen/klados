"""What the primer planning dialogs remember between sessions (gui/settings.py).

A second planner stands for the next session: it reads what the first one stored. Settings
that describe how to design stick; what one run chose (regions, enzymes, vector, the
change to make) does not.
"""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import pytest
from PySide6.QtCore import QSettings

from core.analysis.primer import DesignSettings
from core.analysis.sequencing_primers import WalkSettings
from gui import settings as store
from gui.cloning_dialogs import (
    AssemblyPrimersDialog,
    MutagenesisDialog,
    RestrictionCloningDialog,
)
from gui.main_window import MainWindow
from gui.primer_plan_dialogs import BatchDesignDialog, SequencingPrimersDialog
from gui.primer_planning import PrimerPlanner

REFERENCE = Path(__file__).parent / "reference"


@pytest.fixture
def pbr(window: MainWindow, tmp_path: Path) -> MainWindow:
    window.primer_library.set_path(tmp_path / "Primers.fasta")
    assert window.open_path(REFERENCE / "pBR322_J01749.1.gb")
    return window


def _next_session(window: MainWindow) -> PrimerPlanner:
    return PrimerPlanner(window)


def test_defaults_without_a_file() -> None:
    assert store.walk_settings() == WalkSettings(overlap=100)
    assert store.cloning_design_settings() == DesignSettings()
    assert store.batch_design_settings() == (DesignSettings(pairs=1), False)
    assert store.walk_uses_primer_list() is True
    assert store.assembly_overlap() == 20
    assert store.restriction_extra_bases() == (6, 6)


def test_the_walk_survives_the_session(pbr: MainWindow) -> None:
    pbr.selection.select_range(1000, 2500)
    dialog = SequencingPrimersDialog(pbr.primer_planner, pbr)
    dialog.min_spacing.setValue(300)
    dialog.max_spacing.setValue(400)
    dialog.skip_box.setValue(30)
    dialog.read_box.setValue(500)
    dialog.overlap_box.setValue(150)
    dialog.settings_box.opt_tm.setValue(61)
    dialog.use_list_box.setChecked(False)
    dialog.name_edit.setText("mine")
    dialog.run()
    dialog.deleteLater()
    later = _next_session(pbr)
    assert (later.walk_settings.min_spacing, later.walk_settings.max_spacing) == (300, 400)
    assert later.walk_settings.skip == 30 and later.walk_settings.read_length == 500
    assert later.walk_settings.overlap == 150
    assert later.walk_settings.design.opt_tm == 61
    assert later.walk_uses_primer_list is False
    # A new dialog starts from it; the region and the names are this run's own.
    pbr.selection.clear()
    fresh = SequencingPrimersDialog(later, pbr)
    assert fresh.min_spacing.value() == 300 and fresh.overlap_box.value() == 150
    assert not fresh.use_list_box.isChecked()
    assert fresh.whole_button.isChecked()
    assert fresh.name_edit.text() != "mine"
    fresh.deleteLater()


def test_the_batch_survives_the_session_but_not_its_regions(pbr: MainWindow) -> None:
    dialog = BatchDesignDialog(pbr.primer_planner, pbr)
    dialog.set_checked([dialog._targets[0][0].name])
    dialog.settings_box.exact_box.setChecked(True)
    dialog.settings_box.max_length.setValue(30)
    dialog.run()
    dialog.deleteLater()
    later = _next_session(pbr)
    assert later.batch_exact_ends is True
    assert later.batch_settings.max_length == 30 and later.batch_settings.pairs == 1
    fresh = BatchDesignDialog(later, pbr)
    assert fresh.settings_box.exact_box.isChecked()
    assert fresh.chosen_targets() == []  # nothing ticked: the choice was that run's
    fresh.deleteLater()


def test_the_cloning_dialogs_share_and_keep_their_settings(pbr: MainWindow) -> None:
    pbr.selection.select_range(85, 1276)
    planner = pbr.primer_planner
    assembly = AssemblyPrimersDialog(planner, pbr)
    assembly.settings_box.min_tm.setValue(55)
    assembly.overlap_box.setValue(25)
    assembly.run()
    assembly.deleteLater()
    later = _next_session(pbr)
    assert later.cloning_settings.min_tm == 55 and later.overlap == 25
    restriction = RestrictionCloningDialog(later, pbr)
    assert restriction.settings_box.min_tm.value() == 55  # the three dialogs share it
    restriction.forward_extra.setValue(4)
    restriction.reverse_extra.setValue(8)
    restriction.forward_combo.setCurrentIndex(0)
    restriction.reverse_combo.setCurrentIndex(1)
    restriction.run()
    restriction.deleteLater()
    assert store.restriction_extra_bases() == (4, 8)
    last = _next_session(pbr)
    assert last.restriction_extra == (4, 8)
    again = RestrictionCloningDialog(last, pbr)
    assert (again.forward_extra.value(), again.reverse_extra.value()) == (4, 8)
    assert again.forward_combo.currentIndex() == 0  # enzymes are offered afresh
    again.deleteLater()
    mutagenesis = MutagenesisDialog(last, pbr)
    assert mutagenesis.settings_box.min_tm.value() == 55
    mutagenesis.deleteLater()


def test_nonsense_in_the_file_gives_the_defaults() -> None:
    ini = QSettings(QSettings.Format.IniFormat, QSettings.Scope.UserScope, "Klados", "Klados")
    ini.setValue("primer_planning/sequencing/min_spacing", "many")
    ini.setValue("primer_planning/sequencing/min_length", "30")  # above opt_length: nonsense
    ini.setValue("primer_planning/cloning/min_tm", "70")  # above opt_tm
    ini.setValue("primer_planning/cloning/overlap", "5")
    ini.setValue("primer_planning/cloning/forward_extra_bases", "-3")
    ini.setValue("primer_planning/cloning/reverse_extra_bases", "x")
    walk = store.walk_settings()
    assert walk.min_spacing == WalkSettings().min_spacing
    assert walk.design == DesignSettings()
    assert store.cloning_design_settings() == DesignSettings()
    assert store.assembly_overlap() == 20
    assert store.restriction_extra_bases() == (6, 6)


@pytest.mark.parametrize(
    ("key", "value"), [("max_tm", "inf"), ("min_tm", "-inf"), ("opt_tm", "nan")]
)
def test_a_tm_that_is_no_finite_number_gives_the_defaults(key: str, value: str) -> None:
    # min <= opt <= max holds for an infinite outer bound, so that check alone lets it in.
    ini = QSettings(QSettings.Format.IniFormat, QSettings.Scope.UserScope, "Klados", "Klados")
    ini.setValue(f"primer_planning/cloning/{key}", value)
    assert store.cloning_design_settings() == DesignSettings()


def test_a_length_too_large_for_a_float_gives_the_defaults() -> None:
    ini = QSettings(QSettings.Format.IniFormat, QSettings.Scope.UserScope, "Klados", "Klados")
    ini.setValue("primer_planning/cloning/max_length", "1" + "0" * 400)
    assert store.cloning_design_settings() == DesignSettings()


def test_both_strands_off_is_not_kept() -> None:
    ini = QSettings(QSettings.Format.IniFormat, QSettings.Scope.UserScope, "Klados", "Klados")
    ini.setValue("primer_planning/sequencing/forward", "false")
    ini.setValue("primer_planning/sequencing/reverse", "false")
    ini.setValue("primer_planning/sequencing/max_spacing", "650")
    walk = store.walk_settings()
    assert walk.forward and walk.reverse  # the combination is refused as a whole
    assert walk.max_spacing == WalkSettings().max_spacing


def test_a_round_trip_of_the_design_settings() -> None:
    value = replace(
        DesignSettings(), min_length=19, opt_length=21, max_length=25, min_tm=56.5, flank=300
    )
    store.save_design_settings("probe", value)
    assert store.design_settings("probe") == value


def test_a_dialog_opens_at_the_size_it_was_closed_at(pbr: MainWindow) -> None:
    first = SequencingPrimersDialog(pbr.primer_planner, pbr)
    assert first.isSizeGripEnabled()
    first.resize(700, 650)
    first.done(0)  # closing stores the size of its kind
    again = SequencingPrimersDialog(pbr.primer_planner, pbr)
    assert (again.width(), again.height()) == (700, 650)
    other = BatchDesignDialog(pbr.primer_planner, pbr)  # each kind keeps its own
    assert (other.width(), other.height()) != (700, 650)
    # A size larger than the screen is cut to it.
    again.resize(5000, 5000)
    again.done(0)
    third = SequencingPrimersDialog(pbr.primer_planner, pbr)
    available = third.screen().availableSize()
    assert third.width() <= available.width() and third.height() <= available.height()
    for dialog in (first, again, other, third):
        dialog.deleteLater()
