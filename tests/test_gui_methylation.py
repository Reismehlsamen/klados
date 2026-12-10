"""Dam/Dcm methylation in the main window: the setting, marked sites, counts, digest.

Which sites are blocked is checked against REBASE in tests/test_methylation.py; here the
sequence has one XbaI site that a GATC overlaps (TCTAGATC, blocked by Dam: REBASE
msbuffmoretabs.txt), one free XbaI site and one EcoRI site.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from PySide6.QtCore import QCoreApplication, QEvent
from PySide6.QtWidgets import QWidget

from core.analysis import RecordKind, rebase_enzymes
from gui.enzyme_table import EnzymeTableModel
from gui.enzymes import CutFilter
from gui.main_window import MainWindow
from gui.settings import DEFAULT_METHYLATION, methylation, settings
from gui.settings_dialog import SettingsDialog

FLANK = "A" * 30
SEQUENCE = FLANK + "TCTAGATC" + FLANK + "TCTAGA" + FLANK + "GAATTC" + FLANK


@pytest.fixture
def methylated(window: MainWindow, tmp_path: Path) -> MainWindow:
    path = tmp_path / "xbai.fasta"
    path.write_text(f">two_xbai\n{SEQUENCE}\n", encoding="utf-8")
    assert window.open_path(path)
    window.set_record_kind(0, RecordKind.SEQUENCE)
    window.set_cut_filter(CutFilter.ALL)
    return window


@pytest.fixture
def holder(qapp):
    widget = QWidget()
    yield widget
    widget.deleteLater()
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)


def _xbai_cuts(window: MainWindow):
    return [cut for cut in window.shown_cut_sites() if cut.enzyme.name == "XbaI"]


def _cuts_text(window: MainWindow, name: str) -> str:
    model = window.enzyme_model
    row = model.row_of(name)
    assert row is not None, f"{name} is not listed"
    return model.data(model.index(row, EnzymeTableModel.COLUMN_CUTS))


def test_dam_and_dcm_are_assumed_by_default(methylated: MainWindow) -> None:
    assert methylated.methylation == DEFAULT_METHYLATION == frozenset({"Dam", "Dcm"})
    cuts = _xbai_cuts(methylated)
    # Both sites stay shown; the one inside TCTAGATC is marked blocked by Dam.
    assert [cut.is_blocked for cut in cuts] == [True, False]
    assert "Dam" in cuts[0].methylation.reason
    assert _cuts_text(methylated, "XbaI") == "1 (+1 blocked)"
    assert _cuts_text(methylated, "EcoRI") == "1"
    assert methylated.map_view.cut_sites == methylated.sequence_view.cut_sites
    assert any(cut.is_blocked for cut in methylated.map_view.cut_sites)


def test_unique_cutters_count_only_cuts_that_happen(methylated: MainWindow) -> None:
    methylated.set_cut_filter(CutFilter.UNIQUE)
    assert methylated.enzyme_model.row_of("XbaI") is not None  # one effective cut
    methylated.set_methylation(set())
    assert methylated.enzyme_model.row_of("XbaI") is None  # two cuts now
    assert methylation() == frozenset()  # kept for the next session


def test_the_digest_leaves_blocked_sites_uncut(methylated: MainWindow) -> None:
    xbai = rebase_enzymes().get("XbaI")
    tab = methylated.open_task("digest", methylated.open_files.current)
    tab.set_lanes([(xbai,)])
    (result,) = tab.digests
    assert len(result.fragments) == 2
    assert [cut.enzyme.name for cut in result.blocked] == ["XbaI"]
    label = tab.blocked_label
    assert label.isVisibleTo(tab)
    assert "XbaI" in label.text() and "Dam" in label.text()

    methylated.set_methylation(set())
    (result,) = tab.digests
    assert len(result.fragments) == 3 and result.blocked == ()


def test_the_lane_dialog_counts_cuts_like_the_enzyme_table(methylated: MainWindow) -> None:
    # The enzyme dialog of the digest shows "cuts 1x" for XbaI, as the table and the
    # digest do; the blocked site is no cut.
    assert methylated.enzyme_cut_counts()["XbaI"] == 1
    assert methylated.enzyme_cut_counts()["EcoRI"] == 1
    methylated.set_methylation(set())
    assert methylated.enzyme_cut_counts()["XbaI"] == 2
    # A digest tab counts on its own record, also while the file is not shown.
    record = methylated.current_record
    methylated.show_start_page()
    assert methylated.enzyme_cut_counts() == {}
    assert methylated.analysis.enzyme_cut_counts(record)["XbaI"] == 2


def test_settings_dialog_has_an_enzyme_page(window: MainWindow, holder: QWidget) -> None:
    dialog = SettingsDialog(window.ladder_defaults(), [], holder, methylation=frozenset({"Dcm"}))
    assert dialog.methylation() == frozenset({"Dcm"})
    dialog.methylation_combo.setCurrentIndex(dialog.methylation_combo.findData(""))
    assert dialog.methylation() == frozenset()


def test_nonsense_in_the_settings_file_falls_back_to_dam_and_dcm(qapp) -> None:
    settings().setValue("enzymes/methylation", "CpG,EcoKI")
    assert methylation() == DEFAULT_METHYLATION
    settings().setValue("enzymes/methylation", "")
    assert methylation() == frozenset()


def test_the_digest_names_cuts_methylation_may_prevent(window: MainWindow, tmp_path: Path) -> None:
    # Acc65I (GGTACC) inside CCTGG: Dcm methylates the C of the site, which REBASE
    # (msbuffmoretabs.txt) lists as "some blocked" for Acc65I. The cut is made, and named.
    path = tmp_path / "acc65i.fasta"
    path.write_text(f">acc65i\n{FLANK}GGTACCTGG{FLANK}\n", encoding="utf-8")
    assert window.open_path(path)
    window.set_record_kind(0, RecordKind.SEQUENCE)
    acc65i = rebase_enzymes().get("Acc65I")
    tab = window.open_task("digest", window.open_files.current)
    tab.set_lanes([(acc65i,)])
    (result,) = tab.digests
    assert len(result.fragments) == 2 and result.blocked == ()
    assert [cut.enzyme.name for cut in result.uncertain_cuts] == ["Acc65I"]
    label = tab.blocked_label
    assert label.isVisibleTo(tab)
    assert "may prevent" in label.text() and "Acc65I" in label.text() and "Dcm" in label.text()
    assert "Not cut" not in label.text()

    window.set_methylation(set())
    (result,) = tab.digests
    assert result.uncertain_cuts == ()
    assert not tab.blocked_label.isVisibleTo(tab)
