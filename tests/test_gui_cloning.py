"""The cloning primer dialogs in the main window (gui/cloning_dialogs.py).

The calculations themselves are checked in tests/test_cloning_primers.py; here it is
about what the dialogs offer, what they put on the primer list, and that the main window
only gains a menu whose actions follow what is shown.

pBR322 (J01749.1): tet is 86..1276, BamHI and SalI cut inside it, EcoRI and HindIII do
not (see tests/test_cloning_primers.py for where that comes from).
"""

from __future__ import annotations

from pathlib import Path

import pytest
from PySide6.QtWidgets import QApplication

from core.cloning.mutagenesis import ChangeKind, SilentGoal
from core.io import read_file
from core.model import reverse_complement
from gui.cloning_dialogs import (
    AssemblyPrimersDialog,
    MutagenesisDialog,
    RestrictionCloningDialog,
    region_text,
)
from gui.main_window import MainWindow

REFERENCE = Path(__file__).parent / "reference"
PBR322 = read_file(REFERENCE / "pBR322_J01749.1.gb").records[0].sequence
TET = (85, 1276)


@pytest.fixture
def pbr(window: MainWindow, tmp_path: Path) -> MainWindow:
    window.primer_library.set_path(tmp_path / "Primers.fasta")
    assert window.open_path(REFERENCE / "pBR322_J01749.1.gb")
    return window


def test_the_cloning_menu_follows_what_is_shown(window: MainWindow, pbr: MainWindow) -> None:
    planner = pbr.primer_planner
    menu = next(a.menu() for a in pbr.menuBar().actions() if a.text() == "&Cloning")
    assert planner.restriction_action in menu.actions()
    # Without a selection only mutagenesis can work; with one, all three.
    pbr.selection.clear()
    planner.update_actions()
    assert not planner.restriction_action.isEnabled()
    assert not planner.assembly_action.isEnabled()
    assert planner.mutagenesis_action.isEnabled()
    pbr.selection.select_range(*TET)
    planner.update_actions()
    assert planner.restriction_action.isEnabled()
    assert planner.assembly_action.isEnabled()


def test_vectors_come_from_the_open_files(pbr: MainWindow) -> None:
    choices = pbr.primer_planner.vector_choices()
    assert [name for name, _ in choices] == [PBR322 and pbr.current_record.name]
    assert choices[0][1].sequence == PBR322
    pbr.open_path(REFERENCE / "pUC19_L09137.2.gb")
    names = [name for name, _ in pbr.primer_planner.vector_choices()]
    assert len(names) == 2  # both open files are offered


def test_region_text() -> None:
    assert region_text((85, 1276)) == "86..1276"
    assert region_text(None) == "nothing selected"


# --- restriction ----------------------------------------------------------------------


def test_the_restriction_dialog_offers_only_enzymes_that_fit(pbr: MainWindow) -> None:
    pbr.selection.select_range(*TET)
    dialog = RestrictionCloningDialog(pbr.primer_planner, pbr)
    offered = [dialog.forward_combo.itemText(i) for i in range(dialog.forward_combo.count())]
    assert "EcoRI" in offered
    assert "BamHI" not in offered and "SalI" not in offered  # they cut the tet gene
    assert "fit" in dialog.enzyme_note.text()
    dialog.deleteLater()


def test_the_restriction_dialog_designs_and_adds_a_pair(pbr: MainWindow) -> None:
    pbr.selection.select_range(*TET)
    dialog = RestrictionCloningDialog(pbr.primer_planner, pbr)
    dialog.forward_combo.setCurrentIndex(dialog.forward_combo.findText("EcoRI"))
    dialog.reverse_combo.setCurrentIndex(dialog.reverse_combo.findText("HindIII"))
    dialog.run()
    assert dialog.table.rowCount() >= 1
    assert "GAATTC" in dialog.table.item(0, 0).text()
    assert "AAGCTT" in dialog.table.item(0, 2).text()
    assert dialog.table.item(0, 4).text() == "5' AATT / 5' AGCT"
    assert "one way round" in dialog.message.text()
    assert "intended" in dialog.details.toPlainText()
    dialog.name_edit.setText("tet")
    dialog.add_to_list()
    added = pbr.primer_library.primers()[-2:]
    assert [p.name for p in added] == ["tet-F", "tet-R"]
    assert added[0].sequence.startswith("TTTTTTGAATTC")
    assert "EcoRI/HindIII" in added[0].description
    dialog.copy()
    assert QApplication.clipboard().text().startswith("tet-F\t")
    dialog.deleteLater()


def test_the_steps_lead_to_the_pairs_and_keep_what_came_of_it(pbr: MainWindow) -> None:
    """Walking the steps, not calling run(): the footer still names the result."""
    pbr.selection.select_range(*TET)
    dialog = RestrictionCloningDialog(pbr.primer_planner, pbr)
    dialog.forward_combo.setCurrentIndex(dialog.forward_combo.findText("EcoRI"))
    dialog.reverse_combo.setCurrentIndex(dialog.reverse_combo.findText("HindIII"))
    for _ in range(3):  # Enzymes -> Vector -> Primers -> Design
        dialog.next_step()
    assert dialog.current_step() == dialog.PAIRS
    assert "one way round" in dialog.message.text()
    dialog.deleteLater()


def test_the_extra_bases_reach_the_primer(pbr: MainWindow) -> None:
    pbr.selection.select_range(*TET)
    dialog = RestrictionCloningDialog(pbr.primer_planner, pbr)
    dialog.forward_combo.setCurrentIndex(dialog.forward_combo.findText("EcoRI"))
    dialog.reverse_combo.setCurrentIndex(dialog.reverse_combo.findText("HindIII"))
    dialog.forward_extra.setValue(0)
    dialog.run()
    assert dialog.table.item(0, 0).text().startswith("GAATTCATG")
    dialog.deleteLater()


def test_a_vector_narrows_the_enzymes(pbr: MainWindow) -> None:
    pbr.selection.select_range(*TET)
    dialog = RestrictionCloningDialog(pbr.primer_planner, pbr)
    without = dialog.forward_combo.count()
    assert not dialog.vector_box.isEnabled()  # "Insert only" at first
    dialog.into_vector.setChecked(True)  # pBR322 itself is the only open sequence
    assert dialog.vector_box.isEnabled()  # the choice reaches the form
    with_vector = [dialog.forward_combo.itemText(i) for i in range(dialog.forward_combo.count())]
    assert len(with_vector) <= without
    # Every enzyme still offered cuts the vector exactly once.
    rated = {e.enzyme.name: e for e in dialog._rated}
    assert all(rated[name].vector_cuts == 1 for name in with_vector)
    dialog.deleteLater()


# --- assembly -------------------------------------------------------------------------


def test_the_assembly_dialog_builds_overlaps_from_the_vector(pbr: MainWindow) -> None:
    pbr.open_path(REFERENCE / "pUC19_L09137.2.gb")
    puc19 = pbr.current_record.sequence
    pbr.selection.select_range(*TET)  # the region of the file shown
    assert pbr.primer_planner.insert_region() == TET
    dialog = AssemblyPrimersDialog(pbr.primer_planner, pbr)
    # Use pUC19 as the vector, opened between 401 and 500.
    index = next(
        i
        for i, (_, record) in enumerate(pbr.primer_planner.vector_choices())
        if record.sequence == puc19
    )
    dialog.vector_box.combo.setCurrentIndex(index)
    dialog.vector_box.start_box.setValue(401)
    dialog.vector_box.end_box.setValue(500)
    dialog.overlap_box.setValue(25)
    dialog.run()
    assert dialog.table.rowCount() >= 1
    forward = dialog.table.item(0, 0).text()
    backbone = dialog.vector_box.backbone()
    assert forward.startswith(backbone[-25:])
    assert "Overlaps of 25 bases" in dialog.message.text()
    assert "Joins (vector | insert)" in dialog.details.toPlainText()
    dialog.name_edit.setText("ins")
    dialog.add_to_list()
    added = pbr.primer_library.primers()[-2:]
    assert [p.name for p in added] == ["ins-F", "ins-R"]
    assert added[1].sequence.startswith(reverse_complement(backbone[:25]))
    dialog.deleteLater()


def test_the_assembly_dialog_reports_a_vector_that_cannot_work(pbr: MainWindow) -> None:
    pbr.selection.select_range(*TET)
    dialog = AssemblyPrimersDialog(pbr.primer_planner, pbr)
    # Take out the whole vector but ten bases: the backbone is shorter than the overlap.
    dialog.vector_box.start_box.setValue(11)
    dialog.vector_box.end_box.setValue(len(PBR322))
    dialog.run()
    assert "shorter than the overlap" in dialog.message.text()
    assert dialog.table.rowCount() == 0
    dialog.deleteLater()


# --- mutagenesis ----------------------------------------------------------------------


def test_the_mutagenesis_dialog_designs_a_substitution(pbr: MainWindow) -> None:
    pbr.selection.select_range(1000, 1001)
    dialog = MutagenesisDialog(pbr.primer_planner, pbr)
    assert dialog.kind() is ChangeKind.SUBSTITUTION
    assert dialog.start_box.value() == 1001 and dialog.end_box.value() == 1001
    new_base = "A" if PBR322[1000] != "A" else "C"
    dialog.replacement_edit.setText(new_base)
    assert "before" in dialog.preview.toPlainText()
    dialog.run()
    assert dialog.table.rowCount() == 1
    assert dialog.table.item(0, 4).text() == ChangeKind.SUBSTITUTION.value
    assert dialog._selected().result == PBR322[:1000] + new_base + PBR322[1001:]
    # The forward primer begins with the new base and the two primers meet there.
    forward = dialog.table.item(0, 0).text()
    assert forward.startswith(new_base)
    dialog.name_edit.setText("mut")
    dialog.add_to_list()
    assert [p.name for p in pbr.primer_library.primers()[-2:]] == ["mut-F", "mut-R"]
    dialog.deleteLater()


def test_the_mutagenesis_dialog_deletes_and_inserts(pbr: MainWindow) -> None:
    pbr.selection.select_range(1000, 1030)
    dialog = MutagenesisDialog(pbr.primer_planner, pbr)
    dialog.kind_combo.setCurrentIndex(dialog.kind_combo.findData(ChangeKind.DELETION))
    assert not dialog.replacement_edit.isVisible()
    dialog.run()
    assert dialog.table.item(0, 4).text() == ChangeKind.DELETION.value
    assert len(dialog._selected().result) == len(PBR322) - 30
    dialog.kind_combo.setCurrentIndex(dialog.kind_combo.findData(ChangeKind.INSERTION))
    assert not dialog.end_box.isVisible()  # an insertion removes nothing
    dialog.start_box.setValue(1001)
    dialog.replacement_edit.setText("GGTACC")
    dialog.run()
    assert dialog.table.item(0, 4).text() == ChangeKind.INSERTION.value
    assert dialog._selected().result == PBR322[:1000] + "GGTACC" + PBR322[1000:]
    dialog.deleteLater()


def test_the_mutagenesis_dialog_reports_what_cannot_work(pbr: MainWindow) -> None:
    dialog = MutagenesisDialog(pbr.primer_planner, pbr)
    dialog.kind_combo.setCurrentIndex(dialog.kind_combo.findData(ChangeKind.INSERTION))
    dialog.start_box.setValue(1001)
    dialog.replacement_edit.setText("")
    assert "Nothing would change" in dialog.preview.toPlainText()
    dialog.run()
    assert dialog.table.rowCount() == 0
    assert not dialog._designs
    dialog.replacement_edit.setText("ACGTN")
    dialog.run()
    assert dialog.message.text()  # a degenerate base is refused, with a reason
    dialog.deleteLater()


# --- silent mutagenesis ----------------------------------------------------------------


def _silent(window: MainWindow, goal: SilentGoal, enzyme: str) -> MutagenesisDialog:
    dialog = MutagenesisDialog(window.primer_planner, window)
    dialog.kind_combo.setCurrentIndex(dialog.kind_combo.findData(goal))
    assert dialog.enzyme_combo.findText(enzyme) >= 0, "the enzyme is not in the selection"
    dialog.enzyme_combo.setCurrentIndex(dialog.enzyme_combo.findText(enzyme))
    return dialog


def test_the_mutagenesis_dialog_adds_a_site_silently(pbr: MainWindow) -> None:
    pbr.selection.select_range(118, 124)
    dialog = _silent(pbr, SilentGoal.ADD, "KpnI")
    assert dialog.replacement_edit.isHidden()  # there are no bases to type in
    assert not dialog.enzyme_combo.isHidden()
    assert "KpnI reads GGTACC" in dialog.preview.toPlainText()
    assert dialog.run()
    assert dialog.table.item(0, 4).text() == "1 base(s) changed"
    result = dialog._selected().result
    assert len(result) == len(PBR322)
    assert "GGTACC" in result[112:130] and "GGTACC" not in PBR322[112:130]
    dialog.name_edit.setText("kpn")
    dialog.add_to_list()
    added = pbr.primer_library.primers()[-2:]
    assert [primer.name for primer in added] == ["kpn-F", "kpn-R"]
    assert "silent mutagenesis" in added[0].description
    dialog.deleteLater()


def test_the_mutagenesis_dialog_removes_a_site_silently(pbr: MainWindow) -> None:
    pbr.selection.select_range(374, 380)  # the one BamHI site, inside the tet gene
    dialog = _silent(pbr, SilentGoal.REMOVE, "BamHI")
    assert dialog.run()
    assert dialog.table.rowCount() > 1  # several ways out, each with its own count
    assert dialog.table.item(0, 4).text() == "1 base(s) changed"
    assert "silent change" in dialog.message.text()
    dialog.table.selectRow(0)
    assert "Silent change at 379..379" in dialog.details.toPlainText()
    assert "GGATCC" not in dialog._selected().result
    assert dialog.what() == "silent mutagenesis"
    dialog.deleteLater()


def test_the_mutagenesis_dialog_reports_a_stretch_without_a_frame(pbr: MainWindow) -> None:
    pbr.selection.select_range(10, 30)  # in front of the tet gene, in no CDS at all
    dialog = _silent(pbr, SilentGoal.ADD, "KpnI")
    assert not dialog.run()
    assert "not inside a CDS" in dialog.message.text()
    assert dialog.table.rowCount() == 0
    dialog.deleteLater()


def test_cloning_dialogs_need_a_sequence(window: MainWindow) -> None:
    """On the start page there is nothing to design for."""
    planner = window.primer_planner
    planner.update_actions()
    assert not planner.mutagenesis_action.isEnabled()
    assert not planner.can_plan()
