"""Primers in the main window: the primer list, binding sites in map and sequence, the
primer dialogs and the settings.

Expected sites on pBR322 (J01749.1) are worked out by hand from the tet gene (86..1276),
as in tests/test_primer.py, which checks the calculations themselves.
"""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import pytest
from PySide6.QtCore import QEvent, QLocale, QPointF, Qt
from PySide6.QtGui import QMouseEvent
from PySide6.QtPrintSupport import QPrinter
from PySide6.QtWidgets import QWidget

from core.analysis import RecordKind
from core.analysis.polymerase import (
    ProfileError,
    built_in_profiles,
    copy_profile,
    read_profiles,
)
from core.analysis.primer import BindingRules, DesignSettings, melting_temperature
from core.io import read_file
from core.io.primers import read_primer_list
from core.model import Location, Primer, Strand, reverse_complement
from gui.main_window import MainWindow
from gui.map_view import MapMode
from gui.polymerase_dialogs import ProfileEditor, ProfilesDialog
from gui.primer_dialogs import (
    DesignDialog,
    PrimerDialog,
    PrimerPropertiesDialog,
    PrimerSettingsPage,
    report_text,
)
from gui.sequence_paint import primer_site_of_bar
from gui.settings import binding_rules, polymerase_profile_name, primer_sites_shown

REFERENCE = Path(__file__).parent / "reference"
PBR322 = read_file(REFERENCE / "pBR322_J01749.1.gb").records[0].sequence
TET_F = Primer("tet-F", PBR322[85:105], "start of tet")
TET_R = Primer("tet-R", reverse_complement(PBR322[1256:1276]))
NOWHERE = Primer("nowhere", "ACGATCGATCGTTTAGCGCGATTA")


@pytest.fixture
def pbr(window: MainWindow, tmp_path: Path) -> MainWindow:
    window.primer_library.set_path(tmp_path / "Primers.fasta")
    assert window.open_path(REFERENCE / "pBR322_J01749.1.gb")
    window.add_primers([TET_F, NOWHERE, TET_R])
    return window


def _click(widget: QWidget, point: QPointF) -> None:
    event = QMouseEvent(
        QEvent.Type.MouseButtonPress,
        point,
        widget.mapToGlobal(point),
        Qt.MouseButton.LeftButton,
        Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.NoModifier,
    )
    widget.mousePressEvent(event)


def test_the_primer_list_is_a_fasta_file_written_at_once(pbr: MainWindow) -> None:
    assert read_primer_list(pbr.primer_library.path).primers == (TET_F, NOWHERE, TET_R)
    pbr.remove_primers([1])
    assert read_primer_list(pbr.primer_library.path).primers == (TET_F, TET_R)
    pbr.replace_primer(0, Primer("tet-F2", TET_F.sequence))
    assert [p.name for p in pbr.primer_library.primers()] == ["tet-F2", "tet-R"]


def test_binding_primers_are_listed_with_their_sites(pbr: MainWindow) -> None:
    model = pbr.primer_model
    assert [model.primer(row).name for row in range(model.rowCount())] == ["tet-F", "tet-R"]
    assert pbr.primers_panel.info_label.text() == "3"  # the tab counts like the others
    pbr.tool_panel.set_current("primers")
    assert "2 of 3 primers in the list bind" in pbr.tool_panel.legend_label.text()
    sites = {mark.name: mark.site for mark in pbr.primer_sites()}
    assert sites["tet-F"].location == Location.simple(85, 105)
    assert sites["tet-R"].location == Location.simple(1256, 1276, Strand.REVERSE)
    assert model.data(model.index(0, model.COLUMN_SITES)) == "→ 105"
    assert model.data(model.index(1, model.COLUMN_SITES)) == f"\u2190 {QLocale().toString(1256)}"
    pbr.set_primer_filter(False)
    assert model.rowCount() == 3
    assert model.data(model.index(1, model.COLUMN_SITES)) == "\u2013"


def test_sites_are_drawn_in_map_and_sequence(pbr: MainWindow) -> None:
    assert pbr.show_primers_action.isChecked()
    assert len(pbr.map_view.primer_sites) == 2
    assert len(pbr.sequence_view.primer_sites) == 2
    layout = pbr.sequence_view.layout_
    row = layout.row_of(90)
    shown = [primer_site_of_bar(bar.feature_index) for bar in layout.bars(row)]
    assert 0 in shown
    pbr.set_primer_sites_shown(False)
    assert pbr.map_view.primer_sites == () and pbr.sequence_view.primer_sites == ()
    assert not primer_sites_shown()


@pytest.mark.parametrize("mode", [MapMode.CIRCULAR, MapMode.LINEAR])
def test_clicking_a_primer_arrow_selects_its_site(pbr: MainWindow, mode: MapMode) -> None:
    pbr.set_map_mode(mode)
    points = pbr.map_view.primer_site_points()
    assert {index for index, _ in points} == {0, 1}
    index, point = points[0]
    assert pbr.map_view.primer_site_at(point) == index
    _click(pbr.map_view, point)
    assert pbr.selection.location == pbr.map_view.primer_sites[index].location


def test_a_site_becomes_a_primer_bind_feature_as_one_undo_step(pbr: MainWindow) -> None:
    before = len(pbr.current_record.features)
    mark = pbr.select_primer_site(0)
    assert mark is not None and mark.name == "tet-F"
    assert pbr.add_primer_site_action.isEnabled()
    pbr.add_primer_site_as_feature()
    feature = pbr.current_record.features[-1]
    assert len(pbr.current_record.features) == before + 1
    assert (feature.type, feature.label, feature.location) == (
        "primer_bind",
        "tet-F",
        Location.simple(85, 105),
    )
    pbr.undo_action.trigger()
    assert len(pbr.current_record.features) == before


def test_sites_follow_edits_of_the_record(pbr: MainWindow) -> None:
    pbr.selection.select_range(0, 10)
    pbr.delete_selection()
    sites = {mark.name: mark.site for mark in pbr.primer_sites()}
    assert sites["tet-F"].location == Location.simple(75, 95)
    # The views show the moved sites, not those of the record before the edit.
    assert pbr.map_view.primer_sites == pbr.sequence_view.primer_sites
    shown = [mark.site.location for mark in pbr.sequence_view.primer_sites]
    assert sites["tet-F"].location in shown


def test_the_polymerase_profile_sets_the_conditions_and_is_kept(pbr: MainWindow) -> None:
    assert pbr.polymerase_profile.name == "GoTaq Master Mix"
    model = pbr.primer_model
    before = model.data(model.index(0, model.COLUMN_TM))
    pbr.set_polymerase_profile("Q5 High-Fidelity")
    q5 = pbr.polymerases.get("Q5 High-Fidelity")
    assert pbr.primer_conditions == q5.conditions
    assert model.data(model.index(0, model.COLUMN_TM)) != before
    assert polymerase_profile_name() == "Q5 High-Fidelity"
    mark = pbr.primer_sites()[0]
    assert mark.tm == pytest.approx(melting_temperature(TET_F.sequence, q5.conditions))
    # A profile that has gone falls back to the standard one.
    pbr.set_polymerase_profile("no such polymerase")
    assert pbr.polymerase_profile.name == "GoTaq Master Mix"


def test_annealing_starts_from_the_annealed_part_of_a_tailed_primer(pbr: MainWindow) -> None:
    pbr.set_polymerase_profile("Q5 High-Fidelity")
    tailed = Primer("tet-F-BamHI", "TTTTGGATCC" + TET_F.sequence)
    pbr.add_primers([tailed])
    suggestion, basis = pbr.annealing_suggestion(tailed.sequence, TET_R.sequence)
    conditions = pbr.primer_conditions
    lower = min(
        melting_temperature(TET_F.sequence, conditions),
        melting_temperature(TET_R.sequence, conditions),
    )
    assert suggestion.lower_tm == pytest.approx(lower)
    assert suggestion.temperature == pytest.approx(min(lower + 3, 72))
    assert "annealed part, 20 nt" in basis
    # The table shows both values for the tailed primer: annealed part / whole primer.
    model = pbr.primer_model
    row = model.row_of(3)
    assert " / " in model.data(model.index(row, model.COLUMN_TM))


def test_own_polymerase_profiles_are_kept_in_a_file(pbr: MainWindow, tmp_path: Path) -> None:
    pbr.polymerases.set_path(tmp_path / "Polymerase Profiles.json")
    q5 = pbr.polymerases.get("Q5 High-Fidelity")
    own = replace(q5, name="Q5 in our cycler", correction=-1.0, correction_note="gradient")
    pbr.polymerases.save_profile(own)
    assert read_profiles(tmp_path / "Polymerase Profiles.json") == [own]
    with pytest.raises(ProfileError):
        pbr.polymerases.save_profile(replace(q5, name="q5 high-fidelity"))
    pbr.set_polymerase_profile("Q5 in our cycler")
    suggestion = pbr.polymerase_profile.suggest_annealing(60.0, 61.0)
    assert suggestion.temperature == pytest.approx(62.0)
    pbr.polymerases.delete_profile("Q5 in our cycler")
    assert pbr.polymerase_profile.name == "GoTaq Master Mix"


def test_the_profiles_dialog_lists_details_and_protects_built_in_ones(pbr: MainWindow) -> None:
    dialog = ProfilesDialog(pbr.polymerases)
    dialog.select("Pfu DNA Polymerase (Promega)")
    text = dialog.details.toPlainText()
    assert "MgSO4" in text and "9PIM774" in text and "No published rule" in text
    assert not dialog.edit_button.isEnabled() and not dialog.delete_button.isEnabled()
    dialog.select("GoTaq Master Mix")
    assert "(assumed)" in dialog.details.toPlainText()
    dialog.deleteLater()


def test_binding_rules_decide_what_binds_and_are_kept(pbr: MainWindow) -> None:
    mutated = list(PBR322[85:105])
    mutated[-3] = "A" if mutated[-3] != "A" else "C"
    pbr.add_primers([Primer("mutated", "".join(mutated))])
    assert "mutated" not in {mark.name for mark in pbr.primer_sites()}
    rules = BindingRules(three_prime_matches=2, min_annealed=15, max_mismatches=2)
    pbr.set_binding_rules(rules)
    assert "mutated" in {mark.name for mark in pbr.primer_sites()}
    assert binding_rules() == rules


def test_primers_and_reads_get_no_sites(pbr: MainWindow) -> None:
    pbr.set_record_kind(0, RecordKind.SEQUENCING_READ)
    assert pbr.primer_sites() == []
    assert pbr.map_view.primer_sites == ()


def test_importing_primers_from_a_file(pbr: MainWindow, tmp_path: Path) -> None:
    path = tmp_path / "order.fasta"
    path.write_text(
        f">M13-fwd universal\nGTAAAACGACGGCCAGT\n>long\n{'ACGT' * 30}\n", encoding="utf-8"
    )
    assert pbr.import_primers(path) == 1
    assert pbr.primer_library.primers()[-1] == Primer("M13-fwd", "GTAAAACGACGGCCAGT", "universal")
    assert any("long" in pbr.message_list.item(i).text() for i in range(pbr.message_list.count()))


def test_open_primer_records_can_be_added_to_the_list(pbr: MainWindow, tmp_path: Path) -> None:
    path = tmp_path / "primers.fasta"
    path.write_text(">p1\nGTAAAACGACGGCCAGT\n>p2\nCAGGAAACAGCTATGAC\n", encoding="utf-8")
    assert pbr.open_path(path)
    assert pbr.add_open_primers_action.isEnabled()
    assert pbr.add_open_primers_to_list() == 2
    assert [p.name for p in pbr.primer_library.primers()][-2:] == ["p1", "p2"]


def test_designing_a_pair_for_the_selection(pbr: MainWindow) -> None:
    assert not pbr.design_primers_action.isEnabled()
    with pytest.raises(ValueError):
        pbr.design_primers()
    pbr.selection.select_range(1000, 1500)
    assert pbr.design_primers_action.isEnabled()
    result = pbr.design_primers(settings_=DesignSettings(pairs=3))
    assert len(result.pairs) == 3
    pair = result.pairs[0]
    pbr.add_designed_pair(pair, "amp")
    names = [p.name for p in pbr.primer_library.primers()]
    assert names[-2:] == ["amp-F", "amp-R"]
    sites = {mark.name: mark.location for mark in pbr.primer_sites()}
    assert sites["amp-F"] == pair.forward.location
    assert sites["amp-R"] == pair.reverse.location


def test_design_across_the_origin_from_a_selection(pbr: MainWindow) -> None:
    length = len(pbr.current_record)
    location = Location.simple(length - 100, length)
    pbr.selection.select_location(
        Location((location.segments[0], Location.simple(0, 100).segments[0]))
    )
    assert pbr.design_region() == (length - 100, 100)
    result = pbr.design_primers()
    assert result.pairs and all(pair.product.is_compound for pair in result.pairs)


def test_the_design_dialog_shows_candidates_and_adds_a_pair(pbr: MainWindow) -> None:
    pbr.selection.select_range(85, 1276)
    pbr.set_polymerase_profile("Q5 High-Fidelity")
    dialog = DesignDialog(
        "86..1276",
        pbr.design_primers,
        pbr.add_designed_pair,
        pbr,
        annealing=pbr.pair_annealing,
    )
    dialog.exact_box.setChecked(True)
    dialog.next_step()  # "Design" lands on the pairs, not past them
    assert dialog.current_step() == dialog.PAIRS
    assert dialog.next_button.text() == "Add to Primer List"
    assert dialog.table.rowCount() >= 1
    assert dialog.table.item(0, 0).text().startswith("ATG")
    assert dialog.table.item(0, 5).text().endswith("\u00b0C")
    dialog.name_edit.setText("tet")
    dialog._add_selected()
    assert [p.name for p in pbr.primer_library.primers()][-2:] == ["tet-F", "tet-R"]
    dialog.deleteLater()


def test_the_properties_dialog_reports_tm_and_structures(pbr: MainWindow) -> None:
    dialog = PrimerPropertiesDialog(
        "GCCGGCATCACCGGCGCC",
        pbr.polymerase_profile,
        pbr.primer_report,
        pbr.primer_pair_structures,
        pbr,
        partner=TET_R.sequence,
        annealing=pbr.annealing_suggestion,
    )
    text = dialog.result.toPlainText()
    assert "Tm after SantaLucia (1998) at" in text
    # The default profile is the lab's GoTaq Master Mix: a gradient start 5 °C below.
    assert "GoTaq Master Mix" in text and "start of a gradient" in text
    assert "18 nt" in text and "Hairpin" in text and "stable, may interfere" in text
    assert "Dimer of the two primers" in text
    dialog.sequence_edit.setText("ACGTX")
    dialog.calculate()
    assert "unexpected symbols" in dialog.message.text()
    assert dialog.result.toPlainText() == ""
    dialog.deleteLater()


def test_the_properties_of_a_long_selection_do_not_crash(
    pbr: MainWindow, monkeypatch: pytest.MonkeyPatch
) -> None:
    # primer3 refuses hairpins and dimers above 60 nt; the dialog says so instead of failing.
    opened: list[PrimerPropertiesDialog] = []
    monkeypatch.setattr(PrimerPropertiesDialog, "exec", lambda self: opened.append(self))
    pbr.selection.select_range(300, 900)
    pbr._show_primer_properties()
    dialog = opened[0]
    assert dialog.sequence_edit.text() == ""  # a selection that long is no primer
    dialog.sequence_edit.setText(PBR322[300:400])
    dialog.calculate()
    assert "up to 60 nt" in dialog.message.text()
    # Tm and GC content still hold, only the structures are missing.
    report = dialog.result.toPlainText()
    assert "100 nt" in report and "Tm" in report
    assert "Hairpin" not in report and "dimer" not in report.lower()
    dialog.sequence_edit.setText(PBR322[300:320])
    dialog.calculate()
    assert "20 nt" in dialog.result.toPlainText() and dialog.message.text() == ""
    dialog.deleteLater()


def test_degenerate_primers_are_reported_without_tm(pbr: MainWindow) -> None:
    text = report_text(pbr.primer_report("GAYTTYGGNAARGG"), pbr.polymerase_profile)
    assert "degenerate" in text


def test_the_primer_dialog_checks_its_input(qapp) -> None:
    dialog = PrimerDialog("New Primer")
    dialog.name_edit.setText("p")
    dialog.sequence_edit.setPlainText("ACGT 1 ACGT")
    assert dialog.primer() == Primer("p", "ACGTACGT")
    dialog.sequence_edit.setPlainText("ACGU")
    dialog._check_and_accept()
    assert "U" in dialog.message.text()
    dialog.deleteLater()


def test_the_settings_page_round_trips(qapp) -> None:
    rules = BindingRules(three_prime_matches=10, min_annealed=16, max_mismatches=1)
    profiles = list(built_in_profiles())
    page = PrimerSettingsPage(profiles, "Q5 High-Fidelity", rules)
    assert page.profile_name() == "Q5 High-Fidelity"
    # Written as the user's locale writes numbers, like the dialog itself.
    assert f"{QLocale().toString(3.0, 'f', 1)} \u00b0C" in page.profile_details.text()
    assert page.rules() == rules
    assert "3' end pairs perfectly" in page.help_text()  # for the "?" of the dialog
    page.annealed_box.setValue(5)
    with pytest.raises(ValueError):
        page.rules()
    page.deleteLater()


def test_export_and_print_include_the_sites(pbr: MainWindow, tmp_path: Path) -> None:
    path = tmp_path / "map.svg"
    pbr.map_view.export(path)
    assert "tet-F" in path.read_text(encoding="utf-8")
    printer = QPrinter(QPrinter.PrinterMode.HighResolution)
    printer.setOutputFormat(QPrinter.OutputFormat.PdfFormat)
    printer.setOutputFileName(str(tmp_path / "sequence.pdf"))
    assert pbr.print_sequence(printer) >= 1


def test_editing_an_own_profile_keeps_its_pcr_program(pbr: MainWindow, tmp_path: Path) -> None:
    """The editor shows no cycling steps, so it has to carry them over untouched."""
    pbr.polymerases.set_path(tmp_path / "Polymerase Profiles.json")
    own = copy_profile(pbr.polymerases.get("Q5 High-Fidelity"), "Q5 in our cycler")
    editor = ProfileEditor(own)
    editor.correction_box.setValue(-1.0)
    edited = editor.profile()
    editor.deleteLater()
    assert edited.cycling == own.cycling
    assert edited.correction == pytest.approx(-1.0)
    pbr.polymerases.save_profile(edited)
    assert read_profiles(tmp_path / "Polymerase Profiles.json")[0].cycling == own.cycling
