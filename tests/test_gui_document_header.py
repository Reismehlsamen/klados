"""The document header: name and facts, which record, how to show it, and the tasks."""

from __future__ import annotations

from pathlib import Path

from core.io import write_file
from core.model import Feature, Location, Qualifier, SequenceRecord, Topology
from gui.fonts import FIGURE_FAMILY
from gui.main_window import MainWindow


def _two_records(tmp_path: Path) -> Path:
    path = tmp_path / "two.gb"
    first = SequenceRecord("first", "ACGT" * 50, Topology.LINEAR)
    second = SequenceRecord(
        "second",
        "GGCC" * 60,
        Topology.CIRCULAR,
        features=(
            Feature("gene", Location.simple(10, 40), (Qualifier("label", "g1"),)),
            Feature("CDS", Location.simple(50, 80), (Qualifier("label", "c1"),)),
        ),
    )
    write_file([first, second], path)
    return path


def test_header_shows_name_and_facts(window: MainWindow, reference_dir: Path) -> None:
    window.load_file(reference_dir / "synthetic_circular.gb")
    header = window.header
    assert header.name_label.text() == "SYNTH_CIRC"
    assert header.name_label.font().family() == FIGURE_FAMILY
    facts = header.details_label.chips()
    assert facts[0].endswith(" bp") and facts[1:3] == ["circular", "DNA"]


def test_record_chooser_only_for_several_records(
    window: MainWindow, reference_dir: Path, tmp_path: Path
) -> None:
    window.load_file(reference_dir / "synthetic_circular.gb")
    assert window.header.record_combo.isHidden()
    window.load_file(_two_records(tmp_path))
    combo = window.header.record_combo
    assert not combo.isHidden()
    assert [combo.itemText(i) for i in range(combo.count())] == ["first", "second"]
    # Labelled, so that it does not read as a switch of the view.
    assert not window.header.record_label.isHidden()
    assert window.header.record_label.buddy() is combo
    window.load_file(reference_dir / "pUC19_L09137.2.gb")
    assert window.header.record_label.isHidden()


def test_choosing_a_record_moves_selection_and_tables(window: MainWindow, tmp_path: Path) -> None:
    window.load_file(_two_records(tmp_path))
    window.selection.select_range(2, 9)
    window.header.record_combo.setCurrentIndex(1)
    assert window.current_index == 1
    assert window.current_record.name == "second"
    assert window.header.name_label.text() == "second"
    assert window.selection.location is None
    assert window.feature_model.rowCount() == 2


def test_view_switch_is_remembered_per_file(window: MainWindow, reference_dir: Path) -> None:
    window.load_file(reference_dir / "synthetic_circular.gb")
    first = window.open_files.current
    window.header.view_buttons["map"].click()
    assert first.view == "map"
    assert window.sequence_panel.isHidden() and not window.map_panel.isHidden()

    window.load_file(reference_dir / "pUC19_L09137.2.gb")
    assert window.header.view_buttons["both"].isChecked()
    assert not window.sequence_panel.isHidden() and not window.map_panel.isHidden()

    window.show_file(first)
    assert window.header.view_buttons["map"].isChecked()
    assert window.sequence_panel.isHidden()


def test_task_buttons_trigger_the_menu_actions(window: MainWindow) -> None:
    buttons = window.header.task_buttons
    assert buttons["primers"].defaultAction() is window.design_primers_action
    assert buttons["digest"].defaultAction() is window.digest_action
    assert buttons["reads"].defaultAction() is window.sequencing_action
    assert buttons["cloning"].menu().actions() == [
        *window._cloning_actions,
        window.ligation_action,
        window.gateway_action,
        window.pcr_action,
    ]


def test_view_switch_names_its_views(window: MainWindow) -> None:
    buttons = window.header.view_buttons
    assert [buttons[view].text() for view in ("map", "sequence", "both")] == [
        "Map",
        "Sequence",
        "Both",
    ]


def test_a_record_without_a_map_shows_the_sequence_alone(
    window: MainWindow, reference_dir: Path
) -> None:
    from core.analysis import RecordKind

    window.load_file(reference_dir / "synthetic_circular.gb")
    buttons = window.header.view_buttons
    window.set_record_kind(window.current_index, RecordKind.PRIMER)
    assert buttons["sequence"].isChecked()
    assert not buttons["map"].isEnabled() and not buttons["both"].isEnabled()
    assert window.open_files.current.view == "both"  # the choice is kept for later
    buttons["sequence"].click()  # pressed for show only
    assert window.open_files.current.view == "both"
    window.set_record_kind(window.current_index, RecordKind.SEQUENCE)
    assert buttons["both"].isChecked() and buttons["map"].isEnabled()


def test_the_figure_export_stands_in_the_header(window: MainWindow) -> None:
    from PySide6.QtWidgets import QToolButton

    buttons = window.header.findChildren(QToolButton)
    figure = [b for b in buttons if b.defaultAction() is window.export_figure_action]
    assert len(figure) == 1
    assert figure[0].text() == "Export Figure"
