"""Secondary structure in the main window: the menu entry, the question before a fold,
the tab with the drawing, and what it copies."""

from __future__ import annotations

import random
from pathlib import Path

import pytest
from PySide6.QtCore import QLocale
from PySide6.QtWidgets import QApplication, QMessageBox

from core.analysis.structure import (
    MAX_DNA_TEMPERATURE,
    MAX_LENGTH,
    MAX_RNA_TEMPERATURE,
    fold,
    sodium_equivalent_mm,
)
from gui.commands import SEPARATOR
from gui.main_window import MainWindow
from gui.structure_layout import transformed
from gui.structure_view import probability_color, probability_step
from gui.tabs.structure import StructureTab, structure_text
from tests.conftest import keys_taken_twice

# These tests fold through ViennaRNA, which Klados does not bring (test_structure_optional.py covers
# its absence).
pytest.importorskip("RNA")

REFERENCE = Path(__file__).parent / "reference"
README_DNA = "GGGAGGTCGTTACATCTGGGTAACACCGGTACTGATCCGGTGACCTCCC"
TRNA_PHE = "GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCACCA"


def _fasta(path: Path, name: str, bases: str) -> Path:
    path.write_text(f">{name}\n{bases}\n", encoding="utf-8")
    return path


@pytest.fixture
def construct(window: MainWindow, tmp_path: Path) -> MainWindow:
    """A linear construct of 109 bases with the README example at 31..79."""
    flank = "ATCAGTTCAGTACTGACTTA"[:30].ljust(30, "A")
    window.load_file(_fasta(tmp_path / "construct.fasta", "fold_test", flank + README_DNA + flank))
    window.selection.select_range(30, 30 + len(README_DNA))
    return window


def _shown(window: MainWindow) -> StructureTab | None:
    return next((tab for tab in window.task_tabs if isinstance(tab, StructureTab)), None)


def _answer(monkeypatch, answer: QMessageBox.StandardButton) -> list[str]:
    asked: list[str] = []

    def question(_parent, _title, text, *args, **kwargs):
        asked.append(text)
        return answer

    monkeypatch.setattr(QMessageBox, "question", question)
    return asked


def test_the_entry_is_off_for_a_primer(window: MainWindow, tmp_path: Path) -> None:
    window.load_file(_fasta(tmp_path / "oligo.fasta", "oligo", "GTAAAACGACGGCCAGTGG"))
    assert not window.structure_action.isEnabled()


def test_the_entry_is_on_for_a_construct(construct: MainWindow) -> None:
    assert construct.structure_action.isEnabled()
    target = construct.fold_target()
    assert target.sequence == README_DNA
    assert not target.is_rna
    assert "31..79" in target.title


def test_without_a_selection_the_whole_sequence_is_folded(construct: MainWindow) -> None:
    construct.selection.clear()
    assert len(construct.fold_target().sequence) == 109


def test_a_selection_across_the_origin_is_folded_in_reading_order(window: MainWindow) -> None:
    window.load_file(REFERENCE / "synthetic_circular.gb")
    record = window.current_record
    index = next(i for i, f in enumerate(record.features) if f.label == "spans origin")
    window.selection.select_feature(index, record.features[index].location)
    assert window.fold_target().sequence == "CCCTGGCGTTATGACCATGA"


def test_a_feature_is_folded_on_its_own_strand(window: MainWindow) -> None:
    """An RNA or oligo annotated on the reverse strand is the reverse complement of what
    the sequence view shows on top."""
    window.load_file(REFERENCE / "synthetic_circular.gb")
    record = window.current_record
    index = next(i for i, f in enumerate(record.features) if f.label == "revA")
    window.selection.select_feature(index, record.features[index].location)
    target = window.fold_target()
    assert target.sequence == "GCCAGTGAATTCGAGCTCGGTACCCGGGGA"
    assert "revA" in target.title


def test_saying_no_starts_nothing(construct: MainWindow, monkeypatch) -> None:
    asked = _answer(monkeypatch, QMessageBox.StandardButton.No)
    construct.structure_action.trigger()
    assert len(asked) == 1
    assert "49 bases" in asked[0] and "DNA" in asked[0] and "37" in asked[0]
    assert "second" in asked[0]
    assert _shown(construct) is None or not _shown(construct).run.is_running


def test_saying_yes_shows_the_fold(construct: MainWindow, monkeypatch) -> None:
    _answer(monkeypatch, QMessageBox.StandardButton.Yes)
    construct.structure_action.trigger()
    shown = _shown(construct)
    assert shown is not None and shown.isVisible()
    assert shown.run.wait(60_000)
    expected = fold(README_DNA, is_rna=False, sodium_mm=shown.sodium.value())
    assert shown.result == expected
    assert QLocale().toString(expected.delta_g, "f", 1) in shown.delta_g_label.text()
    assert "Mathews 2004" in shown.delta_g_label.text()
    assert len(shown.view.drawing.positions) == len(README_DNA)
    shown.copy()
    assert QApplication.clipboard().text() == f"{README_DNA}\n{expected.dot_bracket}"


def test_a_second_fold_takes_the_place_of_the_first(construct: MainWindow, monkeypatch) -> None:
    _answer(monkeypatch, QMessageBox.StandardButton.Yes)
    construct.structure_action.trigger()
    shown = _shown(construct)
    assert construct._shown_task is shown and shown.title() == "Secondary Structure"
    assert shown.run.wait(60_000)
    construct.show_file(construct.open_files.files[0])
    construct.selection.select_range(0, 40)
    construct.structure_action.trigger()
    assert [tab for tab in construct.task_tabs if isinstance(tab, StructureTab)] == [shown]
    assert construct._shown_task is shown
    assert "1..40" in shown.title_label.text()
    assert shown.run.wait(60_000)


def test_the_commands_act_on_the_tab_in_front(construct: MainWindow, monkeypatch) -> None:
    _answer(monkeypatch, QMessageBox.StandardButton.Yes)
    entries = {entry.action: entry for entry in construct.commands.entries()}
    copy = entries[construct.copy_structure_action]
    assert copy.path == f"Secondary Structure{SEPARATOR}Copy Structure"
    assert entries[construct.refold_action].reason
    construct.structure_action.trigger()
    shown = _shown(construct)
    assert not construct.copy_structure_action.isEnabled()  # still folding
    assert shown.run.wait(60_000)
    QApplication.processEvents()
    assert construct.copy_structure_action.isEnabled()
    assert not construct.refold_action.isEnabled()
    shown.temperature.setValue(32.0)
    assert construct.refold_action.isEnabled()
    construct.copy_structure_action.trigger()
    assert QApplication.clipboard().text().startswith(README_DNA)
    assert not keys_taken_twice(construct, shown)
    construct.show_file(construct.open_files.files[0])
    assert not construct.copy_structure_action.isEnabled()


def test_salt_comes_from_the_polymerase_profile(construct: MainWindow, monkeypatch) -> None:
    asked = _answer(monkeypatch, QMessageBox.StandardButton.Yes)
    construct.structure_action.trigger()
    conditions = construct.primer_conditions
    expected = sodium_equivalent_mm(
        conditions.monovalent_mm, conditions.divalent_mm, conditions.dntp_mm
    )
    assert _shown(construct).sodium.value() == pytest.approx(expected, abs=0.5)
    assert f"{round(expected)} mM Na" in asked[0]


def test_dna_and_rna_have_their_own_temperature_limits(construct: MainWindow, monkeypatch) -> None:
    _answer(monkeypatch, QMessageBox.StandardButton.Yes)
    construct.structure_action.trigger()
    shown = _shown(construct)
    assert shown.run.wait(60_000)
    assert shown.temperature.maximum() == MAX_DNA_TEMPERATURE
    shown.fold("tRNA", TRNA_PHE, is_rna=True, temperature=37.0, sodium_mm=1021.0)
    assert shown.temperature.maximum() == MAX_RNA_TEMPERATURE
    assert shown.run.wait(60_000)


def test_too_long_a_stretch_is_explained_without_asking(window: MainWindow, monkeypatch) -> None:
    window.load_file(REFERENCE / "pBR322_J01749.1.gb")
    told: list[str] = []
    monkeypatch.setattr(
        QMessageBox, "information", lambda _parent, _title, text, *a, **k: told.append(text)
    )
    monkeypatch.setattr(
        QMessageBox, "question", lambda *a, **k: pytest.fail("asked about a fold that cannot run")
    )
    window.structure_action.trigger()
    assert len(told) == 1 and str(MAX_LENGTH) in told[0]


def test_rotating_and_mirroring_move_the_drawing(construct: MainWindow, monkeypatch) -> None:
    _answer(monkeypatch, QMessageBox.StandardButton.Yes)
    construct.structure_action.trigger()
    shown = _shown(construct)
    assert shown.run.wait(60_000)
    before = shown.view.drawing
    shown.rotate_left()
    assert shown.view.drawing.positions == transformed(before, 1, mirrored=False).positions
    shown.rotate_right()
    shown.mirror()
    assert shown.view.drawing.positions == transformed(before, 0, mirrored=True).positions


def test_a_new_temperature_asks_before_folding_again(construct: MainWindow, monkeypatch) -> None:
    asked = _answer(monkeypatch, QMessageBox.StandardButton.Yes)
    construct.structure_action.trigger()
    shown = _shown(construct)
    assert shown.run.wait(60_000)
    assert not shown.refold_button.isEnabled()
    shown.temperature.setValue(32.0)
    assert shown.refold_button.isEnabled()
    shown.refold_button.click()
    assert len(asked) == 2 and "32" in asked[1]
    assert shown.run.wait(60_000)
    expected = fold(README_DNA, is_rna=False, temperature=32.0, sodium_mm=shown.sodium.value())
    assert shown.result == expected


def test_new_salt_asks_before_folding_again(construct: MainWindow, monkeypatch) -> None:
    asked = _answer(monkeypatch, QMessageBox.StandardButton.Yes)
    construct.structure_action.trigger()
    shown = _shown(construct)
    assert shown.run.wait(60_000)
    shown.sodium.setValue(500.0)
    assert shown.refold_button.isEnabled()
    shown.refold_button.click()
    assert len(asked) == 2 and "500 mM Na" in asked[1]
    assert shown.run.wait(60_000)
    assert shown.result.sodium_mm == 500.0


def test_closing_the_tab_stops_a_running_fold(construct: MainWindow, monkeypatch) -> None:
    _answer(monkeypatch, QMessageBox.StandardButton.Yes)
    construct.structure_action.trigger()
    shown = _shown(construct)
    shown.run.wait(60_000)
    long_rna = "".join(random.Random(4).choices("ACGU", k=3000))
    shown.fold("long", long_rna, is_rna=True, temperature=37.0, sodium_mm=1021.0)
    assert shown.run.is_running
    assert construct.close_task(shown)
    assert not shown.run.is_running


def test_cancel_leaves_a_note(construct: MainWindow, monkeypatch) -> None:
    _answer(monkeypatch, QMessageBox.StandardButton.Yes)
    construct.structure_action.trigger()
    shown = _shown(construct)
    shown.run.wait(60_000)
    shown.fold(
        "long",
        "".join(random.Random(5).choices("ACGU", k=3000)),
        is_rna=True,
        temperature=37.0,
        sodium_mm=1021.0,
    )
    shown.cancel_button.click()
    assert not shown.run.is_running
    assert "ancel" in shown.status_label.text()


def test_structure_text_puts_the_brackets_under_the_bases() -> None:
    text = structure_text("ACGU" * 20, "(" * 40 + ")" * 40)
    lines = text.splitlines()
    assert lines[0] == " 1  ACGUACGUAC GUACGUACGU ACGUACGUAC GUACGUACGU ACGUACGUAC GUACGUACGU"
    assert lines[1] == "    (((((((((( (((((((((( (((((((((( (((((((((( )))))))))) ))))))))))"
    assert lines[2] == ""
    assert lines[3].startswith("61  ACGUACGUAC")


# --- Colour by probability -------------------------------------------------------------------


def test_probability_steps_follow_the_validated_ramps() -> None:
    assert [probability_step(p) for p in (0.0, 0.19, 0.2, 0.5, 0.79, 0.8, 1.0)] == [
        0,
        0,
        1,
        2,
        3,
        4,
        4,
    ]
    # Unsure is vermilion, a toss-up grey, sure bluish green (after Okabe & Ito); the
    # stronger the colour, the clearer, in both modes.
    assert [probability_color(p, dark=False) for p in (0.1, 0.3, 0.5, 0.7, 0.9)] == [
        "#c25200",
        "#ee9b68",
        "#efefef",
        "#5ec5a6",
        "#00805d",
    ]
    assert [probability_color(p, dark=True) for p in (0.1, 0.3, 0.5, 0.7, 0.9)] == [
        "#e86c1a",
        "#8c3a0a",
        "#383838",
        "#0b6650",
        "#1cb38b",
    ]


def test_the_legend_names_the_ends_in_words(qapp) -> None:
    from gui.structure_view import ProbabilityLegend

    labels = ProbabilityLegend()._labels()
    assert "unsure" in labels[0] and "sure" in labels[-1] and "unsure" not in labels[-1]


def test_letters_stay_readable_on_every_step() -> None:
    from PySide6.QtGui import QColor

    from gui.feature_style import contrast_ratio, ink_on

    for dark in (False, True):
        for p in (0.1, 0.3, 0.5, 0.7, 0.9):
            fill = QColor(probability_color(p, dark=dark))
            assert contrast_ratio(ink_on(fill), fill) >= 4.5


def test_the_drawing_is_coloured_by_probability(construct: MainWindow, monkeypatch) -> None:
    _answer(monkeypatch, QMessageBox.StandardButton.Yes)
    construct.structure_action.trigger()
    shown = _shown(construct)
    assert shown.run.wait(60_000)
    assert shown.view.probabilities == shown.result.probabilities
    assert shown.view.color_by_probability and shown.legend.isVisibleTo(shown)
    assert "%" in shown.share_label.text()
    shown.color_box.setChecked(False)
    assert not shown.view.color_by_probability and not shown.legend.isVisibleTo(shown)


def test_hovering_a_base_names_its_state(construct: MainWindow, monkeypatch) -> None:
    _answer(monkeypatch, QMessageBox.StandardButton.Yes)
    construct.structure_action.trigger()
    shown = _shown(construct)
    assert shown.run.wait(60_000)
    view = shown.view
    i, j = shown.result.pairs[0]
    x, y = view.drawing.positions[i]
    assert view.base_at(view.to_widget(x, y)) == i
    text = view.tooltip_text(i)
    assert f"{i + 1}" in text and f"{j + 1}" in text and "%" in text


def test_structure_text_adds_probabilities_in_tenths() -> None:
    lines = structure_text("ACGU", "(..)", (0.95, 0.42, 1.0, 0.05)).splitlines()
    assert lines[0] == "1  ACGU"
    assert lines[1] == "   (..)"
    assert lines[2] == "   9490"
