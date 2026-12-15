"""The pairwise alignment window: its geometry, what it offers to align, what a click
selects in the main window, and its exports.

The pairs are public entries from ``tests/reference/`` (pUC19 and pUC19c, pBR322) and
sequences made up here with differences at known places.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from Bio import AlignIO
from PySide6.QtCore import QMimeData, QPointF, Qt, QUrl
from PySide6.QtGui import QDropEvent

from core.align import AlignMode, ColumnKind, PairwiseSettings, SequenceKind, align_pair
from core.io import read_alignment
from core.model import Location, reverse_complement
from gui.main_window import MainWindow
from gui.pairwise import RECORD, SELECTION, PairwiseSession
from gui.pairwise_layout import ROWS, PairMetrics, PairwiseLayout
from tests.conftest import REFERENCE_DIR, REFERENCE_SEQUENCE

METRICS = PairMetrics(base_width=10.0, line_height=14.0)


# ---------------------------------------------------------------------- geometry


def test_ticks_name_every_tenth_residue_of_each_sequence() -> None:
    first = "ACGTACGTAC" * 3
    second = first[:12] + first[15:]  # three residues fewer
    alignment = align_pair(first, second)
    layout = PairwiseLayout(alignment, METRICS)
    assert layout.ticks("first", 0, 29) == [(9, 10), (19, 20), (29, 30)]
    # B lacks columns 12-14: its tenth residue is in column 9, its twentieth in column 22.
    assert layout.ticks("second", 0, 29) == [(9, 10), (22, 20)]
    assert layout.number_at("second", 13) is None
    assert layout.number_at("second", 22) == 20


def test_numbers_follow_the_original_positions() -> None:
    alignment = align_pair("ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGT")
    length = 20
    layout = PairwiseLayout(alignment, METRICS, second_number=lambda index: length - 1 - index)
    # Read from the other strand: column 0 is base 20, column 10 is base 10.
    assert layout.number_at("second", 0) == 20
    assert layout.ticks("second", 0, 19) == [(0, 20), (10, 10)]


def test_the_overview_keeps_single_differences_visible() -> None:
    first = "ACGT" * 500
    second = first[:1000] + "T" + first[1001:]  # one mismatch in 2000 columns
    alignment = align_pair(first, second)
    layout = PairwiseLayout(alignment, METRICS)
    strip = layout.overview(100)
    assert strip.count(ColumnKind.MISMATCH) == 1
    assert strip[50] is ColumnKind.MISMATCH
    assert strip.count(None) == 99
    assert layout.overview_column(50, 100) == 1000


def test_rows_stack_from_numbers_to_consensus() -> None:
    alignment = align_pair("ACGT", "ACGT")
    layout = PairwiseLayout(alignment, METRICS)
    tops = [layout.row_top(row) for row in ROWS]
    assert tops == sorted(tops)
    assert tops[0] >= METRICS.overview_height
    for row in ROWS:
        assert layout.row_at_y(layout.row_top(row) + 1) == row
    assert layout.height > layout.row_top("consensus")
    assert layout.width == 40


# ---------------------------------------------------------------------- choices


def test_choices_offer_the_record_its_selection_and_features(qapp) -> None:
    from core.io import read_file

    record = read_file(REFERENCE_DIR / "pBR322_J01749.1.gb").records[0]
    session = PairwiseSession()
    candidates = session.candidates(record, Location.simple(0, 100))
    keys = [candidate.key for candidate in candidates]
    assert keys[:2] == [RECORD, SELECTION]
    assert candidates[1].source.sequence == record.sequence[:100]
    proteins = [c for c in candidates if c.source.kind is SequenceKind.PROTEIN]
    assert proteins and all(c.key.endswith(":protein") for c in proteins)
    assert not any(c.source.name.endswith(": source") for c in candidates)
    assert session.candidates(None, None) == []


# ---------------------------------------------------------------------- the window


@pytest.fixture
def puc19c(window: MainWindow, qapp) -> MainWindow:
    window.load_file(REFERENCE_DIR / "pUC19_L09137.2.gb")
    qapp.processEvents()
    return window


def test_two_plasmids_from_different_strands_are_identical(puc19c: MainWindow, qapp) -> None:
    pairwise = puc19c.show_pairwise_alignment()
    assert pairwise.first_box.currentData() == RECORD
    pairwise.add_files([REFERENCE_DIR / "pUC19_M77789.2.gb"])
    run = pairwise.align()
    qapp.processEvents()
    assert run is not None
    assert run.alignment.identity == 1
    assert run.second.reverse
    assert "other strand" in run.notes[0]
    assert pairwise.difference_table.rowCount() == 0
    assert "100.0" in pairwise.summary_label.text().replace(",", ".")
    assert not pairwise.grab().isNull()

    # Without matching the origins, the same pair is far from identical.
    pairwise.origins_box.setChecked(False)
    assert pairwise.align().alignment.identity < 0.9


def test_a_difference_selects_its_bases_in_the_main_window(window: MainWindow, qapp) -> None:
    window.load_file(REFERENCE_DIR / "synthetic_circular.gb")
    qapp.processEvents()
    pairwise = window.show_pairwise_alignment()
    changed = REFERENCE_SEQUENCE[:30] + "A" + REFERENCE_SEQUENCE[31:60] + REFERENCE_SEQUENCE[64:]
    pairwise.origins_box.setChecked(False)
    pairwise.add_text(f">changed\n{changed}")
    assert pairwise.chosen(pairwise.second_box).name == "changed"
    run = pairwise.align()
    kinds = [d.kind for d in run.alignment.differences]
    assert kinds == [ColumnKind.MISMATCH, ColumnKind.GAP_IN_SECOND]
    assert REFERENCE_SEQUENCE[30] != "A"

    pairwise.next_difference()
    assert pairwise.selection.location == Location.simple(30, 31)
    assert pairwise.difference_table.item(0, 1).text() == "31"
    pairwise.next_difference()
    deletion = run.alignment.differences[1]
    assert pairwise.selection.location == Location.simple(
        deletion.first_start, deletion.first_start + 4
    )
    # B has no bases there: its position is between two bases.
    assert "^" in pairwise.difference_table.item(1, 3).text()

    # A click on a column of B selects the base of A in that column, since B comes from
    # pasted text, not from the record.
    pairwise.view.column_clicked.emit("second", 5)
    assert pairwise.selection.location == Location.simple(5, 6)
    # The file's tab shows it when it comes back.
    window.show_source(pairwise)
    assert window.selection.location == Location.simple(5, 6)


def test_a_feature_on_the_reverse_strand_selects_on_the_record(window: MainWindow, qapp) -> None:
    window.load_file(REFERENCE_DIR / "synthetic_circular.gb")
    qapp.processEvents()
    pairwise = window.show_pairwise_alignment()
    gene = next(i for i, f in enumerate(pairwise.source_record().features) if f.type == "gene")
    assert pairwise.choose(pairwise.first_box, f"feature:{gene}:bases")
    pairwise.add_text(">copy\nGCCAGTGAATTCGAGCTCGG")  # the first 20 bases of the gene
    pairwise.set_mode(AlignMode.LOCAL)
    run = pairwise.align()
    assert run.alignment.identity == 1
    pairwise.view.column_clicked.emit("first", 0)
    # Base 1 of the gene complement(51..80) is base 80 of the record.
    assert pairwise.selection.location == Location.simple(79, 80)


def test_a_protein_residue_selects_its_codon(window: MainWindow, qapp) -> None:
    window.load_file(REFERENCE_DIR / "pBR322_J01749.1.gb")
    qapp.processEvents()
    pairwise = window.show_pairwise_alignment()
    record = pairwise.source_record()
    index, feature = next(
        (i, f) for i, f in enumerate(record.features) if f.type == "CDS" and f.label == "bla"
    )
    assert pairwise.choose(pairwise.first_box, f"feature:{index}:protein")
    assert pairwise.kind_box.currentData() is SequenceKind.PROTEIN
    protein = pairwise.chosen(pairwise.first_box).sequence
    variant = protein[:40] + "W" + protein[41:]
    pairwise.add_text(f">variant\n{variant}")
    run = pairwise.align()
    [difference] = run.alignment.differences
    assert difference.first_start == 40
    pairwise.next_difference()
    selected = pairwise.selection.location
    assert selected.length == 3
    # The codon of residue 41, read along the CDS.
    codon = record.extract(feature.location)[120:123]
    shown = record.sequence[selected.start : selected.end]
    assert codon in (shown, reverse_complement(shown))


def test_dna_against_protein_is_refused_with_a_reason(window: MainWindow, qapp) -> None:
    window.load_file(REFERENCE_DIR / "synthetic_circular.gb")
    qapp.processEvents()
    pairwise = window.show_pairwise_alignment()
    pairwise.add_text(">peptide\nMKVLWAAGIHHH")
    assert pairwise.kind_box.currentData() is SequenceKind.PROTEIN
    assert pairwise.align() is None
    assert "is DNA" in pairwise.session.problem
    pairwise.set_kind(SequenceKind.DNA)
    assert pairwise.align() is None
    assert "is a protein" in pairwise.session.problem


def test_too_large_a_pair_is_refused(window: MainWindow, qapp, tmp_path: Path) -> None:
    pairwise = window.show_pairwise_alignment()
    pairwise.add_text(">a\n" + "ACGT" * 3000 + "\n>b\n" + "ACGT" * 3000)
    assert pairwise.align() is None
    assert "too much" in pairwise.session.problem
    assert not pairwise.view.viewport().grab().isNull()


def test_nothing_chosen_explains_itself(window: MainWindow) -> None:
    pairwise = window.show_pairwise_alignment()
    assert pairwise.align() is None
    assert pairwise.session.problem
    assert not pairwise.export_action.isEnabled()


@pytest.mark.parametrize("suffix", [".fasta", ".aln", ".am4", ".png", ".svg", ".pdf"])
def test_the_alignment_exports(puc19c: MainWindow, qapp, tmp_path: Path, suffix: str) -> None:
    pairwise = puc19c.show_pairwise_alignment()
    pairwise.add_files([REFERENCE_DIR / "pUC19_M77789.2.gb"])
    pairwise.align()
    qapp.processEvents()
    target = tmp_path / f"pair{suffix}"
    pairwise.export_to(target)
    assert target.stat().st_size > 500
    if suffix in (".fasta", ".aln"):
        read = AlignIO.read(target, "fasta" if suffix == ".fasta" else "clustal")
        assert [str(r.seq) for r in read] == [letters for _, letters in pairwise.export_rows()]
    if suffix == ".am4":
        rows = read_alignment(target).rows
        assert [letters for _, letters in rows] == [x for _, x in pairwise.export_rows()]
    with pytest.raises(ValueError):
        pairwise.export_to(tmp_path / "pair.bmp")


def test_files_can_be_dropped_on_the_window(window: MainWindow) -> None:
    pairwise = window.show_pairwise_alignment()
    mime = QMimeData()
    mime.setUrls(
        [
            QUrl.fromLocalFile(str(REFERENCE_DIR / name))
            for name in ("pUC19_M77789.2.gb", "pUC19_L09137.2.gb")
        ]
    )
    event = QDropEvent(
        QPointF(20, 20),
        Qt.DropAction.CopyAction,
        mime,
        Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.NoModifier,
    )
    pairwise.dropEvent(event)
    # Without a record, the two files fill A and B.
    assert pairwise.chosen(pairwise.first_box).name == "SYNPUC19V"
    assert pairwise.chosen(pairwise.second_box).name == "SYNPUC19CV"
    assert pairwise.align().alignment.identity == 1


def test_the_window_paints_light_and_dark(puc19c: MainWindow, qapp) -> None:
    from PySide6.QtGui import QPalette

    pairwise = puc19c.show_pairwise_alignment()
    pairwise.add_text(">part\n" + pairwise.source_record().sequence[100:400].replace("A", "G", 3))
    pairwise.set_mode(AlignMode.ENDS_FREE)
    pairwise.align()
    for colour in ("#ffffff", "#202020"):
        palette = QPalette(pairwise.palette())
        palette.setColor(QPalette.ColorRole.Base, colour)
        pairwise.view.setPalette(palette)
        qapp.processEvents()
        assert not pairwise.view.viewport().grab().isNull()
    pairwise.similar_box.setChecked(True)
    pairwise.next_difference()
    assert pairwise.view.layout_ is not None


def test_the_action_is_in_the_alignment_menu(window: MainWindow) -> None:
    menus = {action.text(): action.menu() for action in window.menuBar().actions()}
    assert window.pairwise_action in menus["&Alignment"].actions()
    first = window.show_pairwise_alignment()
    assert first.source is None  # opened from the start page
    assert window.show_pairwise_alignment() is not first
    assert first.title() == "Pairwise Alignment"


def test_settings_follow_the_kind(window: MainWindow) -> None:
    pairwise = window.show_pairwise_alignment()
    assert pairwise.matrix_box.currentData() == "EDNAFULL"
    assert not pairwise.match_spin.isVisible()
    pairwise.matrix_box.setCurrentIndex(pairwise.matrix_box.findData("Simple"))
    assert pairwise.match_spin.isVisibleTo(pairwise)
    pairwise.set_kind(SequenceKind.PROTEIN)
    assert pairwise.matrix_box.currentData() == "BLOSUM62"
    assert not pairwise.origins_box.isEnabled()
    assert pairwise.settings() == PairwiseSettings(kind=SequenceKind.PROTEIN, matrix="BLOSUM62")
