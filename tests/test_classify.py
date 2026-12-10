"""Guessing primers and sequencing reads, in the core and in the window."""

from __future__ import annotations

from pathlib import Path

import pytest
from PySide6.QtCore import Qt

from core.analysis import RecordKind, classify
from core.model import Feature, Location, SequenceRecord, Topology
from gui.main_window import MainWindow

PRIMER, READ, SEQUENCE = RecordKind.PRIMER, RecordKind.SEQUENCING_READ, RecordKind.SEQUENCE


def _record(length: int, name: str = "sample", **changes) -> SequenceRecord:
    sequence = ("ACGT" * (length // 4 + 1))[:length]
    return SequenceRecord(name, sequence, **changes)


@pytest.mark.parametrize(
    ("record", "kind", "reason"),
    [
        (_record(20, "M13 fwd"), PRIMER, "20 nt, linear, no features"),
        (_record(70), PRIMER, "70 nt, linear, no features"),
        (_record(71), SEQUENCE, "no sign of a primer or a sequencing read"),
        (_record(20, topology=Topology.CIRCULAR), SEQUENCE, "circular"),
        (
            _record(20, features=(Feature("gene", Location.simple(0, 10)),)),
            SEQUENCE,
            "has annotated features",
        ),
        # a source feature only says where the molecule comes from
        (_record(20, features=(Feature("source", Location.simple(0, 20)),)), PRIMER, None),
        (SequenceRecord("oligo", "ACGUACGUACGUACGUACGU", molecule_type="RNA"), SEQUENCE, "RNA"),
        (_record(0), SEQUENCE, "empty"),
    ],
)
def test_primers_are_short_linear_and_bare(
    record: SequenceRecord, kind: RecordKind, reason: str | None
) -> None:
    classification = classify(record)
    assert classification.kind is kind
    if reason is not None:
        assert classification.reason == reason


@pytest.mark.parametrize(
    ("name", "kind", "reason"),
    [
        ("clone3_M13F", READ, "name contains 'M13F'"),
        ("clone3-T7", READ, "name contains 'T7'"),
        ("colony 4 SP6 rev", READ, "name contains 'SP6 rev'"),
        ("EF123_pXY_B07", READ, "name contains 'B07'"),
        ("sanger read 3", READ, "name contains 'sanger'"),
        ("pXY_seq2", READ, "name contains 'seq'"),
        # the same words inside other names are no sign of a read
        ("pET-T7-insert", SEQUENCE, None),
        ("sequence1", SEQUENCE, None),
        ("readthrough_mutant", SEQUENCE, None),
        ("fragment", SEQUENCE, None),
        ("pB12x", SEQUENCE, None),
    ],
)
def test_sequencing_reads_are_recognised_by_name(
    name: str, kind: RecordKind, reason: str | None
) -> None:
    classification = classify(_record(800, name))
    assert classification.kind is kind
    if reason is not None:
        assert classification.reason == reason


def test_sequencing_reads_by_file_type_and_unread_bases() -> None:
    assert classify(_record(800), "run12/result.seq").reason == "file type .seq"
    assert classify(_record(800), "result.fasta").kind is SEQUENCE
    # the file name counts like the record name
    assert classify(_record(800), "clone3_M13F.fasta").reason == "name contains 'M13F'"

    with_gaps = SequenceRecord("sample", "NNNNN" + "ACGT" * 200)
    assert classify(with_gaps).kind is READ
    assert classify(with_gaps).reason == "5 unread bases (N)"

    both = SequenceRecord("clone3_M13F", "NN" + "ACGT" * 200)
    assert classify(both, "x.seq").reason == (
        "file type .seq; name contains 'M13F'; 2 unread bases (N)"
    )


@pytest.mark.parametrize(
    ("sequence", "unread"),
    [
        ("ACGT" * 100 + "NNNNNNNN" + "ACGT" * 100, 0),  # placeholder block inside
        ("ACGT" * 100 + "NNNN" + "ACGT" * 100, 4),  # too short for a placeholder
        ("NNNNNNNN" + "ACGT" * 200, 8),  # unread start of a read
        ("ACGT" * 200 + "NNNNNNNNNN", 10),  # unread end of a read
        ("ACGTN" * 160, 160),  # scattered
        ("ACGT" * 100 + "N" * 20 + "ACGTN" * 20, 20),  # placeholder plus scattered
    ],
)
def test_a_block_of_n_inside_is_a_placeholder(sequence: str, unread: int) -> None:
    classification = classify(SequenceRecord("construct", sequence))
    if unread:
        assert classification.kind is READ
        assert classification.reason == f"{unread} unread bases (N)"
    else:
        assert classification.kind is SEQUENCE


def test_length_decides_before_the_name() -> None:
    # too long for a single read, whatever it is called
    assert classify(_record(3000, "clone3_M13F")).kind is SEQUENCE
    # short enough to be the primer itself
    assert classify(_record(18, "clone3_M13F")).kind is PRIMER


# --------------------------------------------------------------------------- window


@pytest.fixture
def mixed(window: MainWindow, tmp_path: Path, qapp) -> MainWindow:
    path = tmp_path / "order.fasta"
    path.write_text(
        ">M13_fwd\nGTAAAACGACGGCCAGT\n"
        ">clone3_M13F\nNN" + "ACGT" * 75 + "\n"
        ">fragment\n" + "ACGT" * 50 + "\n",
        encoding="utf-8",
    )
    window.load_file(path)
    qapp.processEvents()
    return window


def test_window_marks_primers_and_reads(mixed: MainWindow) -> None:
    window = mixed
    combo = window.header.record_combo
    assert [combo.itemText(i) for i in range(3)] == [
        "M13_fwd  (Primer)",
        "clone3_M13F  (Sequencing read)",
        "fragment",
    ]
    tip = Qt.ItemDataRole.ToolTipRole
    assert combo.itemData(0, tip) == "Primer: 17 nt, linear, no features"
    assert combo.itemData(1, tip) == ("Sequencing read: name contains 'M13F'; 2 unread bases (N)")

    # the primer: one strand, no map, counted in nucleotides
    assert window.record_kind().kind is PRIMER
    assert window.header.kind_combo.currentData() is PRIMER
    assert window.header.details_label.text().startswith("17 nt")
    assert window.map_view.isHidden()
    assert window.sequence_view.layout_.metrics.strands == 1

    window.header.record_combo.setCurrentIndex(1)
    assert window.header.kind_combo.currentData() is READ
    assert window.header.details_label.text().startswith("302 nt")
    assert window.map_view.isHidden()

    window.header.record_combo.setCurrentIndex(2)
    assert window.header.kind_combo.currentData() is SEQUENCE
    assert window.header.details_label.text().startswith("200 bp")
    assert not window.map_view.isHidden()
    assert window.sequence_view.layout_.metrics.strands == 2


def test_the_guess_can_be_overruled(mixed: MainWindow) -> None:
    window = mixed
    window.header.kind_combo.activated.emit(window.header.kind_combo.findData(SEQUENCE))

    assert window.record_kind().kind is SEQUENCE
    assert window.record_kind().reason == "set by hand"
    assert window.header.record_combo.itemText(0) == "M13_fwd"
    assert window.header.details_label.text().startswith("17 bp")
    assert not window.map_view.isHidden()
    assert window.sequence_view.layout_.metrics.strands == 2

    window.set_record_kind(2, PRIMER)
    assert window.header.record_combo.itemText(2) == "fragment  (Primer)"
    # the choice survives edits and opening the file again, but not closing it
    window.header.record_combo.setCurrentIndex(2)
    window.selection.select_range(0, 0)
    window.insert_bases("ACGT")
    assert window.record_kind().kind is PRIMER
    path = window.document.path
    window.load_file(path)
    assert window.record_kind(2).kind is PRIMER
    window.document.undo_stack.setClean()
    assert window.close_file()
    window.load_file(path)
    assert window.record_kind(2).kind is SEQUENCE


def test_the_guess_follows_edits(window: MainWindow, tmp_path: Path) -> None:
    path = tmp_path / "oligos.fasta"
    path.write_text(
        ">oligo_17\nGTAAAACGACGGCCAGT\n>other\nACGTACGTACGTACGTACGT\n", encoding="utf-8"
    )
    window.load_file(path)
    assert window.header.record_combo.itemText(0) == "oligo_17  (Primer)"

    window.selection.select_range(0, 0)
    window.insert_bases("ACGT" * 15)  # 77 bases: too long for a primer
    assert window.record_kind().kind is SEQUENCE
    assert window.header.record_combo.itemText(0) == "oligo_17"
    assert not window.map_view.isHidden()

    window.undo_action.trigger()
    assert window.record_kind().kind is PRIMER
    assert window.header.record_combo.itemText(0) == "oligo_17  (Primer)"
    assert window.map_view.isHidden()


def test_a_long_sequence_named_like_a_sequencing_primer_counts_as_a_read(
    mixed: MainWindow,
) -> None:
    # "M13_fwd" with 77 bases is no primer any more; its name then points to a read
    mixed.selection.select_range(0, 0)
    mixed.insert_bases("ACGT" * 15)
    assert mixed.record_kind().kind is READ
    assert mixed.record_kind().reason == "name contains 'M13_fwd'"


def test_data_is_not_changed_by_the_guess(mixed: MainWindow) -> None:
    assert not mixed.isWindowModified()
    mixed.set_record_kind(0, SEQUENCE)
    assert not mixed.isWindowModified()
    assert mixed.document.undo_stack.count() == 0
