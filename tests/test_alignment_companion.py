"""Alignments kept beside a sequence file come back as they were written."""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest

from core.align import (
    AlignMode,
    MultipleAlignment,
    PairwiseRun,
    PairwiseSettings,
    StoredAlignment,
    align_pair,
    alignment_from_rows,
    companion_path,
    pairwise_from_columns,
    read_companion,
    source_from_location,
    source_from_record,
    sources_from_text,
    write_companion,
)
from core.io import read_file, read_traces
from core.model import Location
from tests.conftest import REFERENCE_DIR

RECORDS = read_file(REFERENCE_DIR / "synthetic_circular.gb").records


def _pair() -> PairwiseRun:
    first = source_from_record(RECORDS[0])
    (second,), _ = sources_from_text(">part\n" + RECORDS[0].sequence[10:80])
    return PairwiseRun(align_pair(first.sequence, second.sequence), first, second, ("a note",))


def test_columns_give_back_the_alignment_they_came_from() -> None:
    made = align_pair("ACGTTGCAAC", "ACGTGCAAGC", PairwiseSettings())
    again = pairwise_from_columns(
        made.first, made.second, made.settings, made.score, made.first_columns, made.second_columns
    )
    assert again == made
    with pytest.raises(ValueError):
        pairwise_from_columns("ACGT", "ACGT", PairwiseSettings(), 0, (0, 2, 1, 3), (0, 1, 2, 3))
    with pytest.raises(ValueError):  # a column without letters
        pairwise_from_columns("AC", "AC", PairwiseSettings(), 0, (0, -1, 1), (0, -1, 1))
    with pytest.raises(ValueError):  # a global alignment shows every letter
        pairwise_from_columns("ACGT", "ACGT", PairwiseSettings(), 0, (0, 1, 3), (0, 1, 3))
    for mode in (AlignMode.ENDS_FREE, AlignMode.LOCAL):
        made = align_pair("TTTTACGTACGGG", "ACGTAC", PairwiseSettings(mode=mode))
        assert made == pairwise_from_columns(
            made.first,
            made.second,
            made.settings,
            made.score,
            made.first_columns,
            made.second_columns,
        )


def test_pairwise_and_multiple_alignments_come_back(tmp_path: Path) -> None:
    path = tmp_path / "plasmid.gb"
    run = _pair()
    stretch = source_from_location(RECORDS[0], Location.simple(5, 25), "one")
    other = stretch.sequence[:10] + stretch.sequence[11:]
    rows = alignment_from_rows([("one", stretch.sequence), ("two", other[:10] + "-" + other[10:])])
    multiple = MultipleAlignment((stretch, rows.sources[1]), rows.rows, rows.kind)
    write_companion(
        path, [StoredAlignment(run, "2026-12-02T10:00:00"), StoredAlignment(multiple)], RECORDS
    )
    assert companion_path(path).name == "plasmid.gb.alignments"

    (pair, rows), warnings = read_companion(path, RECORDS)
    assert warnings == []
    assert pair.made == "2026-12-02T10:00:00"
    assert pair.content.alignment == run.alignment
    assert pair.content.notes == ("a note",)
    assert pair.content.first.origin.record is RECORDS[0]  # a click selects bases again
    assert pair.content.first.is_part_of(RECORDS[0])
    assert pair.content.second.origin is None
    assert rows.content.rows == multiple.rows
    assert rows.content.names == ("one", "two")
    assert rows.content.sources[0].locate(0, 3) == Location.simple(5, 8)


def test_reads_are_read_again_from_their_files(tmp_path: Path) -> None:
    folder = tmp_path / "clone"
    folder.mkdir()
    read_file_path = folder / "reads.fastq"
    read_file_path.write_text(
        "@r1\nACGTACGT\n+\n!!IIIIII\n@r2\nGGGG\n+\nIIII\n@r2\nTTGA\n+\nIIII\n",
        encoding="utf-8",
    )
    reads = read_traces(read_file_path).traces
    write_companion(folder / "plasmid.gb", [StoredAlignment(reads[2:])], RECORDS)

    # the folder moves as a whole: the reads are found beside it
    moved = tmp_path / "moved"
    shutil.move(folder, moved)
    ((stored,), warnings) = read_companion(moved / "plasmid.gb", RECORDS)
    assert warnings == []
    assert [read.bases for read in stored.content] == ["TTGA"]  # the second read named r2
    assert stored.content[0].source == str((moved / "reads.fastq").absolute())

    (moved / "reads.fastq").unlink()
    stored, warnings = read_companion(moved / "plasmid.gb", RECORDS)
    assert stored == []
    assert "r2" in warnings[0]


def test_a_read_of_an_ambiguous_name_is_left_out(tmp_path: Path) -> None:
    path = tmp_path / "plasmid.gb"
    read_file_path = tmp_path / "reads.fastq"
    read_file_path.write_text(  # the '!' proves Phred+33
        "@r1\nACGTACGT\n+\n!!IIIIII\n@r2\nGGGG\n+\nIIII\n@r2\nTTGA\n+\nIIII\n", encoding="utf-8"
    )
    reads = read_traces(read_file_path).traces
    write_companion(path, [StoredAlignment(reads[2:])], RECORDS)

    # the bases of the stored read match neither of the two reads named r2
    target = companion_path(path)
    data = json.loads(target.read_text(encoding="utf-8"))
    data["alignments"][0]["reads"][0]["hash"] = "0" * 64
    target.write_text(json.dumps(data), encoding="utf-8")
    stored, warnings = read_companion(path, RECORDS)
    assert stored == []
    assert "r2" in warnings[0]


def test_a_damaged_entry_is_left_out_and_named(tmp_path: Path) -> None:
    path = tmp_path / "plasmid.gb"
    write_companion(path, [StoredAlignment(_pair()), StoredAlignment(_pair())], RECORDS)
    target = companion_path(path)
    data = json.loads(target.read_text(encoding="utf-8"))
    data["alignments"][0]["first_columns"] = [5, 1]
    target.write_text(json.dumps(data), encoding="utf-8")
    stored, warnings = read_companion(path, RECORDS)
    assert len(stored) == 1
    assert "alignment 1" in warnings[0]

    data["alignments"][1]["first"]["origin"]["record"] = -1
    target.write_text(json.dumps(data), encoding="utf-8")
    assert len(read_companion(path, RECORDS)[0]) == 0  # both entries damaged now

    data["alignments"] = 5
    target.write_text(json.dumps(data), encoding="utf-8")
    assert read_companion(path, RECORDS)[0] == []

    data["version"] = 99
    target.write_text(json.dumps(data), encoding="utf-8")
    assert read_companion(path, RECORDS)[0] == []
    target.write_text("{", encoding="utf-8")
    assert read_companion(path, RECORDS)[0] == []


def test_no_alignments_leave_no_file(tmp_path: Path) -> None:
    path = tmp_path / "plasmid.gb"
    assert read_companion(path, RECORDS) == ([], [])
    write_companion(path, [StoredAlignment(_pair())], RECORDS)
    assert companion_path(path).is_file()
    write_companion(path, [], RECORDS)
    assert not companion_path(path).exists()
