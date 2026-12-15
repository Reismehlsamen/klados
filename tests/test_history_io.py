"""The history of a construct in GenBank files (core/io/history_comment.py).

A history must come back from a file exactly as it was written, other programs must
still read the file, and what cannot be kept or read is said, not dropped.
"""

from __future__ import annotations

import dataclasses
from datetime import UTC, datetime, timedelta, timezone
from pathlib import Path

import pytest
from Bio import SeqIO

from core.io import FileFormat, read_file, write_file
from core.io.history_comment import END, START, find_history, history_lines
from core.model import (
    OPERATION_IMPORT,
    OPERATION_IMPORT_CHANGED,
    Feature,
    HistoryEntry,
    Location,
    Metadata,
    Qualifier,
    Segment,
    SequenceRecord,
    Topology,
    add_feature,
    delete_bases,
    delete_location,
    insert_bases,
    remove_feature,
    replace_bases,
    replace_feature,
)
from core.model.history import OPERATION_ANNOTATE, changed_outside

WHEN = datetime(2026, 11, 18, 10, 2, 11, 123456, tzinfo=UTC)

AWKWARD = (
    "  two leading blanks, a  double blank, a tab\\t, ##Klados-History-END## inside, "
    "100% µ-sized ünïcode, :: and a trailing blank "
)


def _entries() -> tuple[HistoryEntry, ...]:
    return (
        HistoryEntry(
            OPERATION_IMPORT, "Imported from pUC19.gb (GenBank)", ("C:\\lab\\pUC19.gb",), WHEN
        ),
        HistoryEntry(
            OPERATION_ANNOTATE,
            AWKWARD.replace("\\t", "\t") * 3,
            ("Standard", "x" * 150, ""),
            WHEN + timedelta(minutes=3),
        ),
        HistoryEntry(
            "ligate", "", (), datetime(2026, 1, 2, 3, 4, 5, tzinfo=timezone(timedelta(hours=1)))
        ),
    )


def _record(**changes) -> SequenceRecord:
    record = SequenceRecord(
        "pTest",
        "GAATTCAAAGGATCC" * 20,
        Topology.CIRCULAR,
        metadata=Metadata(comment="A comment of the user.\nSecond line."),
        history=_entries(),
    )
    return dataclasses.replace(record, **changes)


def test_lines_fit_genbank_and_round_trip() -> None:
    lines = history_lines(_entries(), "ACGT")
    assert lines[0] == START and lines[-1] == END
    assert all(len(line) <= 68 for line in lines)
    assert lines.count(END) == 1  # the one inside a value is escaped
    stored = find_history(lines, "acgt")
    assert stored is not None and stored.sequence_matches
    assert stored.entries == _entries()
    assert [e.timestamp for e in stored.entries] == [e.timestamp for e in _entries()]


def test_a_genbank_file_keeps_the_history(tmp_path: Path) -> None:
    path = tmp_path / "test.gb"
    result = write_file([_record()], path)
    assert not any("history" in warning for warning in result.warnings)
    (read,) = read_file(path).records
    # A file Klados wrote carries the whole history; opening it adds no step.
    assert read.history == _entries()
    assert [e.timestamp for e in read.history] == [e.timestamp for e in _entries()]
    assert read.metadata.comment == "A comment of the user.\nSecond line."
    # Again: nothing grows or changes on a second round.
    write_file([read], path)
    (again,) = read_file(path).records
    assert again.history == _entries() and again.metadata.comment == read.metadata.comment


def test_other_programs_read_the_file(tmp_path: Path) -> None:
    path = tmp_path / "test.gb"
    write_file([_record()], path)
    text = path.read_text(encoding="utf-8")
    assert all(len(line) <= 80 for line in text.splitlines())
    bio = SeqIO.read(path, "genbank")
    assert str(bio.seq) == _record().sequence
    # Biopython sees an NCBI structured comment next to the user's comment.
    assert "Klados-History" in bio.annotations["structured_comment"]
    assert "A comment of the user." in bio.annotations["comment"]


def test_several_records_keep_their_own_history(tmp_path: Path) -> None:
    first = _record()
    second = _record(name="pOther", sequence="ACGT" * 30, history=_entries()[:1])
    third = _record(name="pNone", history=(), metadata=Metadata())
    path = tmp_path / "three.gb"
    write_file([first, second, third], path)
    read = read_file(path).records
    assert read[0].history == first.history
    assert read[1].history == second.history
    # Without a stored history the import is the first step, as for any file.
    assert [e.operation for e in read[2].history] == [OPERATION_IMPORT]
    assert "three.gb" in read[2].history[0].summary


def test_a_sequence_changed_elsewhere_is_reported(tmp_path: Path) -> None:
    path = tmp_path / "test.gb"
    write_file([_record()], path)
    text = path.read_text(encoding="utf-8")
    # Another program changes one base and keeps the comment.
    edited = text.replace("gaattcaaag", "gaattcaaac", 1)
    assert edited != text
    path.write_text(edited, encoding="utf-8")
    result = read_file(path)
    (read,) = result.records
    assert read.history[:-1] == _entries()
    assert read.history[-1].operation == OPERATION_IMPORT_CHANGED
    assert "changed outside Klados" in read.history[-1].summary
    # The view finds the step by this, before and after the next save.
    assert [changed_outside(entry) for entry in read.history] == [False] * 3 + [True]
    assert any("changed by another program" in warning for warning in result.warnings)


@pytest.mark.parametrize(
    "damage",
    [
        lambda text: text.replace("Step-2  ", "Step-7  ", 1),
        lambda text: text.replace(END, "", 1),
        lambda text: text.replace("Format        :: 1", "Format        :: 9", 1),
        lambda text: text.replace(
            "Time          :: 2026-11-18T10:02:11.123456+00:00", "Time          :: soon", 1
        ),
    ],
)
def test_a_damaged_history_is_reported_not_guessed(tmp_path: Path, damage) -> None:
    path = tmp_path / "test.gb"
    write_file([_record()], path)
    text = path.read_text(encoding="utf-8")
    damaged = damage(text)
    assert damaged != text
    path.write_text(damaged, encoding="utf-8")
    result = read_file(path)
    (read,) = result.records
    assert [e.operation for e in read.history] == [OPERATION_IMPORT]
    assert any(
        "history" in warning and "could not be read" in warning for warning in result.warnings
    )


def test_fasta_warns_when_steps_would_be_lost(tmp_path: Path) -> None:
    result = write_file([_record()], tmp_path / "test.fasta", FileFormat.FASTA)
    assert any("history" in warning and "2 step(s)" in warning for warning in result.warnings)
    # Only the import: nothing worth a warning is lost.
    plain = _record(history=_entries()[:1])
    result = write_file([plain], tmp_path / "plain.fasta", FileFormat.FASTA)
    assert not any("history" in warning for warning in result.warnings)


def test_no_history_no_block(tmp_path: Path) -> None:
    path = tmp_path / "test.gb"
    write_file([_record(history=())], path)
    assert "Klados-History" not in path.read_text(encoding="utf-8")


# A comment as NCBI writes it: free text around a structured comment. Biopython moves the
# table out of the comment; Klados must keep it (nothing is dropped without a word).
_NCBI_COMMENT = """\
COMMENT     Free text before the table.
            ##Assembly-Data-START##
            Assembly Method       :: SPAdes v. 3.15.5
            Sequencing Technology :: Illumina NovaSeq
            ##Assembly-Data-END##
            Free text after the table.
"""
_EXPECTED_COMMENT = "\n".join(line[12:] for line in _NCBI_COMMENT.splitlines())


def _ncbi_file(path: Path) -> Path:
    path.write_text(
        "LOCUS       sc_test                   20 bp    DNA     linear   SYN 01-JAN-2026\n"
        "DEFINITION  Structured comment test.\n"
        "ACCESSION   sc_test\n"
        "VERSION     sc_test\n"
        "KEYWORDS    .\n"
        "SOURCE      synthetic DNA construct\n"
        "  ORGANISM  synthetic DNA construct\n"
        "            other sequences; artificial sequences.\n"
        f"{_NCBI_COMMENT}"
        "FEATURES             Location/Qualifiers\n"
        "ORIGIN\n"
        "        1 atgaccatga ttacgccaag\n"
        "//\n",
        encoding="utf-8",
    )
    return path


def test_structured_comments_of_other_programs_are_kept(tmp_path: Path) -> None:
    (record,) = read_file(_ncbi_file(tmp_path / "ncbi.gb")).records
    assert record.metadata.comment == _EXPECTED_COMMENT


def test_structured_comments_survive_saving_twice(tmp_path: Path) -> None:
    (record,) = read_file(_ncbi_file(tmp_path / "ncbi.gb")).records
    first, second = tmp_path / "first.gb", tmp_path / "second.gb"
    write_file([record], first)
    (again,) = read_file(first).records
    write_file([again], second)
    (twice,) = read_file(second).records
    assert again.metadata.comment == twice.metadata.comment == _EXPECTED_COMMENT
    # The history block stays out of the comment, and there is only one of it.
    assert START not in twice.metadata.comment
    assert second.read_text(encoding="utf-8").count(START) == 1
    # Other programs still find the table where NCBI put it.
    bio = SeqIO.read(second, "genbank")
    assert bio.annotations["structured_comment"]["Assembly-Data"] == {
        "Assembly Method": "SPAdes v. 3.15.5",
        "Sequencing Technology": "Illumina NovaSeq",
    }


# --------------------------------------------------------------------------- edits


def _edited(record: SequenceRecord) -> SequenceRecord:
    """Edits of bases and features as the window makes them."""
    record = insert_bases(record, 10, "GGG")
    record = delete_location(record, Location((Segment(290, 303), Segment(0, 2))))
    record = replace_bases(record, 20, 25, "T")
    record = add_feature(record, Feature("misc_feature", Location((Segment(5, 30),))))
    record = replace_feature(
        record,
        len(record.features) - 1,
        Feature("misc_feature", Location((Segment(5, 31),)), (Qualifier("note", "ünï"),)),
    )
    return remove_feature(record, len(record.features) - 1)


def test_edits_come_back_from_the_file_as_they_were(tmp_path: Path) -> None:
    record = _edited(_record())
    assert len(record.history) == len(_entries()) + 6
    path = tmp_path / "edited.gb"
    result = write_file([record], path)
    assert not any("history" in warning for warning in result.warnings)
    text = path.read_text(encoding="utf-8")
    assert all(len(line) <= 80 for line in text.splitlines())
    assert "Format        :: 2" in text
    assert "Change        :: 10 10 3" in text
    (read,) = read_file(path).records
    assert read.history == record.history
    assert [e.change for e in read.history] == [e.change for e in record.history]
    assert [e.timestamp for e in read.history] == [e.timestamp for e in record.history]
    # And again, without anything growing.
    write_file([read], path)
    (again,) = read_file(path).records
    assert again.history == record.history


def test_a_history_without_edits_of_bases_keeps_the_first_format(tmp_path: Path) -> None:
    record = add_feature(_record(), Feature("misc_feature", Location((Segment(5, 30),))))
    lines = history_lines(record.history, record.sequence)
    assert lines[1] == "Format        :: 1"
    assert not any(line.startswith("Change") for line in lines)


@pytest.mark.parametrize(
    "damage",
    [
        lambda text: text.replace("Change        :: 10 10 3", "Change        :: 10 ten 3", 1),
        lambda text: text.replace("Change        :: 10 10 3", "Change        :: 10 9 3", 1),
        lambda text: text.replace("Change        :: 10 10 3", "Change        :: 10 10", 1),
        lambda text: text.replace(
            "Change        :: 10 10 3",
            "Change        :: 10 10 3\n            Change        :: 1 1 1",
            1,
        ),
        # The first format has no changes; a reader of it would not know the line.
        lambda text: text.replace("Format        :: 2", "Format        :: 1", 1),
    ],
)
def test_a_damaged_change_is_reported_not_guessed(tmp_path: Path, damage) -> None:
    path = tmp_path / "edited.gb"
    write_file([_edited(_record())], path)
    text = path.read_text(encoding="utf-8")
    damaged = damage(text)
    assert damaged != text
    path.write_text(damaged, encoding="utf-8")
    result = read_file(path)
    (read,) = result.records
    assert [e.operation for e in read.history] == [OPERATION_IMPORT]
    assert any(
        "history" in warning and "could not be read" in warning for warning in result.warnings
    )


def test_fasta_counts_the_edits_it_cannot_keep(tmp_path: Path) -> None:
    record = _edited(_record(history=_entries()[:1]))
    result = write_file([record], tmp_path / "edited.fasta", FileFormat.FASTA)
    assert any("history" in warning and "6 step(s)" in warning for warning in result.warnings)


def test_structured_comments_stay_in_place_after_edits(tmp_path: Path) -> None:
    (record,) = read_file(_ncbi_file(tmp_path / "ncbi.gb")).records
    edited = delete_bases(insert_bases(record, 3, "CC"), 0, 1)
    path = tmp_path / "edited.gb"
    write_file([edited], path)
    (read,) = read_file(path).records
    assert read.metadata.comment == _EXPECTED_COMMENT
    assert [e.operation for e in read.history] == [OPERATION_IMPORT, "insert", "delete"]
    assert read.history == edited.history
    bio = SeqIO.read(path, "genbank")
    assert bio.annotations["structured_comment"]["Assembly-Data"]["Assembly Method"] == (
        "SPAdes v. 3.15.5"
    )


def test_a_file_written_before_the_rename_still_has_its_history(tmp_path: Path) -> None:
    """The program was called Virga until 04.12.2026; its files carry the old block name."""
    path = tmp_path / "old.gb"
    write_file([_record()], path)
    text = path.read_text(encoding="utf-8")
    old = text.replace("##Klados-History-", "##Virga-History-")
    assert old != text
    path.write_text(old, encoding="utf-8")
    (read,) = read_file(path).records
    assert read.history == _entries()
    assert read.metadata.comment == "A comment of the user.\nSecond line."
    # Saved again it carries the current name, once.
    write_file([read], path)
    saved = path.read_text(encoding="utf-8")
    assert "##Klados-History-START##" in saved and "Virga-History" not in saved
    (again,) = read_file(path).records
    assert again.history == _entries()
