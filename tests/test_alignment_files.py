"""Reading alignments back from FASTA and Clustal: what Klados writes, what other programs
write, and what is refused. Biopython is the second opinion for the Clustal files."""

from __future__ import annotations

import struct
from io import StringIO
from pathlib import Path

import pytest
from Bio import AlignIO

from core.align import SequenceKind, alignment_from_rows
from core.io import (
    AlignmentFormat,
    SequenceFileError,
    clustal_text,
    is_alignment_file,
    parse_alignment,
    read_alignment,
    read_file,
    write_alignment,
)

ROWS = (
    ("pUC19", "ACGT" * 20 + "--" + "RYN"),
    ("part", "-" * 10 + "ACGT" * 15 + "-" * 12 + "ACG"),
)


@pytest.mark.parametrize("fmt", list(AlignmentFormat))
def test_what_is_written_is_read_back(tmp_path: Path, fmt: AlignmentFormat) -> None:
    path = tmp_path / "alignment.txt"
    conservation = "*" * 5 + " " * 80 if fmt is AlignmentFormat.CLUSTAL else None
    write_alignment(path, ROWS, fmt, conservation)
    result = read_alignment(path)
    assert result.rows == ROWS
    if fmt is not AlignmentFormat.CLONE_MANAGER:  # reading it always says what is left out
        assert result.warnings == ()


def test_clustal_of_other_programs_is_read_as_biopython_reads_it() -> None:
    # Clustal Omega's header, counts at the end of the lines, a conservation line with
    # blanks at its ends, no empty line before the end.
    text = (
        "CLUSTAL O(1.2.4) multiple sequence alignment\n\n\n"
        "sp|A      MKVLAAGIW-\t9\n"
        "sp|B      MKV--AGIWK\t8\n"
        "          ***  ****  \n\n"
        "sp|A      GG\t11\n"
        "sp|B      -G\t9\n"
        "           *"
    )
    result = parse_alignment(text)
    assert result.rows == (("sp|A", "MKVLAAGIW-GG"), ("sp|B", "MKV--AGIWK-G"))
    read = AlignIO.read(StringIO(text), "clustal")
    assert [(r.id, str(r.seq)) for r in read] == list(result.rows)


def test_two_rows_of_one_name_stay_two() -> None:
    text = "MUSCLE (3.8) multiple sequence alignment\n\na  ACGT\na  AC-T\n\na  GG\na  G-\n"
    assert parse_alignment(text).rows == (("a", "ACGTGG"), ("a", "AC-TG-"))


def test_fasta_takes_the_whole_title_and_other_gap_letters() -> None:
    result = parse_alignment(">seq one\nac.gt\n~~\n\n>two\nACAGTGG\n")
    assert result.rows == (("seq one", "AC-GT--"), ("two", "ACAGTGG"))
    assert "3 characters" in result.warnings[0]


def test_rows_of_gaps_are_left_out_with_a_warning() -> None:
    result = parse_alignment(">a\nAC\n>b\n--\n>c\nA-\n")
    assert [name for name, _ in result.rows] == ["a", "c"]
    assert result.warnings == ("b: left out, because the row holds nothing but gaps.",)


@pytest.mark.parametrize(
    ("text", "message"),
    [
        (">a\nACGT\n>b\nACG\n", "not equally long"),
        (">a\nACGT\n", "at least two"),
        ("", "neither"),
        ("LOCUS       x\n", "neither"),
        (">a\nAC1T\n>b\nACGT\n", "unexpected '1'"),
        ("CLUSTAL W\n\na  ACGT\nb  ACGT\n\na  AC\n", "same sequences"),
        ("CLUSTAL W\n\na  ACGT\nb  AC?T\n", "not a line"),
        ("CLUSTAL W\n", "no sequence"),
    ],
)
def test_what_is_no_alignment_is_refused(text: str, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        parse_alignment(text)


def test_a_file_that_cannot_be_read_names_itself(tmp_path: Path) -> None:
    path = tmp_path / "bad.aln"
    path.write_bytes(b"\xff\xfe\x00\x00")
    with pytest.raises(SequenceFileError, match=r"bad\.aln"):
        read_alignment(path)
    with pytest.raises(SequenceFileError, match=r"missing\.aln"):
        read_alignment(tmp_path / "missing.aln")


def test_rows_become_an_alignment_with_their_sequences() -> None:
    alignment = alignment_from_rows(ROWS, ["a note"])
    assert alignment.kind is SequenceKind.DNA
    assert alignment.rows == tuple(letters for _, letters in ROWS)
    assert [s.sequence for s in alignment.sources] == [r.replace("-", "") for _, r in ROWS]
    assert alignment.notes == ("a note",)
    # One peptide of nucleotide letters does not make the others DNA.
    proteins = alignment_from_rows([("a", "ACGT"), ("b", "MK-L")])
    assert proteins.kind is SequenceKind.PROTEIN
    assert all(source.kind is SequenceKind.PROTEIN for source in proteins.sources)
    for rows in ([("a", "AC")], [("a", "AC"), ("b", "A")], [("a", "AC"), ("b", "--")]):
        with pytest.raises(ValueError):
            alignment_from_rows(rows)


def test_clustal_rows_are_not_taken_for_conservation() -> None:
    text, _ = clustal_text([("a", "----"), ("b", "ACGT"), ("c", "AC-T")], "    ")
    assert parse_alignment(text).rows == (("b", "ACGT"), ("c", "AC-T"))


# --------------------------------------------------------------------------- clone manager


def _cm_record(record_type: int, fields: list[tuple[int, bytes]]) -> bytes:
    """A Clone Manager record (core/io/_clonemanager.py): type, count, descriptors, data."""
    fields = [*fields, (0xFFFF, b"")]
    descriptors = b"".join(
        struct.pack("<HHI", tag, 0, 4 if tag == 0xFFFF else len(value)) for tag, value in fields
    )
    data = b"".join(value for _, value in fields)
    return struct.pack("<HH", record_type, len(fields)) + descriptors + data


def clone_manager_alignment(rows: tuple[tuple[str, str], ...]) -> bytes:
    """An alignment as Clone Manager saves it, put together here."""
    fields = [
        (
            0x0409,
            _cm_record(
                0x0009,
                [
                    (0x0800, letters.encode("ascii") + b"\0"),
                    (0x0801, b"N:\\somewhere\\" + name.encode("ascii") + b".cm5\0"),
                    (0x0903, struct.pack("<i", len(letters.replace("-", "")))),
                    (0x0C00, name.encode("ascii") + b"\0"),
                    (0x0C01, b"Inverted " + name.encode("ascii") + b"\0"),
                ],
            ),
        )
        for name, letters in rows
    ]
    fields += [(0x0800, bytes(16)), (0x0900, struct.pack("<i", 0))]
    return b"\x1aSES" + struct.pack("<i", 4) + _cm_record(0x000A, fields)


def test_clone_manager_alignment_is_read(tmp_path: Path) -> None:
    path = tmp_path / "Alignment.am4"
    path.write_bytes(clone_manager_alignment(ROWS))
    assert is_alignment_file(path)
    read = read_alignment(path)
    assert read.rows == ROWS
    assert read.warnings == (
        "Clone Manager display settings and the files the rows came from are not imported.",
    )


def test_clone_manager_alignment_is_written_as_clone_manager_does(tmp_path: Path) -> None:
    """The fields and their order, as in a file Clone Manager saved."""
    path = tmp_path / "Alignment.am4"
    warnings = write_alignment(
        path, (("read 1", "--AC-G"), ("Ωβ", "TTACTG")), AlignmentFormat.CLONE_MANAGER
    )
    assert warnings == [
        "Ωβ: written as '??', because Clone Manager files cannot hold all its characters."
    ]

    def row(letters: bytes, residues: int, name: bytes) -> tuple[int, bytes]:
        numbers = {0x0902: 0, 0x0903: residues, 0x0908: 1, 0x0909: residues, 0x090A: 0}
        fields = [(0x0800, letters + b"\0"), (0x0801, b"\0")]
        fields += [(tag, struct.pack("<i", number)) for tag, number in numbers.items()]
        fields += [(0x0C00, name + b"\0"), (0x0C01, name + b"\0")]
        return 0x0409, _cm_record(0x0009, fields)

    settings = bytes.fromhex("01000400010002000000000000000000")
    assert path.read_bytes() == b"\x1aSES\x04\0\0\0" + _cm_record(
        0x000A,
        [
            row(b"--AC-G", 3, b"read 1"),
            row(b"TTACTG", 6, b"??"),
            (0x0800, settings),
            (0x0900, bytes(4)),
        ],
    )


def test_clone_manager_alignment_is_no_sequence_file(tmp_path: Path) -> None:
    path = tmp_path / "Alignment.am4"
    path.write_bytes(clone_manager_alignment(ROWS))
    with pytest.raises(SequenceFileError, match="it is an alignment"):
        read_file(path)


def test_clone_manager_alignment_rows_are_checked(tmp_path: Path) -> None:
    path = tmp_path / "Alignment.am4"
    path.write_bytes(clone_manager_alignment((("a", "ACGT"), ("b", "ACG"))))
    with pytest.raises(SequenceFileError, match=r"Alignment\.am4: the rows are not equally long"):
        read_alignment(path)
    path.write_bytes(clone_manager_alignment(ROWS)[:200])
    with pytest.raises(SequenceFileError, match="ends in the middle of a record"):
        read_alignment(path)
    assert not is_alignment_file(tmp_path / "missing.am4")
