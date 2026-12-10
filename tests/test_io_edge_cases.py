"""Files as they turn up in practice: odd encodings, damaged content, unusual features."""

from __future__ import annotations

import datetime
import struct
from pathlib import Path

import pytest

from core.io import (
    FileFormat,
    SequenceFileError,
    UnsupportedFormatError,
    detect_format,
    read_file,
    write_file,
)
from core.io._biopython import format_date
from core.io.reader import _first_paragraph
from core.model import (
    Feature,
    Location,
    Metadata,
    Qualifier,
    Segment,
    SequenceRecord,
    Strand,
    Topology,
    reverse_complement,
)

MINIMAL_GENBANK = """\
LOCUS       MINI                      20 bp    DNA     linear   SYN 05-MAR-2021
DEFINITION  .
ACCESSION   .
VERSION     .
KEYWORDS    .
SOURCE      .
  ORGANISM  .
            .
FEATURES             Location/Qualifiers
     misc_feature    3..8
                     /label="kept"
{extra_features}ORIGIN
        1 acgtacgtac ggttccaagg
//
"""


def _genbank(extra_features: str = "") -> str:
    return MINIMAL_GENBANK.format(extra_features=extra_features)


def _write(tmp_path: Path, name: str, content: str | bytes) -> Path:
    path = tmp_path / name
    if isinstance(content, bytes):
        path.write_bytes(content)
    else:
        path.write_bytes(content.encode("utf-8"))
    return path


# --------------------------------------------------------------------------- reading


def test_minimal_file_has_empty_metadata(tmp_path: Path) -> None:
    result = read_file(_write(tmp_path, "mini.gb", _genbank()))
    assert result.warnings == ()
    (record,) = result.records
    assert record.name == "MINI"
    assert record.sequence == "ACGTACGTACGGTTCCAAGG"
    assert record.description == ""
    assert record.metadata == Metadata(division="SYN", date=datetime.date(2021, 3, 5))
    assert [f.location.to_insdc() for f in record.features] == ["3..8"]


def test_windows_line_endings_and_byte_order_mark(tmp_path: Path) -> None:
    plain = read_file(_write(tmp_path, "plain.gb", _genbank()))
    windows = _genbank().replace("\n", "\r\n").encode("utf-8")
    result = read_file(_write(tmp_path, "windows.gb", b"\xef\xbb\xbf" + windows))
    assert result.warnings == ()
    assert result.records == plain.records


def test_old_mac_line_endings(tmp_path: Path) -> None:
    plain = read_file(_write(tmp_path, "plain.gb", _genbank()))
    result = read_file(_write(tmp_path, "mac.gb", _genbank().replace("\n", "\r")))
    assert result.records == plain.records


def test_legacy_encoding_is_read_with_a_warning(tmp_path: Path) -> None:
    text = _genbank().replace('/label="kept"', '/label="5 µl Bäcker"')
    result = read_file(_write(tmp_path, "legacy.gb", text.encode("cp1252")))
    (record,) = result.records
    assert record.features[0].label == "5 µl Bäcker"
    assert len(result.warnings) == 1
    assert "Windows-1252" in result.warnings[0]


def test_utf8_special_characters_survive_a_round_trip(tmp_path: Path) -> None:
    text = _genbank().replace('/label="kept"', '/label="5 µl Bäcker"')
    result = read_file(_write(tmp_path, "utf8.gb", text))
    assert result.warnings == ()
    target = tmp_path / "copy.gb"
    write_file(result.records, target)
    assert read_file(target).records[0].features[0].label == "5 µl Bäcker"


def test_feature_outside_the_sequence_is_skipped_with_a_warning(tmp_path: Path) -> None:
    extra = '     CDS             15..40\n                     /gene="tooLong"\n'
    result = read_file(_write(tmp_path, "bounds.gb", _genbank(extra)))
    (record,) = result.records
    assert [f.label for f in record.features] == ["kept"]
    assert result.warnings == (
        "MINI: skipped CDS feature 'tooLong': its location 15..40 lies outside the "
        "sequence (20 bases).",
    )


def test_feature_on_another_sequence_is_skipped_with_a_warning(tmp_path: Path) -> None:
    extra = '     misc_feature    J00194.1:1..5\n                     /label="remote"\n'
    result = read_file(_write(tmp_path, "remote.gb", _genbank(extra)))
    assert [f.label for f in result.records[0].features] == ["kept"]
    (warning,) = result.warnings
    assert "skipped misc_feature feature 'remote'" in warning
    assert "another sequence" in warning


def test_approximate_position_is_simplified_with_a_warning(tmp_path: Path) -> None:
    extra = '     misc_feature    (5.7)..12\n                     /label="approx"\n'
    result = read_file(_write(tmp_path, "approx.gb", _genbank(extra)))
    feature = result.records[0].features[1]
    assert feature.label == "approx"
    assert feature.location.segments == (Segment(4, 12),)
    (warning,) = result.warnings
    assert "approximate position" in warning
    assert "5..12" in warning


def test_length_mismatch_reported_by_the_parser_is_passed_on(tmp_path: Path) -> None:
    text = _genbank().replace("        1 acgtacgtac ggttccaagg", "        1 acgtacgtac ggttccaag")
    result = read_file(_write(tmp_path, "short.gb", text))
    assert len(result.records[0]) == 19
    assert any("Expected sequence length 20, found 19" in w for w in result.warnings)


def test_several_genbank_records_in_one_file(tmp_path: Path) -> None:
    second = _genbank().replace("MINI", "NEXT")
    result = read_file(_write(tmp_path, "two.gb", _genbank() + second))
    assert [record.name for record in result.records] == ["MINI", "NEXT"]


def test_rna_fasta_is_recognised(tmp_path: Path) -> None:
    (record,) = read_file(_write(tmp_path, "rna.fa", ">r1\nACGUACGU\n")).records
    assert record.is_rna
    assert record.sequence == "ACGUACGU"


def test_non_ascii_in_a_fasta_sequence(tmp_path: Path) -> None:
    # A no-break space pasted from Word is a blank; any other letter is an error.
    (record,) = read_file(_write(tmp_path, "nbsp.fa", ">a\nACGT\u00a0ACGT\n")).records
    assert record.sequence == "ACGTACGT"
    with pytest.raises(SequenceFileError, match="unexpected symbols"):
        read_file(_write(tmp_path, "umlaut.fa", ">a\nACüGT\n"))


def test_fasta_without_a_name_uses_the_file_name(tmp_path: Path) -> None:
    (record,) = read_file(_write(tmp_path, "my_insert.fasta", ">\nACGT\n")).records
    assert record.name == "my_insert"
    assert record.description == ""


@pytest.mark.parametrize(
    ("name", "content", "message"),
    [
        ("protein.fasta", ">p1\nMKLVFFAEDVGSNKGAIIGLMVGGVV\n", "looks like a protein sequence"),
        (
            "protein.gp",
            "LOCUS       PROT                       5 aa            linear   UNK 05-MAR-2021\n"
            "ORIGIN\n        1 mklve\n//\n",
            "protein sequence",
        ),
        ("garbage.fasta", ">x\nAC?GT\n", "unexpected symbols"),
        ("empty.gb", "", "is empty"),
        ("blank.fasta", "  \n\n \t\n", "is empty"),
        ("comment.fasta", "; made by hand\n>x\nACGT\n", "first line must start with '>'"),
        ("t_and_u.fasta", ">x\nACGTACGU\n", "Use T for DNA or U for RNA"),
        ("broken.fasta", ">ok\nACGT\n", None),
    ],
)
def test_unusable_content_raises_a_readable_error(
    tmp_path: Path, name: str, content: str, message: str | None
) -> None:
    path = _write(tmp_path, name, content)
    if message is None:
        assert read_file(path).records[0].sequence == "ACGT"
        return
    with pytest.raises(SequenceFileError, match=message):
        read_file(path)


@pytest.mark.parametrize(
    "content",
    [">x\nACGTACGU\n", ">x\nACGT*ACGT\n", ">x\nACGTRYKMN?\n"],
)
def test_nucleotide_like_content_is_not_called_a_protein(tmp_path: Path, content: str) -> None:
    with pytest.raises(SequenceFileError) as caught:
        read_file(_write(tmp_path, "odd.fasta", content))
    assert "protein" not in str(caught.value)


def test_parser_errors_are_cut_to_their_first_paragraph() -> None:
    # Biopython explains some errors over twenty lines, aimed at programmers.
    error = ValueError(
        "This file is odd,\nso odd.\n\nTo parse it, you have three options:\n(1) ..."
    )
    assert _first_paragraph(error) == "This file is odd, so odd."
    assert _first_paragraph(ValueError()) == "ValueError"


def test_pasted_position_numbers_are_removed_with_a_warning(tmp_path: Path) -> None:
    content = ">pasted\n        1 acgtacgtac ggttaacctt\n       21 gatcg\t\n"
    result = read_file(_write(tmp_path, "pasted.fasta", content))
    assert result.records[0].sequence == "ACGTACGTACGGTTAACCTTGATCG"
    (warning,) = result.warnings
    assert "position numbers were removed" in warning


def test_alignment_gaps_are_removed_with_a_warning(tmp_path: Path) -> None:
    content = ">aligned\nACGT--ACGT..AC\n>plain\nACGTACGT\n"
    result = read_file(_write(tmp_path, "aln.fasta", content))
    assert [record.sequence for record in result.records] == ["ACGTACGTAC", "ACGTACGT"]
    (warning,) = result.warnings
    assert "'aligned'" in warning
    assert "4 alignment gaps" in warning


def test_genbank_sequence_is_not_cleaned(tmp_path: Path) -> None:
    text = _genbank().replace("ggttccaagg", "ggttcc-agg")
    with pytest.raises(SequenceFileError, match="unexpected symbols: '-'"):
        read_file(_write(tmp_path, "gap.gb", text))


@pytest.mark.parametrize("name", ["clone1_T7.seq", "clone1 T7.txt", "no_suffix", "x.fasta"])
def test_plain_sequence_without_header(tmp_path: Path, name: str) -> None:
    content = "NNCTGAACGTTAGCAGT\r\nACGTGGATCCnn\r\n"
    result = read_file(_write(tmp_path, name, content))
    assert result.format is FileFormat.PLAIN
    (record,) = result.records
    assert record.name == Path(name).stem
    assert record.description == ""
    assert record.sequence == "NNCTGAACGTTAGCAGTACGTGGATCCNN"
    assert result.warnings == ()


def test_missing_file(tmp_path: Path) -> None:
    with pytest.raises(SequenceFileError, match=r"Cannot read nowhere\.gb"):
        read_file(tmp_path / "nowhere.gb")


def test_truncated_binary_file(tmp_path: Path) -> None:
    with pytest.raises(SequenceFileError, match="could not be read as a SnapGene file"):
        read_file(_write(tmp_path, "broken.dna", b"\x09\x00\x00"))


# --------------------------------------------------------------------------- formats


@pytest.mark.parametrize(
    ("name", "content", "expected"),
    [
        ("a.txt", b">seq\nACGT\n", FileFormat.FASTA),
        ("a.txt", b"\n\nLOCUS       X 4 bp\n", FileFormat.GENBANK),
        ("a.txt", b"GenBank release header\n\nLOCUS       X 4 bp\n", FileFormat.GENBANK),
        ("a.txt", b"ID   X; SV 1; linear; DNA; STD; SYN; 4 BP.\n", FileFormat.EMBL),
        ("a.txt", b"\xef\xbb\xbf>seq\nACGT\n", FileFormat.FASTA),
        ("a.bin", b"\x09\x00\x00\x00\x0eSnapGene\x00\x01\x00\x0f\x00\x13", FileFormat.SNAPGENE),
        ("a.bin", b"\x1aSES\x04\x00\x00\x00", FileFormat.CLONE_MANAGER),
        ("a.fasta", b"ACGTNNACGT\nacgu\n", FileFormat.PLAIN),
        ("a.seq", b"  1 acgtacgtac\n 11 ggtt--aa..\n", FileFormat.PLAIN),
        ("a.seq", b"", FileFormat.PLAIN),
        # content wins over a misleading suffix
        ("wrong.fasta", b"LOCUS       X 4 bp\n", FileFormat.GENBANK),
        # nothing recognisable: fall back to the suffix
        ("x.GBK", b"", FileFormat.GENBANK),
        ("x.ape", b"", FileFormat.GENBANK),
        ("x.fa", b"", FileFormat.FASTA),
        ("x.embl", b"", FileFormat.EMBL),
        ("x.dna", b"", FileFormat.SNAPGENE),
        ("x.CM5", b"", FileFormat.CLONE_MANAGER),
    ],
)
def test_format_detection(tmp_path: Path, name: str, content: bytes, expected: FileFormat) -> None:
    assert detect_format(_write(tmp_path, name, content)) is expected


def test_unknown_format(tmp_path: Path) -> None:
    with pytest.raises(UnsupportedFormatError, match="unknown file format"):
        read_file(_write(tmp_path, "notes.txt", "just some text\n"))


# --------------------------------------------------------------------------- clone manager


def _cm_record(record_type: int, fields: list[tuple[int, bytes]]) -> bytes:
    """A Clone Manager record: type, count, descriptors, then the data in order."""
    fields = [*fields, (0xFFFF, b"")]
    descriptors = b"".join(
        struct.pack("<HHI", tag, 0, 4 if tag == 0xFFFF else len(value)) for tag, value in fields
    )
    return (
        struct.pack("<HH", record_type, len(fields))
        + descriptors
        + b"".join(value for _, value in fields)
    )


def _cm_int(value: int) -> bytes:
    return struct.pack("<i", value)


def _cm_feature(name: str, start: int, end: int, strand: int) -> tuple[int, bytes]:
    fields = [
        (0x0900, _cm_int(0)),
        (0x0901, _cm_int(start)),
        (0x0902, _cm_int(end)),
        (0x0903, _cm_int(strand)),
        (0x0C00, name.encode("cp1252") + b"\0"),
    ]
    return 0x0408, _cm_record(0x0008, fields)


def _cm_file(sequence: str, features: list[tuple[int, bytes]], length: int | None = None) -> bytes:
    fields = [
        *features,
        (0x0800, sequence.encode("ascii") + b"\0"),
        (0x0900, _cm_int(len(features))),
        (0x0901, _cm_int(len(sequence) if length is None else length)),
        (0x0910, _cm_int(1)),
        (0x0C00, b"pTest\0"),
        (0x0C01, b"Assembled for a test\0"),
    ]
    return b"\x1aSES" + _cm_int(4) + _cm_record(0x0000, fields)


def test_clone_manager_file(tmp_path: Path, reference_sequence: str) -> None:
    """A Clone Manager file assembled here from the structure in core/io/_clonemanager.py.

    Proprietary files must not be stored in the repository; the structure was worked
    out from two plasmids saved by the lab, whose features translate correctly.
    """
    features = [
        _cm_feature("forward block", 11, 40, 0),
        _cm_feature("rev\\A", 80, 51, 1),
        _cm_feature("spans origin", 111, 10, 0),
        _cm_feature("reverse across origin", 10, 111, 1),
        _cm_feature("site", 60, 60, 1),
        _cm_feature("too far", 11, 500, 0),
    ]
    data = _cm_file(reference_sequence.lower(), features)
    result = read_file(_write(tmp_path, "saved.cm5", data))

    assert result.format is FileFormat.CLONE_MANAGER
    (record,) = result.records
    assert record.name == "pTest"
    assert record.description == "Assembled for a test"
    assert record.sequence == reference_sequence
    assert record.topology is Topology.LINEAR  # not stated; guessed later
    assert record.history[0].summary == "Imported from saved.cm5 (Clone Manager)"
    assert [(f.label, f.type, f.location.to_insdc()) for f in record.features] == [
        ("forward block", "misc_feature", "11..40"),
        ("rev A", "misc_feature", "complement(51..80)"),
        ("spans origin", "misc_feature", "join(111..120,1..10)"),
        ("reverse across origin", "misc_feature", "complement(join(111..120,1..10))"),
        ("site", "misc_feature", "complement(60)"),
    ]
    assert record.extract(record.features[3].location) == reverse_complement(
        reference_sequence[110:] + reference_sequence[:10]
    )
    assert any("'too far' lies outside the sequence" in w for w in result.warnings)
    assert any("imported as misc_feature" in w for w in result.warnings)


def test_clone_manager_length_mismatch(tmp_path: Path) -> None:
    result = read_file(_write(tmp_path, "x.cm5", _cm_file("ACGTACGT", [], length=9)))
    assert result.records[0].sequence == "ACGTACGT"
    assert result.warnings == (
        "x.cm5: the file states a length of 9 bases, but the sequence has 8.",
    )


@pytest.mark.parametrize(
    ("content", "message"),
    [
        (b"\x1aSES\x04\x00\x00\x00\x00\x00\x05\x00", "ends in the middle of a record"),
        (b"\x1aSES" + _cm_int(4) + _cm_record(0, [(0x0C00, b"x\0")]), "holds no sequence"),
    ],
)
def test_damaged_clone_manager_file(tmp_path: Path, content: bytes, message: str) -> None:
    with pytest.raises(SequenceFileError, match=message):
        read_file(_write(tmp_path, "broken.cm5", content))


# --------------------------------------------------------------------------- snapgene


def _packet(packet_type: int, payload: bytes) -> bytes:
    return struct.pack(">BI", packet_type, len(payload)) + payload


def test_snapgene_file(tmp_path: Path, reference_sequence: str) -> None:
    """A SnapGene file assembled here from its documented packet structure.

    Proprietary files must not be stored in the repository, so this only checks the
    path through our own code.
    """
    features = (
        "<Features>"
        '<Feature name="forward block" type="misc_feature" directionality="1">'
        '<Segment range="11-40" type="standard"/>'
        '<Q name="note"><V text="from SnapGene"/></Q>'
        '<Q name="codon_start"><V int="1"/></Q>'
        "</Feature>"
        '<Feature name="revA" type="gene" directionality="2">'
        '<Segment range="51-80" type="standard"/>'
        "</Feature>"
        '<Feature name="spans origin" type="misc_feature" directionality="1">'
        '<Segment range="111-10" type="standard"/>'
        "</Feature>"
        "</Features>"
    )
    notes = (
        "<Notes><Type>Synthetic</Type><LastModified>2026.11.11</LastModified>"
        "<Comments>Assembled for a test</Comments></Notes>"
    )
    data = (
        _packet(0x09, b"SnapGene" + struct.pack(">HHH", 1, 15, 19))
        + _packet(0x00, b"\x01" + reference_sequence.lower().encode("ascii"))
        + _packet(0x0A, features.encode("utf-8"))
        + _packet(0x06, notes.encode("utf-8"))
    )
    result = read_file(_write(tmp_path, "pTest construct.dna", data))

    assert result.format is FileFormat.SNAPGENE
    assert result.warnings == ()
    (record,) = result.records
    assert record.name == "pTest construct"
    assert record.description == "Assembled for a test"
    assert record.sequence == reference_sequence
    assert record.topology is Topology.CIRCULAR
    assert record.metadata.date == datetime.date(2026, 11, 11)
    assert record.metadata.division == "SYN"

    assert [(f.label, f.type, f.location.to_insdc()) for f in record.features] == [
        ("forward block", "misc_feature", "11..40"),
        ("revA", "gene", "complement(51..80)"),
        ("spans origin", "misc_feature", "join(111..120,1..10)"),
    ]
    assert record.features[0].qualifier("note") == "from SnapGene"
    assert record.features[0].qualifier("codon_start") == "1"
    assert record.extract(record.features[1].location) == "GCCAGTGAATTCGAGCTCGGTACCCGGGGA"
    assert record.extract(record.features[2].location) == "CCCTGGCGTTATGACCATGA"


def test_snapgene_reverse_feature_across_origin(tmp_path: Path, reference_sequence: str) -> None:
    """SnapGene writes a segment across the origin as one range with start > end.

    On the reverse strand such a feature starts at the low end, so its halves must come
    out in that order. Biopython 1.88 swaps them; the reader puts them right. Expected
    values as in tests/reference/README.md ("spans origin, reverse").
    """
    features = (
        "<Features>"
        '<Feature name="reverse across origin" type="misc_feature" directionality="2">'
        '<Segment range="115-6" type="standard"/>'
        "</Feature>"
        '<Feature name="reverse at both ends" type="misc_feature" directionality="2">'
        '<Segment range="1-6" type="standard"/>'
        '<Segment range="115-120" type="standard"/>'
        "</Feature>"
        '<Feature name="forward across origin" type="misc_feature" directionality="1">'
        '<Segment range="115-6" type="standard"/>'
        "</Feature>"
        "</Features>"
    )
    # Primer sites are written 0-based with an inclusive end.
    primers = (
        '<Primers><Primer name="rev primer" sequence="ggtcataacgcc">'
        '<BindingSite location="114-5" boundStrand="1"/>'
        "</Primer></Primers>"
    )
    data = (
        _packet(0x09, b"SnapGene" + struct.pack(">HHH", 1, 15, 19))
        + _packet(0x00, b"\x01" + reference_sequence.lower().encode("ascii"))
        + _packet(0x0A, features.encode("utf-8"))
        + _packet(0x05, primers.encode("utf-8"))
    )
    result = read_file(_write(tmp_path, "wrapped.dna", data))

    assert result.warnings == ()
    (record,) = result.records
    found = {f.label: f.location for f in record.features}
    assert found["reverse across origin"].to_insdc() == "complement(join(115..120,1..6))"
    assert record.extract(found["reverse across origin"]) == "GGTCATAACGCC"
    assert found["rev primer"].to_insdc() == "complement(join(115..120,1..6))"
    assert record.extract(found["rev primer"]) == "GGTCATAACGCC"
    # Two separate segments are not a range across the origin and stay as they are.
    assert found["reverse at both ends"].to_insdc() == "complement(join(1..6,115..120))"
    assert found["forward across origin"].to_insdc() == "join(115..120,1..6)"


# --------------------------------------------------------------------------- writing


def _record(**changes) -> SequenceRecord:
    values = {
        "name": "pTest",
        "sequence": "ACGTACGTACGGTTCCAAGG",
        "topology": Topology.CIRCULAR,
        "features": (
            Feature(
                "misc_feature",
                Location.simple(2, 8, Strand.REVERSE),
                (Qualifier("label", "kept"),),
            ),
        ),
        "metadata": Metadata(date=datetime.date(2021, 3, 5)),
    }
    values.update(changes)
    return SequenceRecord(**values)


def test_record_without_accession_gets_none_invented(tmp_path: Path) -> None:
    target = tmp_path / "plain.gb"
    assert write_file([_record()], target).warnings == ()
    text = target.read_text(encoding="utf-8")
    assert "ACCESSION   .\n" in text
    assert "VERSION     .\n" in text
    assert read_file(target).records == (_record(),)


def test_names_with_spaces_are_made_safe_and_reported(tmp_path: Path) -> None:
    target = tmp_path / "named.gb"
    result = write_file([_record(name="pTest  final version")], target)
    assert result.warnings == (
        "pTest  final version: written as 'pTest_final_version', because GenBank names "
        "cannot be empty or contain spaces.",
    )
    assert read_file(target).records[0].name == "pTest_final_version"


def test_date_is_written_in_english_whatever_the_locale() -> None:
    # March, May, October and December differ between English and German abbreviations.
    assert format_date(datetime.date(2021, 3, 5)) == "05-MAR-2021"
    assert format_date(datetime.date(2021, 5, 31)) == "31-MAY-2021"
    assert format_date(datetime.date(2021, 10, 1)) == "01-OCT-2021"
    assert format_date(datetime.date(2021, 12, 24)) == "24-DEC-2021"


def test_every_month_survives_a_round_trip(tmp_path: Path) -> None:
    for month in range(1, 13):
        date = datetime.date(2024, month, 9)
        target = tmp_path / f"month_{month}.gb"
        write_file([_record(metadata=Metadata(date=date))], target)
        assert read_file(target).records[0].metadata.date == date


def test_record_without_date_is_stamped_with_today(tmp_path: Path) -> None:
    target = tmp_path / "undated.gb"
    write_file([_record(metadata=Metadata())], target)
    assert read_file(target).records[0].metadata.date == datetime.date.today()


def test_fasta_output(tmp_path: Path) -> None:
    target = tmp_path / "out.fasta"
    record = _record(sequence="ACGT" * 40, features=(), description="two\nlines  here")
    result = write_file([record, _record(name="second one")], target)

    # 160 bases at 70 per line: 70 + 70 + 20
    assert target.read_text(encoding="utf-8").splitlines() == [
        ">pTest two lines here",
        "ACGT" * 17 + "AC",
        "GT" + "ACGT" * 17,
        "ACGT" * 5,
        ">second_one",
        "ACGTACGTACGGTTCCAAGG",
    ]
    assert result.warnings == (
        "pTest: FASTA stores the sequence only; features and the circular topology are not saved.",
        "second one: written as 'second_one', because FASTA names cannot be empty or "
        "contain spaces.",
        "second one: FASTA stores the sequence only; features and the circular topology "
        "are not saved.",
    )


def test_output_uses_unix_line_endings_and_utf8(tmp_path: Path) -> None:
    target = tmp_path / "out.gb"
    write_file([_record(description="5 µl")], target)
    data = target.read_bytes()
    assert b"\r" not in data
    assert "5 µl".encode() in data


@pytest.mark.parametrize(
    ("name", "file_format", "message"),
    [
        ("out.embl", None, "Cannot write EMBL files"),
        ("out.dna", None, "Cannot write SnapGene files"),
        ("out.xyz", None, "Cannot write files of type '.xyz'"),
        ("out", None, r"Cannot write files of type '\(none\)'"),
        ("out.gb", FileFormat.EMBL, "Cannot write EMBL files"),
    ],
)
def test_formats_that_cannot_be_written(
    tmp_path: Path, name: str, file_format: FileFormat | None, message: str
) -> None:
    with pytest.raises(UnsupportedFormatError, match=message):
        write_file([_record()], tmp_path / name, file_format)
    assert list(tmp_path.iterdir()) == []


def test_explicit_format_overrides_the_suffix(tmp_path: Path) -> None:
    target = tmp_path / "sequence.txt"
    assert write_file([_record()], target, FileFormat.FASTA).format is FileFormat.FASTA
    assert target.read_text(encoding="utf-8").startswith(">pTest\n")


def test_nothing_to_write(tmp_path: Path) -> None:
    with pytest.raises(SequenceFileError, match="nothing to write"):
        write_file([], tmp_path / "out.gb")


def test_failed_write_leaves_the_existing_file_untouched(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    target = tmp_path / "precious.gb"
    write_file([_record()], target)
    before = target.read_bytes()

    def fail(self: Path, target: Path) -> Path:
        raise OSError(28, "No space left on device")

    monkeypatch.setattr(Path, "replace", fail)
    with pytest.raises(SequenceFileError, match=r"Cannot write precious\.gb: No space left"):
        write_file([_record(sequence="TTTTTTTTTTTTTTTTTTTT")], target)

    assert target.read_bytes() == before
    assert [path.name for path in tmp_path.iterdir()] == ["precious.gb"]


def test_missing_directory(tmp_path: Path) -> None:
    with pytest.raises(SequenceFileError, match=r"Cannot write out\.gb"):
        write_file([_record()], tmp_path / "no_such_dir" / "out.gb")
