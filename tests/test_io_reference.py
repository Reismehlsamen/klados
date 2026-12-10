"""The hand-written reference files must load with exactly the documented values.

The expectations below were derived by hand from the sequence, not by running the code
under test. See tests/reference/README.md.
"""

from __future__ import annotations

import datetime
from pathlib import Path

import pytest

from core.io import FileFormat, read_file, write_file
from core.model import JoinOperator, Reference, Segment, SequenceRecord, Strand, Topology

# label, type, location as written in the file, sequence read 5'->3' on the feature's strand
GENBANK_FEATURES = [
    ("source", "source", "1..120", None),
    ("lacZ-alpha", "CDS", "1..>120", None),
    ("forward block", "misc_feature", "11..40", "TTACGCCAAGCTTGCATGCCTGCAGGTCGA"),
    ("revA", "gene", "complement(51..80)", "GCCAGTGAATTCGAGCTCGGTACCCGGGGA"),
    ("spans origin", "misc_feature", "join(111..120,1..10)", "CCCTGGCGTTATGACCATGA"),
    ("spans origin, reverse", "misc_feature", "complement(join(115..120,1..6))", "GGTCATAACGCC"),
    ("open start", "misc_feature", "<5..25", "CCATGATTACGCCAAGCTTGC"),
    ("cut site", "misc_feature", "60^61", ""),
    ("single base", "misc_feature", "90", "A"),
    ("mixed strands", "misc_feature", "join(complement(1..5),21..25)", "GTCATCTTGC"),
    ("ordered parts", "misc_feature", "order(1..3,7..9)", "ATGATG"),
]


@pytest.fixture(scope="module")
def genbank(reference_dir: Path) -> SequenceRecord:
    result = read_file(reference_dir / "synthetic_circular.gb")
    assert result.format is FileFormat.GENBANK
    assert result.warnings == ()
    (record,) = result.records
    return record


def _feature(record: SequenceRecord, label: str):
    (feature,) = [f for f in record.features if f.label == label]
    return feature


def test_genbank_sequence_and_header(genbank: SequenceRecord, reference_sequence: str) -> None:
    assert genbank.name == "SYNTH_CIRC"
    assert genbank.sequence == reference_sequence
    assert len(genbank) == 120
    assert genbank.topology is Topology.CIRCULAR
    assert genbank.molecule_type == "DNA"
    assert genbank.description == "Synthetic circular test construct with hand-derived expectations"

    metadata = genbank.metadata
    assert metadata.accession == "SYNTH001"
    assert metadata.version == 1
    assert metadata.keywords == ("test construct", "reference")
    assert metadata.source == "synthetic DNA construct"
    assert metadata.organism == "synthetic DNA construct"
    assert metadata.taxonomy == ("other sequences", "artificial sequences")
    assert metadata.division == "SYN"
    assert metadata.date == datetime.date(2026, 11, 11)
    assert metadata.comment == (
        "Expected values for this file are listed in\ntests/reference/README.md."
    )
    assert metadata.references == (
        Reference(
            authors="Example,A. and Example,B.",
            title="Hand-written reference file",
            journal="Unpublished",
            spans=((0, 120),),
        ),
    )


def test_genbank_records_where_it_came_from(reference_dir: Path) -> None:
    (record,) = read_file(reference_dir / "synthetic_circular.gb").records
    (entry,) = record.history
    assert entry.operation == "import"
    assert entry.summary == "Imported from synthetic_circular.gb (GenBank)"
    assert entry.inputs == (str(reference_dir / "synthetic_circular.gb"),)


def test_genbank_feature_list(genbank: SequenceRecord) -> None:
    assert [(f.label, f.type, f.location.to_insdc()) for f in genbank.features] == [
        (label, feature_type, location) for label, feature_type, location, _ in GENBANK_FEATURES
    ]


@pytest.mark.parametrize(
    ("label", "expected"),
    [(label, sequence) for label, _, _, sequence in GENBANK_FEATURES if sequence is not None],
)
def test_genbank_feature_sequences(genbank: SequenceRecord, label: str, expected: str) -> None:
    assert genbank.extract(_feature(genbank, label).location) == expected


def test_genbank_whole_sequence_features(genbank: SequenceRecord, reference_sequence: str) -> None:
    assert genbank.extract(_feature(genbank, "source").location) == reference_sequence
    assert genbank.extract(_feature(genbank, "lacZ-alpha").location) == reference_sequence


def test_genbank_coordinates_are_zero_based_half_open(genbank: SequenceRecord) -> None:
    def segments(label: str):
        return _feature(genbank, label).location.segments

    assert segments("forward block") == (Segment(10, 40),)
    assert segments("revA") == (Segment(50, 80, Strand.REVERSE),)
    assert segments("spans origin") == (Segment(110, 120), Segment(0, 10))
    # reverse strand: biological order, so the part before the origin comes second
    assert segments("spans origin, reverse") == (
        Segment(0, 6, Strand.REVERSE),
        Segment(114, 120, Strand.REVERSE),
    )
    assert segments("open start") == (Segment(4, 25, fuzzy_start=True),)
    assert segments("lacZ-alpha") == (Segment(0, 120, fuzzy_end=True),)
    assert segments("cut site") == (Segment(60, 60),)
    assert segments("single base") == (Segment(89, 90),)
    assert segments("mixed strands") == (Segment(0, 5, Strand.REVERSE), Segment(20, 25))
    assert _feature(genbank, "ordered parts").location.operator is JoinOperator.ORDER
    assert _feature(genbank, "spans origin").location.operator is JoinOperator.JOIN


def test_genbank_qualifiers(genbank: SequenceRecord) -> None:
    cds = _feature(genbank, "lacZ-alpha")
    assert cds.qualifier("codon_start") == "1"
    assert cds.qualifier("product") == "LacZ alpha fragment, 3' partial"
    assert cds.qualifier("translation") == "MTMITPSLHACRSTLEDPRVPSSNSLAVVLQRRDWENPGV"

    # a flag without a value
    assert _feature(genbank, "revA").qualifier("pseudo") == ""

    # doubled quotes are unescaped, wrapped lines are joined, repeated keys are kept
    assert _feature(genbank, "single base").qualifier_values("note") == (
        'contains "quoted" text and is long enough that it has to wrap onto a second '
        "line of the flat file",
        "second note",
    )


def test_embl_matches_the_genbank_construct(
    reference_dir: Path, genbank: SequenceRecord, reference_sequence: str
) -> None:
    result = read_file(reference_dir / "synthetic_circular.embl")
    assert result.format is FileFormat.EMBL
    assert result.warnings == ()
    (embl,) = result.records

    assert embl.name == "SYNTH001"
    assert embl.sequence == reference_sequence
    assert embl.topology is Topology.CIRCULAR
    assert embl.molecule_type == "genomic DNA"
    assert embl.description == genbank.description
    assert embl.metadata.accession == "SYNTH001"
    assert embl.metadata.version == 1
    assert embl.metadata.keywords == ("test construct", "reference")
    assert embl.metadata.taxonomy == ("other sequences", "artificial sequences")

    assert [(f.label, f.type, f.location.to_insdc()) for f in embl.features] == [
        ("source", "source", "1..120"),
        ("forward block", "misc_feature", "11..40"),
        ("revA", "gene", "complement(51..80)"),
        ("spans origin", "misc_feature", "join(111..120,1..10)"),
        ("spans origin, reverse", "misc_feature", "complement(join(115..120,1..6))"),
    ]
    for feature in embl.features:
        assert feature.location == _feature(genbank, feature.label).location


def test_fasta_with_several_records(reference_dir: Path, reference_sequence: str) -> None:
    result = read_file(reference_dir / "two_fragments.fasta")
    assert result.format is FileFormat.FASTA
    assert result.warnings == ()
    first, second = result.records

    assert first.name == "frag_A"
    assert first.description == "first linear fragment"
    assert first.sequence == reference_sequence[:80]
    assert first.topology is Topology.LINEAR
    assert first.molecule_type == "DNA"
    assert first.features == ()

    assert second.name == "frag_B"
    assert second.description == "lower case with IUPAC codes"
    assert second.sequence == "ACGTNNNNRYSWKMACGT"


# ------------------------------------------------------------------- written output


def test_genbank_round_trip_is_lossless_and_stable(genbank: SequenceRecord, tmp_path: Path) -> None:
    first = tmp_path / "first.gb"
    second = tmp_path / "second.gb"

    assert write_file([genbank], first).warnings == ()
    reloaded = read_file(first)
    assert reloaded.warnings == ()
    assert reloaded.records == (genbank,)

    write_file(reloaded.records, second)
    assert second.read_bytes() == first.read_bytes()


def test_genbank_output_uses_the_expected_notation(genbank: SequenceRecord, tmp_path: Path) -> None:
    target = tmp_path / "out.gb"
    write_file([genbank], target)
    lines = target.read_text(encoding="utf-8").splitlines()

    assert lines[0] == (
        "LOCUS       SYNTH_CIRC               120 bp    DNA     circular SYN 11-NOV-2026"
    )
    for expected in [
        "DEFINITION  Synthetic circular test construct with hand-derived expectations.",
        "ACCESSION   SYNTH001",
        "VERSION     SYNTH001.1",
        "KEYWORDS    test construct; reference.",
        "REFERENCE   1  (bases 1 to 120)",
        "     CDS             1..>120",
        "     gene            complement(51..80)",
        "                     /pseudo",
        "     misc_feature    join(111..120,1..10)",
        "     misc_feature    complement(join(115..120,1..6))",
        "     misc_feature    <5..25",
        "     misc_feature    60^61",
        "     misc_feature    90",
        "     misc_feature    join(complement(1..5),21..25)",
        "     misc_feature    order(1..3,7..9)",
        "                     /codon_start=1",
        "        1 atgaccatga ttacgccaag cttgcatgcc tgcaggtcga ctctagagga tccccgggta",
        "       61 ccgagctcga attcactggc cgtcgtttta caacgtcgtg actgggaaaa ccctggcgtt",
        "//",
    ]:
        assert expected in lines
    quoted_note = '                     /note="contains ""quoted"" text'
    assert any(line.startswith(quoted_note) for line in lines)
    assert all(len(line) <= 80 for line in lines)


def test_embl_can_be_saved_as_genbank(reference_dir: Path, tmp_path: Path) -> None:
    (embl,) = read_file(reference_dir / "synthetic_circular.embl").records
    target = tmp_path / "from_embl.gb"
    assert write_file([embl], target).warnings == ()

    (reloaded,) = read_file(target).records
    assert reloaded.sequence == embl.sequence
    assert reloaded.topology is Topology.CIRCULAR
    assert reloaded.features == embl.features
    assert reloaded.metadata.accession == "SYNTH001"


def test_fasta_round_trip(reference_dir: Path, tmp_path: Path) -> None:
    original = read_file(reference_dir / "two_fragments.fasta").records
    target = tmp_path / "copy.fasta"
    assert write_file(original, target).warnings == ()
    assert read_file(target).records == original
