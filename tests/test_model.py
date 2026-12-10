from __future__ import annotations

import dataclasses
import random
from datetime import UTC, datetime

import pytest

from core.model import (
    Feature,
    HistoryEntry,
    JoinOperator,
    Location,
    Primer,
    Qualifier,
    Segment,
    SequenceRecord,
    Strand,
    Topology,
    complement,
    normalize_nucleotides,
    reverse_complement,
)

# --------------------------------------------------------------------------- alphabet


@pytest.mark.parametrize(
    ("sequence", "expected"),
    [
        ("", ""),
        ("A", "T"),
        ("ATGC", "GCAT"),
        ("GAATTC", "GAATTC"),  # EcoRI site, palindromic
        ("atgc", "GCAT"),
        ("AUGC", "GCAU"),  # RNA stays RNA
        ("AAACCC", "GGGTTT"),
        # every IUPAC code: R<->Y, K<->M, B<->V, D<->H, S/W/N unchanged
        ("ACGTRYSWKMBDHVN", "NBDHVKMWSRYACGT"),
    ],
)
def test_reverse_complement(sequence: str, expected: str) -> None:
    assert reverse_complement(sequence) == expected


def test_reverse_complement_of_rna_without_u() -> None:
    assert reverse_complement("GCA", rna=True) == "UGC"
    assert reverse_complement("GCA") == "TGC"
    record = SequenceRecord("r", "AUGGCAUU", molecule_type="RNA")
    assert record.extract(Location.simple(3, 6, Strand.REVERSE)) == "UGC"


def test_reverse_complement_is_its_own_inverse() -> None:
    rng = random.Random(20261111)
    for _ in range(50):
        sequence = "".join(rng.choices("ACGTRYSWKMBDHVN", k=rng.randint(0, 200)))
        assert reverse_complement(reverse_complement(sequence)) == sequence


@pytest.mark.parametrize(
    ("sequence", "expected"),
    [
        ("", ""),
        ("ATGC", "TACG"),
        ("GAATTC", "CTTAAG"),
        ("augc", "UACG"),
        ("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN"),
    ],
)
def test_complement_keeps_the_reading_direction(sequence: str, expected: str) -> None:
    assert complement(sequence) == expected


@pytest.mark.parametrize("sequence", ["ACGX", "AC GT", "ACGT-", "ACG1", "MKLE"])
def test_non_nucleotide_symbols_are_rejected(sequence: str) -> None:
    with pytest.raises(ValueError, match="unexpected symbols"):
        normalize_nucleotides(sequence)


def test_mixing_t_and_u_is_rejected() -> None:
    with pytest.raises(ValueError, match="mixes T and U"):
        normalize_nucleotides("ACGTU")


# --------------------------------------------------------------------------- location


def test_segment_rejects_reversed_and_negative_coordinates() -> None:
    with pytest.raises(ValueError, match="before its start"):
        Segment(10, 5)
    with pytest.raises(ValueError, match="negative"):
        Segment(-1, 5)


def test_location_needs_a_segment() -> None:
    with pytest.raises(ValueError, match="at least one segment"):
        Location(())


@pytest.mark.parametrize(
    ("location", "expected"),
    [
        (Location.simple(0, 120), "1..120"),
        (Location.simple(10, 40), "11..40"),
        (Location.simple(50, 80, Strand.REVERSE), "complement(51..80)"),
        (Location.simple(89, 90), "90"),
        (Location.simple(60, 60), "60^61"),
        (Location((Segment(4, 25, fuzzy_start=True),)), "<5..25"),
        (Location((Segment(0, 120, fuzzy_end=True),)), "1..>120"),
        (Location((Segment(110, 120), Segment(0, 10))), "join(111..120,1..10)"),
        (
            # biological order on the reverse strand: highest coordinates first
            Location((Segment(0, 6, Strand.REVERSE), Segment(114, 120, Strand.REVERSE))),
            "complement(join(115..120,1..6))",
        ),
        (
            Location((Segment(0, 5, Strand.REVERSE), Segment(20, 25))),
            "join(complement(1..5),21..25)",
        ),
        (Location((Segment(0, 3), Segment(6, 9)), JoinOperator.ORDER), "order(1..3,7..9)"),
    ],
)
def test_location_in_insdc_notation(location: Location, expected: str) -> None:
    assert location.to_insdc() == expected


def test_location_extent_length_and_strand() -> None:
    spanning = Location((Segment(110, 120), Segment(0, 10)))
    assert (spanning.start, spanning.end, spanning.length) == (0, 120, 20)
    assert spanning.strand is Strand.FORWARD
    assert spanning.is_compound

    mixed = Location((Segment(0, 5, Strand.REVERSE), Segment(20, 25)))
    assert mixed.strand is None

    simple = Location.simple(50, 80, Strand.REVERSE)
    assert (simple.start, simple.end, simple.length) == (50, 80, 30)
    assert not simple.is_compound


def test_on_top_strand_lists_the_same_bases_in_top_strand_order() -> None:
    forward = Location((Segment(110, 120), Segment(0, 10)))
    assert forward.on_top_strand() == forward

    assert Location.simple(50, 80, Strand.REVERSE).on_top_strand() == Location.simple(50, 80)

    # biological order on the reverse strand is the top strand read backwards
    reverse = Location((Segment(0, 6, Strand.REVERSE), Segment(114, 120, Strand.REVERSE)))
    assert reverse.on_top_strand().segments == (Segment(114, 120), Segment(0, 6))

    kept = Location(
        (Segment(4, 25, Strand.REVERSE, fuzzy_start=True),), JoinOperator.ORDER
    ).on_top_strand()
    assert kept.segments == (Segment(4, 25, fuzzy_start=True),)
    assert kept.operator is JoinOperator.ORDER


# --------------------------------------------------------------------------- feature


def test_feature_label_prefers_specific_qualifiers() -> None:
    location = Location.simple(0, 3)
    assert Feature("CDS", location).label == "CDS"
    assert Feature("CDS", location, (Qualifier("note", "n"),)).label == "n"
    assert (
        Feature("CDS", location, (Qualifier("product", "p"), Qualifier("gene", "g"))).label == "g"
    )
    assert Feature("CDS", location, (Qualifier("gene", "g"), Qualifier("label", "l"))).label == "l"
    # an empty label does not hide the next candidate
    assert Feature("CDS", location, (Qualifier("label", ""), Qualifier("gene", "g"))).label == "g"


def test_feature_qualifier_access() -> None:
    feature = Feature(
        "misc_feature",
        Location.simple(0, 3),
        [Qualifier("note", "first"), Qualifier("pseudo"), Qualifier("note", "second")],
    )
    assert feature.qualifier_values("note") == ("first", "second")
    assert feature.qualifier("note") == "first"
    assert feature.qualifier("pseudo") == ""
    assert feature.qualifier("missing") is None
    assert feature.qualifier("missing", "fallback") == "fallback"
    assert isinstance(feature.qualifiers, tuple)


# --------------------------------------------------------------------------- record


def test_record_normalises_case_and_reports_length() -> None:
    record = SequenceRecord("x", "acgtn")
    assert record.sequence == "ACGTN"
    assert len(record) == 5
    assert record.topology is Topology.LINEAR
    assert not record.is_circular
    assert not record.is_rna


def test_record_rejects_invalid_content() -> None:
    with pytest.raises(ValueError, match="unexpected symbols"):
        SequenceRecord("x", "ACGTZ")
    with pytest.raises(ValueError, match="contains U"):
        SequenceRecord("x", "ACGU", molecule_type="DNA")
    with pytest.raises(ValueError, match="outside the sequence"):
        SequenceRecord("x", "ACGT", features=(Feature("gene", Location.simple(2, 5)),))


def test_rna_record() -> None:
    record = SequenceRecord("x", "acgu", molecule_type="mRNA")
    assert record.is_rna
    assert record.extract(Location.simple(0, 4, Strand.REVERSE)) == "ACGU"


@pytest.mark.parametrize(
    ("molecule_type", "expected"),
    [("DNA", False), ("ds-DNA", False), ("genomic DNA", False), ("ss-DNA", True), ("mRNA", True)],
)
def test_single_stranded_molecules(molecule_type: str, expected: bool) -> None:
    record = SequenceRecord("x", "ACGT", molecule_type=molecule_type)
    assert record.is_single_stranded is expected


@pytest.mark.parametrize(
    ("location", "top_strand"),
    [
        (Location.simple(50, 80, Strand.REVERSE), "TCCCCGGGTACCGAGCTCGAATTCACTGGC"),
        (
            Location((Segment(0, 6, Strand.REVERSE), Segment(114, 120, Strand.REVERSE))),
            "GGCGTTATGACC",
        ),
        (Location((Segment(110, 120), Segment(0, 10))), "CCCTGGCGTTATGACCATGA"),
    ],
)
def test_top_strand_of_a_location_reads_as_displayed(
    reference_sequence: str, location: Location, top_strand: str
) -> None:
    record = SequenceRecord("ref", reference_sequence, Topology.CIRCULAR)
    assert record.extract(location.on_top_strand()) == top_strand
    if location.strand is Strand.REVERSE:
        assert record.extract(location) == reverse_complement(top_strand)
    else:
        assert record.extract(location) == top_strand


def test_record_is_immutable_and_edits_make_new_records() -> None:
    record = SequenceRecord("x", "ACGT")
    with pytest.raises(dataclasses.FrozenInstanceError):
        record.name = "y"  # type: ignore[misc]
    renamed = dataclasses.replace(record, name="y")
    assert (record.name, renamed.name) == ("x", "y")
    with pytest.raises(ValueError, match="outside the sequence"):
        dataclasses.replace(record, features=(Feature("gene", Location.simple(0, 9)),))


def test_history_does_not_affect_equality() -> None:
    entry = HistoryEntry("import", "Imported from a.gb", inputs=["a.gb"])
    assert entry.timestamp is not None and entry.timestamp.tzinfo is not None
    assert entry.inputs == ("a.gb",)
    assert SequenceRecord("x", "ACGT", history=(entry,)) == SequenceRecord("x", "ACGT")
    assert SequenceRecord("x", "ACGT") != SequenceRecord("x", "ACGA")
    with pytest.raises(ValueError, match="timezone-aware"):
        HistoryEntry("import", "x", timestamp=datetime(2026, 11, 11))
    assert HistoryEntry("import", "x", timestamp=datetime(2026, 11, 11, tzinfo=UTC))


@pytest.mark.parametrize(
    ("location", "expected"),
    [
        (Location.simple(10, 40), "TTACGCCAAGCTTGCATGCCTGCAGGTCGA"),
        (Location.simple(50, 80, Strand.REVERSE), "GCCAGTGAATTCGAGCTCGGTACCCGGGGA"),
        (Location((Segment(110, 120), Segment(0, 10))), "CCCTGGCGTTATGACCATGA"),
        (
            Location((Segment(0, 6, Strand.REVERSE), Segment(114, 120, Strand.REVERSE))),
            "GGTCATAACGCC",
        ),
        (Location.simple(60, 60), ""),
        (Location.simple(89, 90), "A"),
        (Location((Segment(0, 5, Strand.REVERSE), Segment(20, 25))), "GTCATCTTGC"),
    ],
)
def test_extract_reads_a_location_on_its_own_strand(
    reference_sequence: str, location: Location, expected: str
) -> None:
    record = SequenceRecord("ref", reference_sequence, Topology.CIRCULAR)
    assert record.extract(location) == expected


def test_extract_rejects_locations_outside_the_sequence() -> None:
    with pytest.raises(ValueError, match="outside the sequence"):
        SequenceRecord("x", "ACGT").extract(Location.simple(2, 6))


# --------------------------------------------------------------------------- primer


def test_primer() -> None:
    primer = Primer("M13 fwd", "gtaaaacgacggccagt")
    assert primer.name == "M13_fwd"  # survives the FASTA primer list unchanged
    assert primer.sequence == "GTAAAACGACGGCCAGT"
    assert len(primer) == 17


@pytest.mark.parametrize(
    ("name", "sequence", "message"),
    [
        (" ", "ACGT", "needs a name"),
        ("p", "", "no sequence"),
        ("p", "ACGU", "primers are DNA"),
        ("p", "ACG-T", "unexpected symbols"),
    ],
)
def test_primer_validation(name: str, sequence: str, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        Primer(name, sequence)
