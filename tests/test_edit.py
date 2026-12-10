"""Editing: what happens to the sequence and to every feature.

Expected locations and sequences were worked out by hand from the reference construct
(see tests/reference/README.md), not by running the code under test.
"""

from __future__ import annotations

import dataclasses
import random
from pathlib import Path

import pytest

from core.io import parse_location, read_file
from core.model import (
    Feature,
    JoinOperator,
    Location,
    Qualifier,
    Reference,
    Segment,
    SequenceRecord,
    Strand,
    Topology,
    add_feature,
    delete_bases,
    delete_location,
    insert_bases,
    parse_bases,
    remove_feature,
    replace_bases,
    replace_feature,
)


@pytest.fixture(scope="module")
def reference(reference_dir: Path) -> SequenceRecord:
    (record,) = read_file(reference_dir / "synthetic_circular.gb").records
    return record


def _locations(record: SequenceRecord) -> dict[str, str]:
    return {feature.label: feature.location.to_insdc() for feature in record.features}


def _sequence_of(record: SequenceRecord, label: str) -> str:
    (feature,) = [f for f in record.features if f.label == label]
    return record.extract(feature.location)


UNCHANGED = {
    "source": "1..120",
    "lacZ-alpha": "1..>120",
    "forward block": "11..40",
    "revA": "complement(51..80)",
    "spans origin": "join(111..120,1..10)",
    "spans origin, reverse": "complement(join(115..120,1..6))",
    "open start": "<5..25",
    "cut site": "60^61",
    "single base": "90",
    "mixed strands": "join(complement(1..5),21..25)",
    "ordered parts": "order(1..3,7..9)",
}


def test_reference_locations(reference: SequenceRecord) -> None:
    assert _locations(reference) == UNCHANGED


# --------------------------------------------------------------------------- insert


def test_insert_between_features_moves_what_lies_behind(
    reference: SequenceRecord, reference_sequence: str
) -> None:
    edited = insert_bases(reference, 45, "ggg")

    assert edited.sequence == reference_sequence[:45] + "GGG" + reference_sequence[45:]
    assert len(edited) == 123
    assert _locations(edited) == UNCHANGED | {
        "source": "1..123",
        "lacZ-alpha": "1..>123",
        "revA": "complement(54..83)",
        "spans origin": "join(114..123,1..10)",
        "spans origin, reverse": "complement(join(118..123,1..6))",
        "cut site": "63^64",
        "single base": "93",
    }
    # features that only moved still read the same
    assert _sequence_of(edited, "revA") == "GCCAGTGAATTCGAGCTCGGTACCCGGGGA"
    assert _sequence_of(edited, "spans origin") == "CCCTGGCGTTATGACCATGA"
    assert _sequence_of(edited, "spans origin, reverse") == "GGTCATAACGCC"
    assert _sequence_of(edited, "single base") == "A"
    # the record that was edited is untouched
    assert reference.sequence == reference_sequence
    assert _locations(reference) == UNCHANGED


def test_insert_inside_a_feature_makes_it_longer(reference: SequenceRecord) -> None:
    edited = insert_bases(reference, 20, "AAA")
    assert _locations(edited) == UNCHANGED | {
        "source": "1..123",
        "lacZ-alpha": "1..>123",
        "forward block": "11..43",
        "open start": "<5..28",
        # inserted exactly in front of its second part: not part of it
        "mixed strands": "join(complement(1..5),24..28)",
        "revA": "complement(54..83)",
        "spans origin": "join(114..123,1..10)",
        "spans origin, reverse": "complement(join(118..123,1..6))",
        "cut site": "63^64",
        "single base": "93",
    }
    assert _sequence_of(edited, "forward block") == "TTACGCCAAG" + "AAA" + "CTTGCATGCCTGCAGGTCGA"


def test_insert_at_the_ends_of_a_feature_is_outside_it(reference: SequenceRecord) -> None:
    before = insert_bases(reference, 10, "AAA")
    assert _locations(before)["forward block"] == "14..43"
    assert _sequence_of(before, "forward block") == "TTACGCCAAGCTTGCATGCCTGCAGGTCGA"
    # the second part of the feature across the origin ends here: also outside
    assert _locations(before)["spans origin"] == "join(114..123,1..10)"

    after = insert_bases(reference, 40, "AAA")
    assert _locations(after)["forward block"] == "11..40"
    assert _sequence_of(after, "forward block") == "TTACGCCAAGCTTGCATGCCTGCAGGTCGA"


def test_insert_at_the_origin_of_a_circular_molecule(reference: SequenceRecord) -> None:
    at_start = insert_bases(reference, 0, "GGG")
    assert at_start.sequence.startswith("GGGATGACC")
    assert _locations(at_start) == {
        "source": "1..123",
        "lacZ-alpha": "1..>123",  # goes all the way round, so the origin lies inside it
        "forward block": "14..43",
        "revA": "complement(54..83)",
        "spans origin": "join(114..123,1..13)",
        "spans origin, reverse": "complement(join(118..123,1..9))",
        "open start": "<8..28",
        "cut site": "63^64",
        "single base": "93",
        "mixed strands": "join(complement(4..8),24..28)",
        "ordered parts": "order(4..6,10..12)",
    }
    assert _sequence_of(at_start, "spans origin") == "CCCTGGCGTT" + "GGG" + "ATGACCATGA"

    at_end = insert_bases(reference, 120, "GGG")
    assert at_end.sequence.endswith("GGCGTTGGG")
    assert _locations(at_end) == UNCHANGED | {
        "source": "1..123",
        "lacZ-alpha": "1..>123",
        "spans origin": "join(111..123,1..10)",
        "spans origin, reverse": "complement(join(115..123,1..6))",
    }
    assert _sequence_of(at_end, "spans origin") == "CCCTGGCGTT" + "GGG" + "ATGACCATGA"


def test_insert_at_the_start_of_a_linear_molecule(reference: SequenceRecord) -> None:
    linear = dataclasses.replace(reference, topology=Topology.LINEAR)
    edited = insert_bases(linear, 0, "GGG")
    locations = _locations(edited)
    assert locations["source"] == "1..123"  # always the whole molecule
    assert locations["lacZ-alpha"] == "4..>123"  # in front of the feature: not part of it
    assert locations["spans origin"] == "join(114..123,4..13)"


# --------------------------------------------------------------------------- delete


def test_delete_inside_features(reference: SequenceRecord, reference_sequence: str) -> None:
    edited = delete_bases(reference, 20, 30)

    assert edited.sequence == reference_sequence[:20] + reference_sequence[30:]
    assert _locations(edited) == {
        "source": "1..110",
        "lacZ-alpha": "1..>110",
        "forward block": "11..30",
        "revA": "complement(41..70)",
        "spans origin": "join(101..110,1..10)",
        "spans origin, reverse": "complement(join(105..110,1..6))",
        "open start": "<5..>20",  # lost its upper end
        "cut site": "50^51",
        "single base": "80",
        "mixed strands": "complement(<1..5)",  # its second part, the 3' end, is gone
        "ordered parts": "order(1..3,7..9)",
    }
    assert _sequence_of(edited, "forward block") == "TTACGCCAAG" + "TGCAGGTCGA"
    assert _sequence_of(edited, "revA") == "GCCAGTGAATTCGAGCTCGGTACCCGGGGA"


@pytest.mark.parametrize(
    ("start", "end", "expected", "sequence"),
    [
        # reaches into the feature from the left: the lower end is lost
        (5, 15, "<6..30", "CCAAGCTTGCATGCCTGCAGGTCGA"),
        # exactly the first five bases
        (10, 15, "<11..35", "CCAAGCTTGCATGCCTGCAGGTCGA"),
        # exactly the last five bases
        (35, 40, "11..>35", "TTACGCCAAGCTTGCATGCCTGCAG"),
        # reaches into the feature from the right
        (35, 45, "11..>35", "TTACGCCAAGCTTGCATGCCTGCAG"),
        # in the middle: still the whole feature, only shorter
        (20, 25, "11..35", "TTACGCCAAGATGCCTGCAGGTCGA"),
    ],
)
def test_delete_at_the_ends_marks_the_feature_as_partial(
    reference: SequenceRecord, start: int, end: int, expected: str, sequence: str
) -> None:
    edited = delete_bases(reference, start, end)
    assert _locations(edited)["forward block"] == expected
    assert _sequence_of(edited, "forward block") == sequence


def test_delete_a_whole_feature_removes_it(reference: SequenceRecord) -> None:
    assert "forward block" not in _locations(delete_bases(reference, 10, 40))
    assert "forward block" not in _locations(delete_bases(reference, 5, 45))
    assert "single base" not in _locations(delete_bases(reference, 89, 90))


def test_delete_around_a_site_between_bases(reference: SequenceRecord) -> None:
    assert "cut site" not in _locations(delete_bases(reference, 55, 65))
    # a site at either end of the deleted stretch survives
    assert _locations(delete_bases(reference, 60, 65))["cut site"] == "60^61"
    assert _locations(delete_bases(reference, 55, 60))["cut site"] == "55^56"


def test_delete_a_feature_that_runs_across_the_origin(
    reference: SequenceRecord, reference_sequence: str
) -> None:
    spans_origin = Location((Segment(110, 120), Segment(0, 10)))
    edited = delete_location(reference, spans_origin)

    assert edited.sequence == reference_sequence[10:110]
    assert _locations(edited) == {
        "source": "1..100",
        "lacZ-alpha": "<1..>100",
        "forward block": "1..30",
        "revA": "complement(41..70)",
        "open start": "<1..15",
        "cut site": "50^51",
        "single base": "80",
        "mixed strands": "<11..15",  # its first part, the 5' end, is gone
    }
    assert _sequence_of(edited, "forward block") == "TTACGCCAAGCTTGCATGCCTGCAGGTCGA"


def test_delete_overlapping_parts_deletes_shared_bases_once() -> None:
    # A ribosomal frameshift: both parts contain base 20.
    record = SequenceRecord("x", "ACGT" * 10)
    edited = delete_location(record, Location((Segment(5, 20), Segment(19, 30))))
    assert edited.sequence == record.sequence[:5] + record.sequence[30:]


@pytest.mark.parametrize(
    ("location", "start", "end", "expected"),
    [
        (Location((Segment(0, 10), Segment(20, 30))), 18, 32, "1..>10"),
        (Location((Segment(0, 10), Segment(20, 30))), 0, 12, "<9..18"),
        (
            Location((Segment(20, 30, Strand.REVERSE), Segment(0, 10, Strand.REVERSE))),
            18,
            32,
            "complement(1..>10)",
        ),
        (
            Location((Segment(20, 30, Strand.REVERSE), Segment(0, 10, Strand.REVERSE))),
            0,
            12,
            "complement(<9..18)",
        ),
    ],
)
def test_losing_a_whole_end_part_marks_the_feature_as_partial(
    location: Location, start: int, end: int, expected: str
) -> None:
    record = SequenceRecord("x", "ACGT" * 10, features=(Feature("CDS", location),))
    (feature,) = delete_bases(record, start, end).features
    assert feature.location.to_insdc() == expected


# --------------------------------------------------------------------------- replace


def test_replace_inside_a_feature(reference: SequenceRecord) -> None:
    edited = replace_bases(reference, 20, 30, "NNNN")
    assert _locations(edited)["forward block"] == "11..34"
    assert _sequence_of(edited, "forward block") == "TTACGCCAAG" + "NNNN" + "TGCAGGTCGA"
    assert _locations(edited)["revA"] == "complement(45..74)"


def test_replace_the_first_base_of_a_feature_keeps_it_whole(reference: SequenceRecord) -> None:
    edited = replace_bases(reference, 10, 11, "A")
    assert _locations(edited)["forward block"] == "11..40"
    assert _sequence_of(edited, "forward block") == "ATACGCCAAGCTTGCATGCCTGCAGGTCGA"


def test_replace_a_whole_feature_keeps_it(reference: SequenceRecord) -> None:
    edited = replace_bases(reference, 10, 40, "ACGT")
    assert _locations(edited)["forward block"] == "11..14"
    assert _sequence_of(edited, "forward block") == "ACGT"


def test_replace_across_the_start_of_a_feature(reference: SequenceRecord) -> None:
    edited = replace_bases(reference, 5, 15, "GG")
    # the new bases are not part of the feature; what is left starts behind them
    assert _locations(edited)["forward block"] == "<8..32"
    assert _sequence_of(edited, "forward block") == "CCAAGCTTGCATGCCTGCAGGTCGA"


# --------------------------------------------------------------------------- side effects


def test_translation_is_dropped_only_when_the_bases_changed() -> None:
    cds = Feature(
        "CDS",
        Location.simple(3, 12),
        (Qualifier("gene", "x"), Qualifier("translation", "MKP"), Qualifier("codon_start", "1")),
    )
    record = SequenceRecord("r", "GGGATGAAACCCGGG", features=(cds,))

    moved = insert_bases(record, 0, "A").features[0]
    assert moved.location == Location.simple(4, 13)
    assert moved.qualifier("translation") == "MKP"

    behind = insert_bases(record, 14, "A").features[0]
    assert behind is cds

    changed = insert_bases(record, 6, "A").features[0]
    assert changed.qualifier("translation") is None
    assert changed.qualifier_values("gene") == ("x",)
    assert changed.qualifier("codon_start") == "1"

    assert delete_bases(record, 6, 9).features[0].qualifier("translation") is None


def test_literature_reference_follows_the_length(reference: SequenceRecord) -> None:
    assert reference.metadata.references[0].spans == ((0, 120),)
    assert insert_bases(reference, 45, "GGG").metadata.references[0].spans == ((0, 123),)
    assert delete_bases(reference, 0, 20).metadata.references[0].spans == ((0, 100),)

    partial = SequenceRecord("r", "ACGT" * 5)
    partial = dataclasses.replace(
        partial,
        metadata=dataclasses.replace(partial.metadata, references=(Reference(spans=((4, 12),)),)),
    )
    assert insert_bases(partial, 2, "AA").metadata.references[0].spans == ((6, 14),)
    assert delete_bases(partial, 2, 16).metadata.references[0].spans == ()


def test_invalid_edits_are_rejected(reference: SequenceRecord) -> None:
    with pytest.raises(ValueError, match="the sequence has 120 bases"):
        insert_bases(reference, 121, "A")
    with pytest.raises(ValueError, match="the sequence has 120 bases"):
        delete_bases(reference, 30, 20)
    with pytest.raises(ValueError, match="unexpected symbols"):
        insert_bases(reference, 5, "AC?T")
    with pytest.raises(ValueError, match="mixes T and U"):
        insert_bases(reference, 5, "ACGU")


def test_empty_edit_changes_nothing(reference: SequenceRecord) -> None:
    assert insert_bases(reference, 5, "") is reference
    assert delete_bases(reference, 5, 5) is reference


def test_untouched_features_always_read_the_same() -> None:
    """Random edits: a feature the edit does not reach must keep its sequence."""
    rng = random.Random(11)
    for _ in range(300):
        length = rng.randint(20, 80)
        sequence = "".join(rng.choices("ACGT", k=length))
        features = []
        for number in range(6):
            start = rng.randrange(0, length - 1)
            end = rng.randint(start + 1, min(length, start + 15))
            strand = rng.choice((Strand.FORWARD, Strand.REVERSE))
            features.append(
                Feature(
                    "misc_feature",
                    Location.simple(start, end, strand),
                    (Qualifier("label", str(number)),),
                )
            )
        record = SequenceRecord("r", sequence, features=tuple(features))

        start = rng.randint(0, length)
        end = rng.randint(start, min(length, start + 10))
        bases = "".join(rng.choices("ACGT", k=rng.randint(0, 6)))
        edited = replace_bases(record, start, end, bases)

        assert edited.sequence == sequence[:start] + bases + sequence[end:]
        after = {feature.label: feature for feature in edited.features}
        for feature in record.features:
            segment = feature.location.segments[0]
            if segment.end <= start or segment.start >= end:
                assert edited.extract(after[feature.label].location) == record.extract(
                    feature.location
                )


# --------------------------------------------------------------------------- features


def test_add_replace_and_remove_features() -> None:
    record = SequenceRecord("r", "ACGTACGTAC")
    first = Feature("gene", Location.simple(0, 4))
    second = Feature("CDS", Location.simple(4, 8))

    with_one = add_feature(record, first)
    with_two = add_feature(with_one, second)
    assert with_two.features == (first, second)
    assert record.features == ()

    renamed = Feature("gene", Location.simple(0, 4), (Qualifier("label", "new"),))
    assert replace_feature(with_two, 0, renamed).features == (renamed, second)
    assert remove_feature(with_two, 0).features == (second,)

    with pytest.raises(ValueError, match="outside the sequence"):
        add_feature(record, Feature("gene", Location.simple(5, 20)))
    with pytest.raises(IndexError):
        remove_feature(record, 0)


# --------------------------------------------------------------------------- typed input


@pytest.mark.parametrize(
    ("text", "expected"),
    [
        ("acgt", "ACGT"),
        ("  ACG T\n", "ACGT"),
        ("        1 atgaccatga ttacgccaag\n       21 cttgc", "ATGACCATGATTACGCCAAGCTTGC"),
        ("", ""),
        ("acgu", "ACGU"),
        ("RYN", "RYN"),
    ],
)
def test_parse_bases(text: str, expected: str) -> None:
    assert parse_bases(text) == expected


@pytest.mark.parametrize("text", ["ACG-T", "ACGX", ">name\nACGT", "5'-ACGT-3'"])
def test_parse_bases_rejects_other_text(text: str) -> None:
    with pytest.raises(ValueError, match="unexpected symbols"):
        parse_bases(text)


@pytest.mark.parametrize(
    ("text", "expected"),
    [
        ("11..40", Location.simple(10, 40)),
        (" 11 .. 40 ", Location.simple(10, 40)),
        ("11-40", Location.simple(10, 40)),
        ("90", Location.simple(89, 90)),
        ("60^61", Location.simple(60, 60)),
        ("complement(51..80)", Location.simple(50, 80, Strand.REVERSE)),
        ("<5..25", Location((Segment(4, 25, fuzzy_start=True),))),
        ("join(111..120,1..10)", Location((Segment(110, 120), Segment(0, 10)))),
        ("111..10", Location((Segment(110, 120), Segment(0, 10)))),
        (
            "complement(join(115..120,1..6))",
            Location((Segment(0, 6, Strand.REVERSE), Segment(114, 120, Strand.REVERSE))),
        ),
        ("order(1..3,7..9)", Location((Segment(0, 3), Segment(6, 9)), JoinOperator.ORDER)),
    ],
)
def test_parse_location(text: str, expected: Location) -> None:
    assert parse_location(text, 120, circular=True) == expected


@pytest.mark.parametrize(
    ("text", "circular", "message"),
    [
        ("", True, "Enter a location"),
        ("abc", True, "not a valid location"),
        ("0..5", True, "not a valid location"),
        ("5..200", True, r"5\.\.200 lies outside the sequence \(120 bases\)"),
        ("111..10", False, "not a valid location"),  # only circular molecules wrap
        ("J00194.1:1..5", True, "not a valid location"),
    ],
)
def test_parse_location_rejects_what_does_not_fit(text: str, circular: bool, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        parse_location(text, 120, circular=circular)


def test_location_on_a_given_strand() -> None:
    forward = Location((Segment(110, 120), Segment(0, 10)))
    reverse = Location((Segment(0, 10, Strand.REVERSE), Segment(110, 120, Strand.REVERSE)))
    assert forward.on_strand(Strand.REVERSE) == reverse
    assert reverse.on_strand(Strand.FORWARD) == forward
    assert forward.on_strand(Strand.FORWARD) == forward
    assert reverse.on_strand(Strand.REVERSE) == reverse
    assert reverse.to_insdc() == "complement(join(111..120,1..10))"
