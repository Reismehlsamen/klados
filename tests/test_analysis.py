"""Search and translation.

Positions and proteins were worked out by hand from the reference construct (see
tests/reference/README.md): the restriction sites of the pUC multiple cloning site and
the start of the lacZ alpha fragment.
"""

from __future__ import annotations

import random

import pytest

from core.analysis import FRAMES, Match, find_matches, translate, translate_frame
from core.model import Location, Segment, Strand, reverse_complement

# --------------------------------------------------------------------------- search


def _spans(matches: list[Match]) -> list[str]:
    return [match.location.to_insdc() for match in matches]


@pytest.mark.parametrize(
    ("pattern", "expected"),
    [
        ("AAGCTT", "18..23"),  # HindIII
        ("CTGCAG", "30..35"),  # PstI
        ("GTCGAC", "36..41"),  # SalI
        ("GGATCC", "48..53"),  # BamHI
        ("CCCGGG", "53..58"),  # SmaI
        ("GAATTC", "69..74"),  # EcoRI
        ("gaattc", "69..74"),
        ("GAA TTC", "69..74"),
        ("GTYRAC", "36..41"),  # HincII: Y = C or T, R = A or G
        ("GTNNAC", "36..41"),
    ],
)
def test_sites_of_the_cloning_site(reference_sequence: str, pattern: str, expected: str) -> None:
    matches = find_matches(reference_sequence, pattern, circular=True)
    # these sites read the same on both strands and are reported once
    assert _spans(matches) == [expected]
    assert matches[0].mismatches == 0


def test_match_on_the_bottom_strand(reference_sequence: str) -> None:
    # the first ten bases of the reverse feature "revA", complement(51..80)
    matches = find_matches(reference_sequence, "GCCAGTGAAT")
    assert [match.location for match in matches] == [Location.simple(70, 80, Strand.REVERSE)]
    assert find_matches(reference_sequence, "GCCAGTGAAT", both_strands=False) == []


def test_match_across_the_origin(reference_sequence: str) -> None:
    # the last five bases followed by the first five
    pattern = "GCGTT" + "ATGAC"
    assert find_matches(reference_sequence, pattern) == []
    (match,) = find_matches(reference_sequence, pattern, circular=True)
    assert match.location == Location((Segment(115, 120), Segment(0, 5)))

    (reverse,) = find_matches(reference_sequence, reverse_complement(pattern), circular=True)
    assert reverse.location.to_insdc() == "complement(join(116..120,1..5))"


def test_mismatches() -> None:
    sequence = "AAAGAATTCAAAGAGTTCAAA"
    assert _spans(find_matches(sequence, "GAATTC")) == ["4..9"]

    matches = find_matches(sequence, "GAATTC", max_mismatches=1)
    assert [(m.location.to_insdc(), m.mismatches) for m in matches] == [("4..9", 0), ("13..18", 1)]


def test_matches_are_ordered_by_position() -> None:
    matches = find_matches("ACGTTTAC", "AC")
    # AC at 1 and 7 on the top strand; GT (its reverse complement) at 3
    assert _spans(matches) == ["1..2", "complement(3..4)", "7..8"]


def test_unknown_bases_in_the_sequence_are_not_hits() -> None:
    sequence = "ACGNACGT"
    assert _spans(find_matches(sequence, "GNAC", both_strands=False)) == ["3..6"]
    # N in the sequence could be anything, so it is not reported as a T
    assert find_matches(sequence, "GTAC", both_strands=False) == []
    (match,) = find_matches(sequence, "GTAC", both_strands=False, max_mismatches=1)
    assert (match.location.to_insdc(), match.mismatches) == ("3..6", 1)
    # R in the sequence is A or G: covered by R and by N, not by A
    assert _spans(find_matches("CCRCC", "CNC", both_strands=False)) == ["2..4"]
    assert find_matches("CCRCC", "CAC", both_strands=False) == []


def test_rna_and_dna_spellings_are_interchangeable() -> None:
    assert _spans(find_matches("ACGUACGU", "GTAC", both_strands=False)) == ["3..6"]
    assert _spans(find_matches("ACGTACGT", "GUAC", both_strands=False)) == ["3..6"]


def test_nothing_to_find() -> None:
    assert find_matches("ACGT", "") == []
    assert find_matches("ACGT", "ACGTA") == []
    assert find_matches("ACGT", "ACGTA", circular=True) == []
    assert find_matches("", "A") == []
    with pytest.raises(ValueError, match="unexpected symbols"):
        find_matches("ACGT", "AC?T")


def _oracle(sequence: str, pattern: str, circular: bool, limit: int) -> set[tuple[int, int, int]]:
    """A plain, independent search: every strand, every start, every position."""
    bases = {
        "A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "S": "CG", "W": "AT",
        "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
    }  # fmt: skip
    hits = set()
    length, size = len(sequence), len(pattern)
    variants = [(pattern, 1)]
    if reverse_complement(pattern) != pattern:
        variants.append((reverse_complement(pattern), -1))
    for wanted, strand in variants:
        for start in range(length if circular else length - size + 1):
            wrong = sum(
                not set(bases[sequence[(start + i) % length]]) <= set(bases[wanted[i]])
                for i in range(size)
            )
            if wrong <= limit:
                hits.add((start, strand, wrong))
    return hits


def test_search_agrees_with_a_plain_search_on_random_input() -> None:
    rng = random.Random(5)
    for _ in range(300):
        sequence = "".join(rng.choices("ACGTN", weights=(10, 10, 10, 10, 1), k=rng.randint(8, 50)))
        pattern = "".join(rng.choices("ACGTRYN", k=rng.randint(1, 6)))
        circular = rng.random() < 0.5
        limit = rng.randint(0, 2)

        found = {
            (
                match.location.on_top_strand().segments[0].start,
                int(match.location.strand or 0),
                match.mismatches,
            )
            for match in find_matches(sequence, pattern, circular=circular, max_mismatches=limit)
        }
        assert found == _oracle(sequence, pattern, circular, limit), (sequence, pattern)


# --------------------------------------------------------------------------- translation


@pytest.mark.parametrize(
    ("sequence", "protein"),
    [
        ("ATGAAACCCGGGTTTTAG", "MKPGF*"),
        ("atgaaacccgggttttag", "MKPGF*"),
        ("AUGAAACCCGGGUUUUAG", "MKPGF*"),
        ("ATGAA", "M"),  # the incomplete codon at the end is left out
        ("AT", ""),
        ("", ""),
        ("GCN", "A"),  # all four readings are alanine
        ("NNN", "X"),
        ("TAATAGTGA", "***"),
    ],
)
def test_translate(sequence: str, protein: str) -> None:
    assert translate(sequence) == protein


def test_reading_frames_of_the_reference_construct(reference_sequence: str) -> None:
    assert (
        translate_frame(reference_sequence, 1).protein == "MTMITPSLHACRSTLEDPRVPSSNSLAVVLQRRDWENPGV"
    )
    # from the second base: TGA CCA TGA TTA CGC CAA GCT TGC ATG ...
    assert (
        translate_frame(reference_sequence, 2).protein == "*P*LRQACMPAGRL*RIPGYRARIHWPSFYNVVTGKTLA"
    )


SHORT = "ATGAAACCCGGGTTTTAG"  # reverse complement: CTAAAACCCGGGTTTCAT


@pytest.mark.parametrize(
    ("frame", "protein"),
    [
        (1, "MKPGF*"),  # ATG AAA CCC GGG TTT TAG
        (2, "*NPGF"),  # TGA AAC CCG GGT TTT
        (3, "ETRVL"),  # GAA ACC CGG GTT TTA
        (-1, "LKPGFH"),  # CTA AAA CCC GGG TTT CAT
        (-2, "*NPGF"),  # TAA AAC CCG GGT TTC
        (-3, "KTRVS"),  # AAA ACC CGG GTT TCA
    ],
)
def test_all_six_frames(frame: int, protein: str) -> None:
    translation = translate_frame(SHORT, frame)
    assert translation.protein == protein
    assert translation.frame == frame
    assert frame in FRAMES


def test_codon_positions() -> None:
    assert translate_frame(SHORT, 1).codon_start(0) == 0
    assert translate_frame(SHORT, 2).codon_start(1) == 4
    # the bottom strand is read from the high coordinates down
    assert translate_frame(SHORT, -1).codon_start(0) == 15
    assert translate_frame(SHORT, -1).codon_start(5) == 0
    assert translate_frame(SHORT, -2).codon_start(0) == 14


def test_residues_are_placed_at_the_middle_base_of_their_codon() -> None:
    plus_1 = translate_frame(SHORT, 1)
    assert plus_1.residues_between(0, 18) == [
        (1, "M"), (4, "K"), (7, "P"), (10, "G"), (13, "F"), (16, "*"),
    ]  # fmt: skip
    assert plus_1.residues_between(4, 11) == [(4, "K"), (7, "P"), (10, "G")]
    assert plus_1.residues_between(5, 7) == []
    assert plus_1.residues_between(17, 40) == []

    assert translate_frame(SHORT, 2).residues_between(0, 18) == [
        (2, "*"), (5, "N"), (8, "P"), (11, "G"), (14, "F"),
    ]  # fmt: skip

    # frame -1 reads CTA from positions 16..18, so L sits at 17 (index 16), H at 2 (index 1)
    minus_1 = translate_frame(SHORT, -1)
    assert minus_1.residues_between(0, 18) == [
        (1, "H"), (4, "F"), (7, "G"), (10, "P"), (13, "K"), (16, "L"),
    ]  # fmt: skip
    assert minus_1.residues_between(4, 11) == [(4, "F"), (7, "G"), (10, "P")]

    assert translate_frame(SHORT, -2).residues_between(0, 18) == [
        (3, "F"), (6, "G"), (9, "P"), (12, "N"), (15, "*"),
    ]  # fmt: skip


def test_every_residue_is_reported_exactly_once_across_rows() -> None:
    rng = random.Random(3)
    sequence = "".join(rng.choices("ACGT", k=127))
    for frame in FRAMES:
        translation = translate_frame(sequence, frame)
        whole = translation.residues_between(0, len(sequence))
        assert len(whole) == len(translation.protein)
        in_rows = []
        for start in range(0, len(sequence), 30):
            in_rows.extend(translation.residues_between(start, start + 30))
        assert in_rows == whole


def test_unknown_frame() -> None:
    with pytest.raises(ValueError, match="no reading frame 4"):
        translate_frame(SHORT, 4)
    with pytest.raises(ValueError, match="no reading frame 0"):
        translate_frame(SHORT, 0)
