"""Making ends blunt or A/T-tailed, and why two ends do not fit (core/cloning/construct.py).

Expected values and their sources (see tests/reference/README.md):

- Fill-in and trimming are textbook biochemistry: a polymerase with dNTPs (Klenow, T4 DNA
  polymerase) completes the short strand of a 5' overhang, so the end is blunt and the
  overhang bases are double-stranded; a 3' overhang is chewed away (T4 DNA polymerase,
  Klenow exo, mung bean nuclease), so the bases are gone.
- Filled-in EcoRI ends ligate to ``GAATTAATTC``, filled-in HindIII ends to ``AAGCTAGCTT``,
  which holds the NheI site ``GCTAGC``: both are well-known pitfalls of fill-in cloning. The
  rings are written out by hand from the REBASE cut positions (G^AATTC, A^AGCTT).
- Tailing: Taq and other polymerases without proofreading add a single A to each 3' end of a
  blunt product, a T-vector carries a 3' T at each end (TA cloning). The expected spans are
  written out by hand from the drawn molecule: a 3' tail protrudes on the top strand at the
  right end and on the bottom strand at the left end, so the span grows by the tail base at
  the right and by its complement at the left. Two T ends are not complementary, which is why
  a T-vector cannot close on itself.
"""

from __future__ import annotations

import pytest

from core.analysis.digest import digest
from core.analysis.restriction import EndKind, Enzyme, rebase_enzymes
from core.cloning.construct import (
    Blunting,
    End,
    Part,
    assemble_unique,
    joins,
    mismatch,
    parts_from_digest,
)
from core.model import SequenceRecord, Topology
from core.model.feature import Feature
from core.model.location import Location, Segment, Strand

FIVE = End(EndKind.FIVE_PRIME, 4, True)
THREE = End(EndKind.THREE_PRIME, 4, True)
BLUNT = End(EndKind.BLUNT, 0, True)
ONE_THREE = End(EndKind.THREE_PRIME, 1)


@pytest.fixture(scope="module")
def enzymes() -> dict[str, Enzyme]:
    return {enzyme.name: enzyme for enzyme in rebase_enzymes().enzymes}


def _cut(sequence: str, enzymes, name: str):
    record = SequenceRecord("v", sequence, Topology.CIRCULAR)
    (part,) = parts_from_digest(record, digest(sequence, [enzymes[name]], circular=True))
    return part


# --- filling in a 5' overhang: the span stays, the end is blunt --------------------------------


def test_filling_in_a_five_prime_overhang_keeps_the_span_and_the_phosphate() -> None:
    part = Part("p", "AATTCGGGGGAATT", FIVE, FIVE)
    left = part.blunted(left=Blunting.FILL_IN)
    assert left.sequence == part.sequence
    assert (left.left, left.right) == (BLUNT, FIVE)
    both = part.blunted(Blunting.FILL_IN, Blunting.FILL_IN)
    assert (both.left, both.right) == (BLUNT, BLUNT)
    assert both.name == "p (left end filled in, right end filled in)"
    assert part.blunted().name == "p"  # nothing asked, nothing changed


def test_filled_in_ecori_ends_ligate_to_gaattaattc(enzymes) -> None:
    # CCCG^AATTCAAAA: the ring is cut once; its span is AATTC AAAA CCCG AATT (17 bases).
    cut = _cut("CCCGAATTCAAAA", enzymes, "EcoRI")
    assert cut.sequence == "AATTCAAAACCCGAATT"
    ring = assemble_unique([cut.blunted(Blunting.FILL_IN, Blunting.FILL_IN)], circular=True)
    # 13 bases and the four of the overhang twice: G AATT AATT C.
    assert ring.record.sequence == "AATTCAAAACCCGAATT"
    assert "GAATTAATTC" in ring.record.sequence + ring.record.sequence[:9]


def test_filled_in_hindiii_ends_make_an_nhei_site(enzymes) -> None:
    cut = _cut("CCAAGCTTGG", enzymes, "HindIII")
    assert cut.sequence == "AGCTTGGCCAAGCT"
    ring = assemble_unique([cut.blunted(Blunting.FILL_IN, Blunting.FILL_IN)], circular=True)
    wrapped = ring.record.sequence + ring.record.sequence[:5]
    assert "AAGCTAGCTT" in wrapped and "GCTAGC" in wrapped
    # Without the treatment the ends are the cut and the ring is the original.
    assert assemble_unique([cut], circular=True).record.sequence == "AGCTTGGCCA"


# --- trimming: the overhang bases are gone --------------------------------------------------


def test_trimming_a_three_prime_overhang_removes_its_bases() -> None:
    # KpnI GGTAC^C: the left piece ends in the 3' overhang GTAC, the right one starts with
    # the bottom strand's GTAC protruding, so its span starts with those four bases.
    right_piece = Part("p", "GTACCAAAA", THREE, End())
    trimmed = right_piece.blunted(left=Blunting.TRIM)
    assert trimmed.sequence == "CAAAA"
    assert trimmed.left == BLUNT
    left_piece = Part("q", "AAAAGGTAC", End(), THREE)
    trimmed = left_piece.blunted(right=Blunting.TRIM)
    assert trimmed.sequence == "AAAAG"
    assert trimmed.right == BLUNT
    assert trimmed.name == "q (right end trimmed)"


def test_trimming_a_five_prime_overhang_removes_its_bases_too() -> None:
    # Mung bean nuclease takes either kind of overhang.
    part = Part("p", "AATTCGGGGGAATT", FIVE, FIVE)
    trimmed = part.blunted(Blunting.TRIM, Blunting.TRIM)
    assert trimmed.sequence == "CGGGGG"
    assert (trimmed.left, trimmed.right) == (BLUNT, BLUNT)


def test_trimming_clips_the_features_and_marks_them_partial() -> None:
    def feature(start: int, end: int) -> Feature:
        return Feature("misc_feature", Location((Segment(start, end, Strand.FORWARD),)), ())

    inside = feature(1, 3)  # lies in the trimmed bases: gone
    across = feature(2, 8)  # reaches into the trimmed bases: shortened, partial
    clear = feature(5, 9)  # untouched: moves by the four bases
    part = Part("p", "GTACCAAAAGGT", THREE, End(), (inside, across, clear))
    trimmed = part.blunted(left=Blunting.TRIM)
    assert len(trimmed.sequence) == 8
    spans = sorted((f.location.start, f.location.end) for f in trimmed.features)
    assert spans == [(0, 4), (1, 5)]
    partial = next(f for f in trimmed.features if f.location.start == 0)
    assert partial.location.segments[0].fuzzy_start


def test_a_treatment_that_does_not_fit_the_end_is_refused() -> None:
    part = Part("p", "GTACCAAAAGGTAC", THREE, THREE)
    with pytest.raises(ValueError, match="5' overhang"):
        part.blunted(left=Blunting.FILL_IN)
    with pytest.raises(ValueError, match="blunt"):
        Part("b", "ACGTACGT").blunted(right=Blunting.TRIM)


# --- A/T tailing: one base protrudes at each 3' end -------------------------------------------


def test_a_tailing_adds_one_base_to_each_three_prime_end() -> None:
    # Drawn out, the A-tailed product of GGATCC is
    #   top    5'-GGATCCA-3'
    #   bottom 3'-ACCTAGG-5'   so the span is T GGATCC A.
    tailed = Part("p", "GGATCC").tailed("a")
    assert tailed.sequence == "TGGATCCA"
    assert (tailed.left, tailed.right) == (ONE_THREE, ONE_THREE)
    # Both 3' ends protrude with an A, whichever strand carries it.
    assert (tailed.left_overhang, tailed.right_overhang) == ("A", "A")
    assert tailed.name == "p (A-tailed)"


def test_t_tailing_keeps_the_phosphates_and_moves_the_features() -> None:
    feature = Feature("misc_feature", Location((Segment(0, 6, Strand.FORWARD),)), ())
    part = Part("v", "GGGCCC", BLUNT, BLUNT, (feature,))
    tailed = part.tailed("T")
    assert tailed.sequence == "AGGGCCCT"
    assert (tailed.left_overhang, tailed.right_overhang) == ("T", "T")
    assert tailed.left.phosphate and tailed.right.phosphate
    assert [(f.location.start, f.location.end) for f in tailed.features] == [(1, 7)]


def test_a_t_tailed_vector_takes_an_a_tailed_insert_but_not_itself() -> None:
    vector = Part("v", "GGGCCC", BLUNT, BLUNT).tailed("T")
    insert = Part("i", "ATGC").tailed("A")
    assert joins(vector, insert) and joins(insert, vector)
    # Two T overhangs are not complementary: the vector cannot close on itself.
    assert not joins(vector, vector)
    assert mismatch(vector, vector).code == "construct.mismatch_bases"


def test_tailing_an_end_that_is_not_blunt_or_a_bad_base_is_refused() -> None:
    with pytest.raises(ValueError, match="blunt"):
        Part("p", "GTACCAAAAGGTAC", THREE, THREE).tailed("A")
    with pytest.raises(ValueError, match="one base"):
        Part("p", "GGATCC").tailed("AT")
    with pytest.raises(ValueError, match="one base"):
        Part("p", "GGATCC").tailed("N")


# --- why two ends do not fit ----------------------------------------------------------------


def test_ends_that_fit_have_no_reason(enzymes) -> None:
    cut = _cut("CCCGAATTCAAAA", enzymes, "EcoRI")
    assert mismatch(cut, cut) is None


@pytest.mark.parametrize(
    ("a", "b", "code", "params"),
    [
        (Part("a", "ACGT"), Part("b", "AATTCGGGG", FIVE), "construct.mismatch_blunt", {}),
        (
            Part("a", "GGGGAATT", End(), FIVE),
            Part("b", "GTACCGGGG", THREE),
            "construct.mismatch_kind",
            {"first": "5'", "second": "3'"},
        ),
        (
            Part("a", "GGGGAATT", End(), FIVE),
            Part("b", "AACGGGG", End(EndKind.FIVE_PRIME, 2, True)),
            "construct.mismatch_size",
            {"first": 4, "second": 2},
        ),
        (
            Part("a", "GGGGAATT", End(), FIVE),
            Part("b", "AGCTCGGGG", FIVE),
            "construct.mismatch_bases",
            {"first": "AATT", "second": "AGCT"},
        ),
    ],
)
def test_a_misfit_names_its_reason_by_code(a, b, code, params) -> None:
    reason = mismatch(a, b)
    assert (reason.code, dict(reason.params)) == (code, params)


def test_trimming_cannot_leave_nothing() -> None:
    part = Part(
        "tiny", "AATTAATT", End(EndKind.FIVE_PRIME, 4, True), End(EndKind.FIVE_PRIME, 4, True)
    )
    with pytest.raises(ValueError, match="nothing"):
        part.blunted(Blunting.TRIM, Blunting.TRIM)
