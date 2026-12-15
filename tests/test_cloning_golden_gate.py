"""Golden Gate: type IIS enzymes, fusion sites and the ring (core/cloning/golden_gate.py).

Expected values and their sources (see tests/reference/README.md):

- What an enzyme does is derived from REBASE's cut positions, never typed in: BsaI
  ``GGTCTC(1/5)``, BbsI ``GAAGAC(2/6)``, SapI ``GCTCTTC(1/4)``. The hand-written sequences
  below put the site at position 6, so the cuts and the overhang follow by counting:
  BsaI cuts at 13 and 17 and leaves ``ATGC``, BbsI at 14 and 18, SapI at 14 and 17 and
  leaves three bases, ``ATG``.
- The site counts of pUC19 (NCBI L09137.2) and pBR322 (NCBI J01749.1) were checked on
  2026-12-02 against Biopython's REBASE-derived tables: pUC19 BsaI 1 (cut at 1760,
  overhang ``ACCG``), BsmBI/Esp3I 2 (``CGCG``, ``TCCC``), BbsI 0, SapI 1 (``GCT``),
  BtgZI 0, PaqCI 0; pBR322 BsaI 1 (3427, ``ACCG``), BsmBI 1 (2116, ``TCCC``), BbsI 3,
  SapI 1, BtgZI 3, PaqCI 0.
- The round trip is checked against a sequence put together by hand from the parts, as
  ``tests/test_cloning_primers.py`` does for the other methods: the ring is the vector
  from its own left fusion site, then each insert without the fusion site it shares with
  the part before it.
- The rules for a set of overhangs are those of NEB's Golden Gate protocols (E1601,
  E1602) and of Engler et al. 2009 (PLoS ONE 4:e5553): no palindrome, none twice, none
  the reverse complement of another, and no two one substitution apart.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from core.analysis.restriction import EndKind, Enzyme, find_cut_sites, rebase_enzymes
from core.analysis.search import find_matches
from core.cloning.construct import End, Part
from core.cloning.golden_gate import (
    DEFAULT_PMOL,
    GoldenGatePlan,
    check_overhangs,
    count_sites,
    design_golden_gate_primers,
    golden_gate_tail,
    golden_gate_vector,
    mass_ng,
    plan_golden_gate,
    type_iis,
)
from core.io import read_file
from core.messages import Message
from core.model import Feature, Location, Qualifier, SequenceRecord, Topology, reverse_complement

# Two hand-written inserts without a site of any enzyme used here, 180 bp each.
INSERT1 = (
    "ATGAAACTGACCGTTAAAGGTCAAGACCTGAACGAAGTTTTCAAACTGGCTGGTAAAGAA"
    "GTTGCTGAAGCTCTGGGTATCGACCTGAAAGCTGTTGACGCTACCGTTGAAAAACTGGAA"
    "GCTCTGGGTATCAAAGTTACCGTTGACGAAGCTAAAGAACTGATCGACAAAGTTAAAGCT"
)
INSERT2 = (
    "ATGTCTAAAGGTGAAGAACTGTTCACCGGTGTTGTTCCAATCCTGGTTGAACTGGACGGT"
    "GACGTTAACGGTCACAAATTCTCTGTTTCTGGTGAAGGTGAAGGTGACGCTACCTACGGT"
    "AAACTGACCCTGAAATTCATCTGCACCACCGGTAAACTGCCAGTTCCATGGCCAACCCTG"
)
# The piece of the destination vector that stays, between its two fusion sites.
BACKBONE = "CCTGCAGGTCGACTCTAGAGGATCCCCGGGTACCGAGCTCGAATTCACTGGCCGTCGTTTT"


@pytest.fixture(scope="module")
def enzymes() -> dict[str, Enzyme]:
    return {enzyme.name: enzyme for enzyme in rebase_enzymes().enzymes}


@pytest.fixture(scope="module")
def puc19(reference_dir: Path) -> SequenceRecord:
    return read_file(reference_dir / "pUC19_L09137.2.gb").records[0]


@pytest.fixture(scope="module")
def pbr322(reference_dir: Path) -> SequenceRecord:
    return read_file(reference_dir / "pBR322_J01749.1.gb").records[0]


def _overhang_end(size: int) -> End:
    """A cut end with a 5' overhang of ``size`` bases, as a type IIS enzyme leaves it."""
    return End(EndKind.FIVE_PRIME, size, True)


def _part(name: str, left: str, middle: str, right: str) -> Part:
    """A part whose span is its left fusion site, its middle and its right fusion site."""
    end = _overhang_end(len(left))
    return Part(name, left + middle + right, end, end)


# --- what the enzyme does ---------------------------------------------------------------


@pytest.mark.parametrize(
    ("name", "spacer", "overhang", "distance", "top", "bottom"),
    [
        ("BsaI", "A", "ATGC", 1, 13, 17),
        ("BbsI", "TT", "ATGC", 2, 14, 18),
        ("SapI", "T", "ATG", 1, 14, 17),
    ],
)
def test_cut_and_overhang_come_from_the_enzyme_data(
    enzymes, name, spacer, overhang, distance, top, bottom
) -> None:
    enzyme = enzymes[name]
    shape = type_iis(enzyme)
    assert (shape.distance, shape.overhang) == (distance, len(overhang))
    assert shape.distance == enzyme.cuts[0].top - len(enzyme.site)
    assert shape.overhang == enzyme.cuts[0].bottom - enzyme.cuts[0].top

    sequence = "AAAAAA" + enzyme.site + spacer + overhang + "C" * 10
    (site,) = find_cut_sites(sequence, [enzyme])
    assert site.site_start == 6
    assert (site.top, site.bottom) == (top, bottom)
    assert site.overhang == overhang
    assert site.end_kind is EndKind.FIVE_PRIME


def test_enzymes_that_cannot_do_golden_gate(enzymes) -> None:
    with pytest.raises(ValueError, match="beside its site"):
        type_iis(enzymes["EcoRI"])  # cuts inside its own site
    with pytest.raises(ValueError, match="both sides"):
        type_iis(enzymes["BceSIV"])  # GCAGC, cuts on both sides
    with pytest.raises(ValueError, match="single sequence"):
        type_iis(enzymes["BstXI"])  # CCANNNNNNTGG
    with pytest.raises(ValueError, match="5' overhang"):
        type_iis(enzymes["MlyI"])  # GAGTC(5/5), cuts beside its site but leaves it blunt


# --- sites inside the parts -------------------------------------------------------------


@pytest.mark.parametrize(
    ("plasmid", "name", "count"),
    [
        ("puc19", "BsaI", 1),
        ("puc19", "BsmBI", 2),
        ("puc19", "Esp3I", 2),
        ("puc19", "BbsI", 0),
        ("puc19", "SapI", 1),
        ("puc19", "BtgZI", 0),
        ("puc19", "PaqCI", 0),
        ("pbr322", "BsaI", 1),
        ("pbr322", "BsmBI", 1),
        ("pbr322", "BbsI", 3),
        ("pbr322", "SapI", 1),
        ("pbr322", "BtgZI", 3),
        ("pbr322", "PaqCI", 0),
    ],
)
def test_internal_sites_of_the_reference_plasmids(request, enzymes, plasmid, name, count) -> None:
    record = request.getfixturevalue(plasmid)
    found = count_sites(record.sequence, enzymes[name], name=plasmid, circular=True)
    assert len(found.cuts) == count
    assert found.is_clean is (count == 0)


@pytest.mark.parametrize(
    ("plasmid", "name", "top", "overhang"),
    [
        ("puc19", "BsaI", 1760, "ACCG"),
        ("puc19", "SapI", 690, "GCT"),
        ("pbr322", "BsaI", 3427, "ACCG"),
        ("pbr322", "BsmBI", 2116, "TCCC"),
    ],
)
def test_where_the_single_sites_lie(request, enzymes, plasmid, name, top, overhang) -> None:
    record = request.getfixturevalue(plasmid)
    (site,) = count_sites(record.sequence, enzymes[name], circular=True).cuts
    assert (site.top, site.overhang) == (top, overhang)


def test_pucs_bsmbi_overhangs(enzymes, puc19) -> None:
    found = count_sites(puc19.sequence, enzymes["BsmBI"], circular=True)
    assert sorted(site.overhang for site in found.cuts) == ["CGCG", "TCCC"]


# --- the tail ---------------------------------------------------------------------------


def test_tail_is_filler_site_spacer_overhang(enzymes) -> None:
    enzyme = enzymes["BsaI"]
    tail = golden_gate_tail(enzyme, "AATG")
    assert tail.endswith(enzyme.site + tail[-5] + "AATG")
    assert len(tail) == 6 + len(enzyme.site) + 1 + 4
    # The tail must hold the site exactly once, or the enzyme would cut it twice.
    assert len(find_matches(tail, enzyme.site, both_strands=True)) == 1


def test_tail_refuses_an_overhang_of_the_wrong_length(enzymes) -> None:
    with pytest.raises(ValueError, match="leaves 3 bases"):
        golden_gate_tail(enzymes["SapI"], "AATG")


# --- the round trip ---------------------------------------------------------------------


@pytest.fixture(scope="module")
def assembly(enzymes) -> tuple[GoldenGatePlan, str]:
    """Two inserts with BsaI tails and a destination vector, and the ring by hand."""
    enzyme = enzymes["BsaI"]
    first = design_golden_gate_primers(INSERT1, 0, len(INSERT1), enzyme, "AATG", "GCTT")
    second = design_golden_gate_primers(INSERT2, 0, len(INSERT2), enzyme, "GCTT", "TACT")
    parts = [
        _part("pDest", "TACT", BACKBONE, "AATG"),
        first[0].part("insert 1"),
        second[0].part("insert 2"),
    ]
    expected = "TACT" + BACKBONE + "AATG" + INSERT1 + "GCTT" + INSERT2
    return plan_golden_gate(enzyme, parts, name="Assembly"), expected


def test_the_ring_is_the_sequence_built_by_hand(assembly) -> None:
    plan, expected = assembly
    assert plan.problems == ()
    assert plan.warnings == ()
    assert plan.product is not None
    assert plan.product.record.sequence == expected
    assert plan.product.record.is_circular


def test_the_order_follows_the_fusion_sites(assembly) -> None:
    plan, _ = assembly
    assert plan.order == ("pDest", "insert 1", "insert 2")
    assert plan.overhangs == ("TACT", "AATG", "GCTT")
    assert [j.shared for j in plan.product.junctions] == ["AATG", "GCTT", "TACT"]


def test_the_product_is_inert_to_further_digestion(assembly, enzymes) -> None:
    plan, _ = assembly
    assert count_sites(plan.product.record.sequence, enzymes["BsaI"], circular=True).is_clean
    # The site sits in the primer tail, which is cut off, so it is gone from the product.
    assert find_matches(plan.product.record.sequence, enzymes["BsaI"].site, circular=True) == []


def test_an_insert_turned_round_still_finds_its_place(enzymes) -> None:
    enzyme = enzymes["BsaI"]
    first = design_golden_gate_primers(INSERT1, 0, len(INSERT1), enzyme, "AATG", "GCTT")
    second = design_golden_gate_primers(INSERT2, 0, len(INSERT2), enzyme, "GCTT", "TACT")
    parts = [
        _part("pDest", "TACT", BACKBONE, "AATG"),
        second[0].part("insert 2"),
        first[0].part("insert 1").flipped(),
    ]
    plan = plan_golden_gate(enzyme, parts, name="Assembly")
    assert plan.problems == ()
    assert plan.order == ("pDest", "insert 1", "insert 2")


def test_an_internal_site_is_reported(enzymes) -> None:
    enzyme = enzymes["BsaI"]
    broken = _part("insert 1", "AATG", INSERT1 + enzyme.site + "AGCTC" + INSERT1, "GCTT")
    plan = plan_golden_gate(
        enzyme, [_part("pDest", "GCTT", BACKBONE, "AATG"), broken], name="Assembly"
    )
    assert any("1 site(s) of BsaI inside it" in problem for problem in plan.problems)
    assert plan.product is not None  # it would still ligate; it is the digest that fails


def test_methylation_is_read_for_every_part_and_the_product(enzymes) -> None:
    """``methylation`` may be given once; every part and the product must still see it.

    ``CCAGGTCTC`` holds Dcm's motif ``CCWGG`` overlapping the site of BsaI, for which
    REBASE gives the effect as variable, so with Dcm the site counts as uncertain and
    without it does not. A plan given a generator must come out as one given a list; a
    generator read twice would look like DNA that carries no methylation at all.
    """
    enzyme = enzymes["BsaI"]
    parts = [
        _part("pDest", "GCTT", BACKBONE, "AATG"),
        _part("insert", "AATG", INSERT1 + "CCAGGTCTCAAA", "GCTT"),
    ]
    from_list = plan_golden_gate(enzyme, parts, methylation=["Dcm"])
    from_generator = plan_golden_gate(enzyme, parts, methylation=(name for name in ["Dcm"]))
    # The site is in the second part and in the product, so both come after the first read.
    assert [len(count.uncertain) for count in from_list.sites] == [0, 1, 1]
    assert [len(count.uncertain) for count in from_generator.sites] == [0, 1, 1]
    assert from_generator.warnings == from_list.warnings
    assert from_generator.problems == from_list.problems
    assert any("methylation may stop BsaI" in warning for warning in from_list.warnings)


def test_a_part_that_fits_nowhere(enzymes) -> None:
    plan = plan_golden_gate(
        enzymes["BsaI"],
        [_part("pDest", "TACT", BACKBONE, "AATG"), _part("insert", "CCAG", INSERT1, "TACT")],
        name="Assembly",
    )
    assert plan.product is None
    assert any("right overhang AATG" in problem for problem in plan.problems)


# --- the overhangs ----------------------------------------------------------------------


def test_a_good_set_passes() -> None:
    assert check_overhangs(["AATG", "GCTT", "TACT"]) == ((), ())


@pytest.mark.parametrize(
    ("overhangs", "expected"),
    [
        (["AATT", "GCTT"], "own reverse complement"),  # palindromic
        (["AATG", "GCTT", "AATG"], "the same overhang"),  # twice
        (["AATG", "AATC"], "differ in one base"),  # Hamming distance 1
        (["AATG", "CATT"], "reverse complements"),  # AATG is the reverse complement
        (["AATG", "CATA"], "one base from being reverse complements"),
    ],
)
def test_sets_that_are_refused(overhangs, expected) -> None:
    problems, _ = check_overhangs(overhangs)
    assert any(expected in problem for problem in problems), problems


def test_badly_ligating_shapes_are_only_a_warning() -> None:
    problems, warnings = check_overhangs(["TGGA", "AATG", "GCTT"])
    assert problems == ()
    assert any("ligate very badly" in warning for warning in warnings)


def test_a_palindrome_in_the_plan_is_a_problem(enzymes) -> None:
    plan = plan_golden_gate(
        enzymes["BsaI"],
        [_part("pDest", "AATT", BACKBONE, "AATT"), _part("insert", "AATT", INSERT1, "AATT")],
        name="Assembly",
    )
    assert any("own reverse complement" in problem for problem in plan.problems)


# --- amounts ----------------------------------------------------------------------------


def test_amounts_use_the_pmol_formula(assembly) -> None:
    plan, _ = assembly
    # NEB E1601: 0.05 pmol of each fragment; ng = pmol * bp * 650 / 1000.
    assert [(amount.name, amount.bp) for amount in plan.amounts] == [
        ("pDest", len(BACKBONE) + 8),
        ("insert 1", len(INSERT1) + 8),
        ("insert 2", len(INSERT2) + 8),
    ]
    for amount in plan.amounts:
        assert amount.ng == pytest.approx(DEFAULT_PMOL * amount.bp * 650 / 1000)
    assert mass_ng(2000) == pytest.approx(65.0)
    assert mass_ng(2686, 1.0) == pytest.approx(1745.9)


# --- the destination vector -------------------------------------------------------------

# Stuffer between the two sites of a destination vector: no site of BsaI on either strand.
DROPOUT = "ATATCGCGATATCGCGATAT"


def _destination(enzyme: Enzyme, *, features: tuple[Feature, ...] = ()) -> SequenceRecord:
    """A ring made like a destination vector: the backbone, then a stuffer that carries
    both sites, each pointing out of it. BsaI ``GGTCTC(1/5)`` cuts one base past its site,
    so ``AATG`` + one spacer base + the site (read on the other strand) cut off the right end
    of the backbone with the overhang ``AATG``, and the site, one spacer base and ``TACT``
    in front of the backbone's left end cut it there."""
    ring = (
        "TACT"
        + BACKBONE
        + "AATG"
        + "A"
        + reverse_complement(enzyme.site)
        + DROPOUT
        + enzyme.site
        + "A"
    )
    return SequenceRecord("pDest", ring, Topology.CIRCULAR, features=features)


def test_the_vector_is_the_piece_without_a_site(enzymes) -> None:
    enzyme = enzymes["BsaI"]
    part = golden_gate_vector(_destination(enzyme), enzyme)
    assert part.name == "pDest"
    assert part.sequence == "TACT" + BACKBONE + "AATG"
    assert (part.left, part.right) == (_overhang_end(4), _overhang_end(4))
    # Read on the strand that protrudes, the right end is the reverse complement of the span.
    assert (part.left_overhang, part.right_overhang) == ("TACT", reverse_complement("AATG"))


def test_a_vector_makes_the_ring_by_hand(enzymes) -> None:
    """The vector from a record joins the inserts as the hand-made vector part does, and
    its features come along."""
    enzyme = enzymes["BsaI"]
    marker = Feature("misc_feature", Location.simple(10, 30), [Qualifier("note", "marker")])
    vector = golden_gate_vector(_destination(enzyme, features=(marker,)), enzyme)
    first = design_golden_gate_primers(INSERT1, 0, len(INSERT1), enzyme, "AATG", "GCTT")
    second = design_golden_gate_primers(INSERT2, 0, len(INSERT2), enzyme, "GCTT", "TACT")
    plan = plan_golden_gate(
        enzyme, [vector, first[0].part("insert 1"), second[0].part("insert 2")], name="Assembly"
    )
    assert plan.problems == ()
    assert plan.product.record.sequence == "TACT" + BACKBONE + "AATG" + INSERT1 + "GCTT" + INSERT2
    assert [f.location for f in plan.product.record.features] == [marker.location]


@pytest.mark.parametrize("which", ["linear", "uncut", "one site"])
def test_a_vector_that_cannot_be_used(enzymes, puc19, which) -> None:
    enzyme = enzymes["BsaI"]
    ring = _destination(enzyme)
    record = {
        "linear": SequenceRecord("pDest", ring.sequence, Topology.LINEAR),
        "uncut": SequenceRecord("plain", INSERT1, Topology.CIRCULAR),
        "one site": puc19,  # pUC19 has one site of BsaI: the ring opens, the site stays
    }[which]
    with pytest.raises(ValueError, match=record.name) as error:
        golden_gate_vector(record, enzyme)
    assert isinstance(error.value.args[0], Message)
    assert error.value.args[0].code.startswith("golden_gate.vector_")


# --- messages ---------------------------------------------------------------------------


def test_what_the_plan_says_has_codes(enzymes) -> None:
    """The dialog shows problems and warnings in the language of the window."""
    enzyme = enzymes["BsaI"]
    broken = _part("insert 1", "AATG", INSERT1 + enzyme.site + "AGCTC" + INSERT1, "GCTT")
    plan = plan_golden_gate(
        enzyme, [_part("pDest", "GCTT", BACKBONE, "AATG"), broken], name="Assembly"
    )
    assert {problem.code for problem in plan.problems} == {
        "golden_gate.site_inside",
        "golden_gate.site_in_product",
    }
    assert plan.notes[0].code == "golden_gate.protocol"
    problems, warnings = check_overhangs(["TGGA", "AATG", "AATG"])
    assert {m.code for m in (*problems, *warnings)} == {
        "golden_gate.overhang_same",
        "golden_gate.overhang_bad_shape",
    }
