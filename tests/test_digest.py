"""Virtual digest: fragments, their sizes and their ends.

Reference values:

- Fragment sizes in the reference construct, worked out by hand from the cut positions
  in its multiple cloning site (tests/reference/README.md): HindIII cuts after base 18,
  AluI after 20 and 65, BamHI after 48, XmaI after 53, SmaI after 55, KpnI after 61,
  EcoRI after 69; the construct has 120 bp.
- Constructed sequences whose fragments follow from the enzyme definition by hand.
- Biopython's ``Bio.Restriction``: ``catalyse`` cuts a sequence with one enzyme, and
  ``search`` gives the cut positions from which the sizes of a double digest follow.
"""

from __future__ import annotations

import random
from itertools import pairwise

import pytest

from core.analysis import (
    Digest,
    EndKind,
    Enzyme,
    Fragment,
    cut_into_fragments,
    digest,
    find_cut_sites,
    rebase_enzymes,
    standard_lanes,
)

LENGTH = 120


def _enzymes(*names: str) -> list[Enzyme]:
    enzymes = [rebase_enzymes().get(name) for name in names]
    assert all(enzyme is not None for enzyme in enzymes), names
    return enzymes  # type: ignore[return-value]


def _names(fragment: Fragment) -> tuple[str | None, str | None]:
    return (
        fragment.left.enzyme.name if fragment.left else None,
        fragment.right.enzyme.name if fragment.right else None,
    )


def _bases(sequence: str, fragment: Fragment) -> str:
    return "".join(sequence[s.start : s.end] for s in fragment.location().segments)


# --------------------------------------------------------------------------- by hand


@pytest.mark.parametrize(
    ("names", "circular", "sizes"),
    [
        (("EcoRI",), True, [120]),
        (("HindIII", "EcoRI"), True, [69, 51]),
        (("HindIII", "BamHI", "EcoRI"), True, [69, 30, 21]),
        (("AluI",), True, [75, 45]),
        (("AluI", "SmaI"), True, [75, 35, 10]),
        (("NotI",), True, [120]),
        (("EcoRI",), False, [69, 51]),
        (("HindIII", "EcoRI"), False, [51, 51, 18]),
        (("HindIII", "BamHI", "EcoRI"), False, [51, 30, 21, 18]),
        (("AluI",), False, [55, 45, 20]),
        (("NotI",), False, [120]),
    ],
)
def test_fragment_sizes_of_the_reference_construct(
    reference_sequence: str, names: tuple[str, ...], circular: bool, sizes: list[int]
) -> None:
    result = digest(reference_sequence, _enzymes(*names), circular=circular)
    assert result.sizes == sizes
    assert sum(result.sizes) == LENGTH
    assert (result.length, result.circular) == (LENGTH, circular)


def test_one_cut_opens_the_circle(reference_sequence: str) -> None:
    result = digest(reference_sequence, _enzymes("EcoRI"), circular=True)
    (fragment,) = result.fragments
    assert (fragment.start, fragment.end, fragment.length) == (69, 69, 120)
    assert fragment.wraps and not fragment.is_circular
    assert fragment.left is fragment.right
    assert _names(fragment) == ("EcoRI", "EcoRI")
    assert fragment.location().to_insdc() == "join(70..120,1..69)"
    # The linear molecule starts behind the cut: AATTC ... G.
    opened = _bases(reference_sequence, fragment)
    assert opened == reference_sequence[69:] + reference_sequence[:69]
    assert opened.startswith("AATTC") and opened.endswith("G")


def test_an_uncut_circle_stays_a_circle(reference_sequence: str) -> None:
    result = digest(reference_sequence, _enzymes("NotI"), circular=True)
    (fragment,) = result.fragments
    assert fragment.is_circular and not result.is_cut
    assert (fragment.start, fragment.end, fragment.length) == (0, 120, 120)
    assert _names(fragment) == (None, None)
    assert fragment.location().to_insdc() == "1..120"

    (linear,) = digest(reference_sequence, _enzymes("NotI")).fragments
    assert not linear.is_circular
    assert (linear.start, linear.end, _names(linear)) == (0, 120, (None, None))


def test_fragments_lie_in_order_and_name_their_ends(reference_sequence: str) -> None:
    result = digest(reference_sequence, _enzymes("HindIII", "BamHI", "EcoRI"), circular=True)
    assert [(f.start, f.end, f.length, _names(f)) for f in result.fragments] == [
        (18, 48, 30, ("HindIII", "BamHI")),
        (48, 69, 21, ("BamHI", "EcoRI")),
        (69, 18, 69, ("EcoRI", "HindIII")),  # across the origin, so it comes last
    ]
    assert [f.location().to_insdc() for f in result.fragments] == [
        "19..48",
        "49..69",
        "join(70..120,1..18)",
    ]
    assert _bases(reference_sequence, result.fragments[0]) == "AGCTTGCATGCCTGCAGGTCGACTCTAGAG"
    assert "".join(_bases(reference_sequence, f) for f in result.fragments) == (
        reference_sequence[18:] + reference_sequence[:18]
    )

    linear = digest(reference_sequence, _enzymes("HindIII", "BamHI", "EcoRI"))
    assert [(f.start, f.end, _names(f)) for f in linear.fragments] == [
        (0, 18, (None, "HindIII")),
        (18, 48, ("HindIII", "BamHI")),
        (48, 69, ("BamHI", "EcoRI")),
        (69, 120, ("EcoRI", None)),
    ]
    assert not any(f.wraps or f.is_circular for f in linear.fragments)


def test_the_ends_of_a_fragment(reference_sequence: str) -> None:
    # KpnI GGTAC^C leaves a 3' overhang, EcoRI G^AATTC a 5' overhang, SmaI CCC^GGG none.
    result = digest(reference_sequence, _enzymes("SmaI", "KpnI", "EcoRI"), circular=True)
    blunt_to_kpn, kpn_to_eco, _rest = result.fragments
    assert (blunt_to_kpn.start, blunt_to_kpn.end, blunt_to_kpn.length) == (55, 61, 6)
    assert (blunt_to_kpn.left.end_kind, blunt_to_kpn.left.overhang) == (EndKind.BLUNT, "")
    assert (kpn_to_eco.start, kpn_to_eco.end, kpn_to_eco.length) == (61, 69, 8)
    assert (kpn_to_eco.left.end_kind, kpn_to_eco.left.overhang) == (EndKind.THREE_PRIME, "GTAC")
    assert (kpn_to_eco.right.end_kind, kpn_to_eco.right.overhang) == (EndKind.FIVE_PRIME, "AATT")
    assert blunt_to_kpn.right is kpn_to_eco.left


def test_overhangs_are_read_on_the_strand_that_protrudes() -> None:
    # 5' overhang, BsaI GGTCTC(1/5): the top strand is cut before CGTA, the bottom strand
    # behind it. The right-hand piece starts with CGTA on its top strand; the left-hand
    # piece ends with the bottom strand sticking out, which reads TACG 5'->3'.
    sequence = "TTTT" + "GGTCTC" + "A" + "CGTA" + "TTTTTTTT"
    left, right = digest(sequence, _enzymes("BsaI")).fragments
    assert (left.left_overhang, left.right_overhang) == ("", "TACG")
    assert (right.left_overhang, right.right_overhang) == ("CGTA", "")

    # 3' overhang, BglI GCCN_NNN^NGGC in GCC AGTC A GGC: the top strand is cut behind
    # GTC, the bottom strand before it. The left-hand piece ends in GTC-3' on its top
    # strand; on the right-hand piece the bottom strand sticks out and reads GAC.
    sequence = "AAA" + "GCCAGTCAGGC" + "AAA"
    left, right = digest(sequence, _enzymes("BglI")).fragments
    assert (left.end, left.right.end_kind) == (10, EndKind.THREE_PRIME)
    assert (left.left_overhang, left.right_overhang) == ("", "GTC")
    assert (right.left_overhang, right.right_overhang) == ("GAC", "")

    # Blunt ends have none.
    (piece,) = digest("AAACCCGGGAAA", _enzymes("SmaI"), circular=True).fragments
    assert (piece.left_overhang, piece.right_overhang) == ("", "")


def test_the_usual_lanes() -> None:
    eco, bam = _enzymes("EcoRI", "BamHI")
    assert standard_lanes([eco, bam]) == [(), (eco,), (bam,), (eco, bam)]
    # One enzyme alone and "all together" are the same lane.
    assert standard_lanes([eco]) == [(), (eco,)]
    assert standard_lanes([eco, bam, eco], uncut=False, singles=False) == [(eco, bam)]
    assert standard_lanes([eco, bam], together=False) == [(), (eco,), (bam,)]
    assert standard_lanes([]) == [()]
    assert standard_lanes([], uncut=False) == []


def test_cuts_at_the_same_place_make_one_end(reference_sequence: str) -> None:
    # BamHI G^GATCC and MboI ^GATC cut the top strand at the same place, after base 48.
    enzymes = _enzymes("MboI", "BamHI")
    assert [cut.top for cut in find_cut_sites(reference_sequence, enzymes, circular=True)] == [
        48,
        48,
    ]
    result = digest(reference_sequence, enzymes, circular=True)
    (fragment,) = result.fragments
    assert fragment.length == 120
    assert _names(fragment) == ("BamHI", "BamHI")  # the first by name
    assert len(result.cuts) == 2


def test_overlapping_sites_are_both_cut(reference_sequence: str) -> None:
    # XmaI C^CCGGG and SmaI CCC^GGG share their site; both cuts are made.
    result = digest(reference_sequence, _enzymes("XmaI", "SmaI"), circular=True)
    assert [(f.start, f.end, f.length) for f in result.fragments] == [(53, 55, 2), (55, 53, 118)]


def test_cut_at_the_origin() -> None:
    # The EcoRI site runs across the origin; the top strand is cut exactly there.
    sequence = "AATTC" + "T" * 20 + "G"
    (fragment,) = digest(sequence, _enzymes("EcoRI"), circular=True).fragments
    assert (fragment.start, fragment.end, fragment.length) == (0, 26, 26)
    assert not fragment.wraps
    assert fragment.location().to_insdc() == "1..26"

    # With a second cut the fragment that ends at the origin ends at the last base.
    sequence = "AATTC" + "T" * 10 + "GGATCC" + "T" * 10 + "G"
    result = digest(sequence, _enzymes("EcoRI", "BamHI"), circular=True)
    assert [(f.start, f.end, f.length) for f in result.fragments] == [(0, 16, 16), (16, 32, 16)]
    assert not any(f.wraps for f in result.fragments)


def test_enzyme_that_cuts_on_both_sides_releases_its_site() -> None:
    # BaeI (10/15)ACNNNNGTAYC(12/7): 10 bases before its site and 12 behind it.
    sequence = "A" * 30 + "ACAAAAGTATC" + "A" * 30
    result = digest(sequence, _enzymes("BaeI"))
    assert [(f.start, f.end, f.length) for f in result.fragments] == [
        (0, 20, 20),
        (20, 53, 33),
        (53, 71, 18),
    ]
    assert _bases(sequence, result.fragments[1]) == "A" * 10 + "ACAAAAGTATC" + "A" * 12


def test_type_iis_enzymes_cut_beside_their_site() -> None:
    # Two BsaI sites pointing at each other release the stretch between their cuts:
    # GGTCTC N ^NNNN ... NNNN^ N GAGACC, as in Golden Gate cloning.
    insert = "ACGT" + "C" * 12 + "TTAA"
    sequence = "T" * 9 + "GGTCTC" + "A" + insert + "T" + "GAGACC" + "T" * 9
    result = digest(sequence, _enzymes("BsaI"))
    left, middle, right = result.fragments
    # The top strand is cut before ACGT (9 + 6 + 1 = 16 bases in) and before TTAA
    # (16 further bases); 4 + 1 + 6 + 9 = 20 bases remain.
    assert (left.length, middle.length, right.length) == (16, 16, 20)
    assert _bases(sequence, middle) == "ACGT" + "C" * 12
    assert (middle.left.overhang, middle.right.overhang) == ("ACGT", "TTAA")
    assert middle.left.end_kind is middle.right.end_kind is EndKind.FIVE_PRIME


def test_nothing_to_cut() -> None:
    assert digest("", _enzymes("EcoRI")) == Digest(0, False, tuple(_enzymes("EcoRI")), (), ())
    assert cut_into_fragments(0, [], circular=True) == ()
    (whole,) = digest("ACGTACGT", []).fragments
    assert (whole.start, whole.end, whole.length) == (0, 8, 8)


def test_fragments_from_cuts_found_before(reference_sequence: str) -> None:
    enzymes = _enzymes("HindIII", "EcoRI")
    cuts = find_cut_sites(reference_sequence, enzymes, circular=True)
    assert cut_into_fragments(LENGTH, cuts, circular=True) == (
        digest(reference_sequence, enzymes, circular=True).fragments
    )
    # The order of the cuts does not matter.
    assert cut_into_fragments(LENGTH, reversed(cuts), circular=True) == (
        cut_into_fragments(LENGTH, cuts, circular=True)
    )


# --------------------------------------------------------------------------- Biopython

_COMPARED = (
    "EcoRI",
    "BamHI",
    "HindIII",
    "KpnI",
    "PstI",
    "SmaI",
    "EcoRV",
    "AluI",
    "HaeIII",
    "MboI",
    "TaqI",
    "HinfI",
    "MspI",
    "BglI",
    "BsaI",
    "SapI",
    "BaeI",
)


def _random_sequences(count: int, length: int) -> list[str]:
    rng = random.Random(2026)
    return ["".join(rng.choice("ACGT") for _ in range(length)) for _ in range(count)]


def _their_cuts(name: str, sequence: str, circular: bool) -> list[int]:
    """Biopython's cut positions as positions between bases (theirs are 1-based)."""
    from Bio import Restriction
    from Bio.Seq import Seq

    return [p - 1 for p in getattr(Restriction, name).search(Seq(sequence), linear=not circular)]


@pytest.mark.parametrize("circular", [False, True])
def test_single_digests_agree_with_biopython(circular: bool) -> None:
    """``catalyse`` must give the same pieces, base for base.

    Compared only where both find the same cuts; the known differences in finding cuts
    are checked in test_restriction.py. Biopython also loses the order of its cuts when
    one wraps around the origin, so such cases are left out too.
    """
    from Bio import Restriction
    from Bio.Seq import Seq

    compared = total = 0
    for name in _COMPARED:
        (enzyme,) = _enzymes(name)
        for sequence in _random_sequences(6, 3000):
            total += 1
            ours = digest(sequence, [enzyme], circular=circular)
            theirs = _their_cuts(name, sequence, circular)
            if theirs != sorted({cut.top for cut in ours.cuts}):
                continue
            compared += 1
            pieces = getattr(Restriction, name).catalyse(Seq(sequence), linear=not circular)
            assert sorted(str(piece) for piece in pieces) == sorted(
                _bases(sequence, fragment) for fragment in ours.fragments
            ), name
    assert compared > 0.9 * total


@pytest.mark.parametrize("circular", [False, True])
def test_double_digests_agree_with_biopython(circular: bool) -> None:
    """The sizes of a double digest follow from the cut positions Biopython finds."""
    rng = random.Random(7)
    compared = total = 0
    for sequence in _random_sequences(4, 3000):
        for _ in range(25):
            first, second = rng.sample(_COMPARED, 2)
            total += 1
            ours = digest(sequence, _enzymes(first, second), circular=circular)
            theirs = sorted(
                set(_their_cuts(first, sequence, circular))
                | set(_their_cuts(second, sequence, circular))
            )
            if theirs != sorted({cut.top for cut in ours.cuts}):
                continue
            compared += 1
            if not theirs:
                expected = [len(sequence)]
            elif circular:
                expected = [
                    (following - position) % len(sequence) or len(sequence)
                    for position, following in zip(theirs, theirs[1:] + theirs[:1], strict=True)
                ]
            else:
                borders = [0, *theirs, len(sequence)]
                expected = [end - start for start, end in pairwise(borders)]
            assert ours.sizes == sorted(expected, reverse=True), (first, second)
    assert compared > 0.9 * total
