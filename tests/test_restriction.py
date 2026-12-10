"""Restriction enzymes: data, cut sites, ends and enzyme sets.

Reference values:

- Sites and cut positions of well-known enzymes as given in REBASE and textbooks.
- Cut positions in the reference construct, worked out by hand from the pUC multiple
  cloning site (tests/reference/README.md).
- Constructed sequences whose cuts follow from the enzyme definition by hand.
- Biopython's ``Bio.Restriction``: an independent implementation with its own copy of
  REBASE. Both must find the same cuts in random sequences.
"""

from __future__ import annotations

import random

import pytest

from core.analysis import (
    Cut,
    EndKind,
    Enzyme,
    EnzymeSet,
    EnzymeSetError,
    cut_counts,
    find_cut_sites,
    one_per_specificity,
    read_enzyme_sets,
    rebase_enzymes,
    resolve_set,
    select_enzymes,
    write_enzyme_sets,
)
from core.model import Location, Segment, Strand, reverse_complement


def _enzyme(name: str) -> Enzyme:
    enzyme = rebase_enzymes().get(name)
    assert enzyme is not None, name
    return enzyme


# --------------------------------------------------------------------------- the data


def test_the_data_come_from_rebase() -> None:
    database = rebase_enzymes()
    assert database.source.startswith("REBASE version")
    assert "Nucleic Acids Res" in database.citation
    assert len(database.enzymes) > 500
    assert sum(enzyme.is_commercial for enzyme in database.enzymes) > 400
    assert database.suppliers["N"] == "New England Biolabs"
    assert database.get("ecori") is _enzyme("EcoRI")
    assert database.get("NoSuchI") is None


@pytest.mark.parametrize(
    ("name", "notation", "end_kind", "overhang"),
    [
        ("EcoRI", "G^AATT_C", EndKind.FIVE_PRIME, 4),
        ("BamHI", "G^GATC_C", EndKind.FIVE_PRIME, 4),
        ("HindIII", "A^AGCT_T", EndKind.FIVE_PRIME, 4),
        ("NotI", "GC^GGCC_GC", EndKind.FIVE_PRIME, 4),
        ("KpnI", "G_GTAC^C", EndKind.THREE_PRIME, 4),
        ("PstI", "C_TGCA^G", EndKind.THREE_PRIME, 4),
        ("SmaI", "CCC^GGG", EndKind.BLUNT, 0),
        ("EcoRV", "GAT^ATC", EndKind.BLUNT, 0),
        ("MboI", "^GATC_", EndKind.FIVE_PRIME, 4),
        ("BglI", "GCCN_NNN^NGGC", EndKind.THREE_PRIME, 3),
        ("BsaI", "GGTCTC(1/5)", EndKind.FIVE_PRIME, 4),
        ("BsmBI", "CGTCTC(1/5)", EndKind.FIVE_PRIME, 4),
        ("BbsI", "GAAGAC(2/6)", EndKind.FIVE_PRIME, 4),
        ("SapI", "GCTCTTC(1/4)", EndKind.FIVE_PRIME, 3),
        ("BaeI", "(10/15)ACNNNNGTAYC(12/7)", EndKind.THREE_PRIME, 5),
    ],
)
def test_well_known_enzymes(name: str, notation: str, end_kind: EndKind, overhang: int) -> None:
    enzyme = _enzyme(name)
    assert enzyme.notation == notation
    assert enzyme.end_kind is end_kind
    assert enzyme.overhang == overhang


def test_enzyme_properties() -> None:
    assert _enzyme("EcoRI").is_palindromic
    assert not _enzyme("BsaI").is_palindromic
    assert _enzyme("BglI").specific_bases == 6
    assert _enzyme("MboI").specific_bases == 4


def test_invalid_enzymes_are_refused() -> None:
    with pytest.raises(ValueError):
        Enzyme("X", "GAXTTC", (Cut(1, 5),))
    with pytest.raises(ValueError):
        Enzyme("X", "GAATTC", ())


# --------------------------------------------------------------------------- cut sites


@pytest.mark.parametrize(
    ("name", "after_base", "site", "overhang", "end_kind"),
    [
        # 1-based position of the base after which the top strand is cut, worked out
        # from the multiple cloning site by hand.
        ("HindIII", 18, "18..23", "AGCT", EndKind.FIVE_PRIME),
        ("SphI", 28, "24..29", "CATG", EndKind.THREE_PRIME),
        ("PstI", 34, "30..35", "TGCA", EndKind.THREE_PRIME),
        ("SalI", 36, "36..41", "TCGA", EndKind.FIVE_PRIME),
        ("XbaI", 42, "42..47", "CTAG", EndKind.FIVE_PRIME),
        ("BamHI", 48, "48..53", "GATC", EndKind.FIVE_PRIME),
        ("XmaI", 53, "53..58", "CCGG", EndKind.FIVE_PRIME),
        ("SmaI", 55, "53..58", "", EndKind.BLUNT),
        ("KpnI", 61, "57..62", "GTAC", EndKind.THREE_PRIME),
        ("SacI", 67, "63..68", "AGCT", EndKind.THREE_PRIME),
        ("EcoRI", 69, "69..74", "AATT", EndKind.FIVE_PRIME),
    ],
)
def test_cuts_in_the_cloning_site(
    reference_sequence: str,
    name: str,
    after_base: int,
    site: str,
    overhang: str,
    end_kind: EndKind,
) -> None:
    (cut,) = find_cut_sites(reference_sequence, [_enzyme(name)], circular=True)
    assert cut.top == after_base
    assert cut.site.to_insdc() == site
    assert cut.overhang == overhang
    assert cut.end_kind is end_kind


def test_type_iis_site_on_either_strand() -> None:
    # TTTT GGTCTC A CGTA TTTTTTTT: BsaI cuts 1 and 5 bases behind its site.
    sequence = "TTTT" + "GGTCTC" + "A" + "CGTA" + "TTTTTTTT"
    (cut,) = find_cut_sites(sequence, [_enzyme("BsaI")])
    assert (cut.top, cut.bottom, cut.overhang) == (11, 15, "CGTA")
    assert cut.site == Location.simple(4, 10)

    # The same molecule turned round: the site reads on the bottom strand.
    turned = reverse_complement(sequence)
    (cut,) = find_cut_sites(turned, [_enzyme("BsaI")])
    length = len(sequence)
    assert (cut.top, cut.bottom) == (length - 15, length - 11)
    assert cut.overhang == "TACG"
    assert cut.site == Location.simple(length - 10, length - 4, Strand.REVERSE)
    assert cut.end_kind is EndKind.FIVE_PRIME


def test_site_across_the_origin() -> None:
    sequence = "AATTC" + "T" * 20 + "G"
    enzyme = _enzyme("EcoRI")
    assert find_cut_sites(sequence, [enzyme]) == []
    (cut,) = find_cut_sites(sequence, [enzyme], circular=True)
    assert cut.site == Location((Segment(25, 26), Segment(0, 5)))
    # Cut between G (the last base) and A (the first): position 0.
    assert (cut.top, cut.bottom, cut.overhang) == (0, 4, "AATT")


def test_cut_beyond_the_end_of_a_linear_sequence() -> None:
    # The site fits, but BsaI would cut behind the last base.
    sequence = "A" * 20 + "GGTCTCAC"
    assert find_cut_sites(sequence, [_enzyme("BsaI")]) == []
    (cut,) = find_cut_sites(sequence, [_enzyme("BsaI")], circular=True)
    assert (cut.top, cut.bottom) == (7 - 8 + 28, 11 - 8)  # wraps to the start
    assert cut.overhang == "CAAA"


def test_enzyme_that_cuts_on_both_sides() -> None:
    sequence = "A" * 30 + "ACAAAAGTATC" + "A" * 30
    cuts = find_cut_sites(sequence, [_enzyme("BaeI")])
    assert [(cut.top, cut.bottom) for cut in cuts] == [(20, 15), (53, 48)]
    assert cuts[0].site == cuts[1].site == Location.simple(30, 41)
    assert all(cut.end_kind is EndKind.THREE_PRIME for cut in cuts)


def test_unknown_bases_never_make_a_site() -> None:
    assert find_cut_sites("AAAGANTTCAAA", [_enzyme("EcoRI")]) == []
    # N in the site matches any base: BglI GCCNNNNNGGC.
    (cut,) = find_cut_sites("AAAGCCAGTCAGGCAAA", [_enzyme("BglI")])
    assert cut.top == 3 + 7


def test_cut_counts_include_enzymes_that_do_not_cut(reference_sequence: str) -> None:
    enzymes = [_enzyme("EcoRI"), _enzyme("NotI"), _enzyme("AluI")]
    counts = cut_counts(enzymes, find_cut_sites(reference_sequence, enzymes, circular=True))
    assert counts[_enzyme("EcoRI")] == 1
    assert counts[_enzyme("NotI")] == 0
    assert counts[_enzyme("AluI")] == reference_sequence.count("AGCT")


def test_cuts_are_ordered_by_position(reference_sequence: str) -> None:
    cuts = find_cut_sites(reference_sequence, rebase_enzymes().enzymes, circular=True)
    assert [cut.top for cut in cuts] == sorted(cut.top for cut in cuts)
    assert all(0 <= cut.top < len(reference_sequence) for cut in cuts)


@pytest.mark.parametrize("circular", [False, True])
def test_agrees_with_biopython(circular: bool) -> None:
    """Every enzyme that Biopython defines the same way must cut at the same places.

    Two known differences are allowed, both checked here:

    - Biopython searches both strands with one regular expression of two alternatives, so
      where a site on the top strand and one on the bottom strand start at the same base,
      it only sees the first. This program reports both.
    - On a linear sequence Biopython keeps a cut whose bottom-strand cut lies beyond an
      end; this program does not (see core/analysis/restriction.py).
    """
    from Bio import Restriction
    from Bio.Seq import Seq

    rng = random.Random(611)
    sequences = ["".join(rng.choice("ACGT") for _ in range(2000)) for _ in range(2)]
    compared = 0
    for enzyme in rebase_enzymes().enzymes:
        theirs = getattr(Restriction, enzyme.name, None)
        if theirs is None or theirs.elucidate() == "?" or theirs.site != enzyme.site:
            continue
        size = len(theirs.site)
        cuts = [Cut(theirs.fst5, size + theirs.fst3)]
        if theirs.scd5 is not None:
            cuts.append(Cut(theirs.scd5, size + theirs.scd3))
        if tuple(cuts) != enzyme.cuts:
            continue
        compared += 1
        for sequence in sequences:
            found = find_cut_sites(sequence, [enzyme], circular=circular)
            on_a_circle = find_cut_sites(sequence, [enzyme], circular=True)
            ours = {cut.top + 1 for cut in found}
            expected = set(theirs.search(Seq(sequence), linear=not circular))
            hidden_by_alternation = {
                cut.top + 1
                for cut in found
                if cut.site.strand is Strand.REVERSE
                and any(
                    other.site.strand is Strand.FORWARD and other.site.start == cut.site.start
                    for other in on_a_circle
                )
            }
            # Cuts that the same sites make on a circle but that are dropped on a line.
            beyond_an_end = {cut.top + 1 for cut in on_a_circle} - ours
            assert ours - expected <= hidden_by_alternation, enzyme.name
            assert expected - ours <= beyond_an_end, enzyme.name
    assert compared > 500


# --------------------------------------------------------------------------- choosing


def test_one_name_per_site() -> None:
    first = Enzyme("FirstI", "GGTCTC", (Cut(7, 11),), "N")
    mirrored = Enzyme("MirrorI", "GAGACC", (Cut(-5, -1),), "BN")
    other_cut = Enzyme("OtherI", "GGTCTC", (Cut(8, 12),), "N")
    assert one_per_specificity([first, mirrored, other_cut]) == [mirrored, other_cut]

    kept = {e.name for e in one_per_specificity(rebase_enzymes().enzymes)}
    # Same site, different cut: both stay.
    assert {"SmaI", "XmaI", "KpnI", "Acc65I"} <= kept
    # Same site and cut: only one of them, the prototype where REBASE names one.
    assert "Esp3I" in kept and "BsmBI" not in kept
    assert "BspMI" in kept and "Acc36I" not in kept
    assert "Eco31I" in kept and "BsaI" not in kept


@pytest.mark.parametrize(
    ("supplier", "expected", "left_out"),
    [
        # New England Biolabs sells BsaI and BbsI; SapI is the prototype among its names.
        ("N", {"BsaI", "BbsI", "SapI", "HincII", "AvaI"}, {"Eco31I", "BpiI", "BspQI", "HindII"}),
        # Thermo Fisher sells Eco31I, BpiI and LguI.
        ("B", {"Eco31I", "BpiI", "LguI", "HincII"}, {"BsaI", "BbsI", "SapI"}),
    ],
)
def test_names_as_a_supplier_sells_them(supplier: str, expected: set, left_out: set) -> None:
    kept = {
        e.name for e in one_per_specificity(rebase_enzymes().enzymes, preferred_supplier=supplier)
    }
    assert expected <= kept
    assert not left_out & kept


def test_select_enzymes() -> None:
    enzymes = rebase_enzymes().enzymes
    six = select_enzymes(enzymes, min_specific_bases=6)
    assert all(e.is_commercial and e.specific_bases >= 6 for e in six)
    # Eco31I is the prototype of BsaI's site and cut.
    assert {"EcoRI", "BamHI", "HindIII", "NotI", "Eco31I", "SapI"} <= {e.name for e in six}
    assert "MboI" not in {e.name for e in six}
    assert [e.name.casefold() for e in six] == sorted(e.name.casefold() for e in six)
    everything = select_enzymes(enzymes, commercial_only=False, one_name_per_site=False)
    assert len(everything) == len(enzymes)


# --------------------------------------------------------------------------- sets


def test_enzyme_sets_round_trip(tmp_path) -> None:
    path = tmp_path / "Enzyme Sets.json"
    assert read_enzyme_sets(path) == []
    sets = [
        EnzymeSet("Freezer", ("EcoRI", " BamHI ", "ecori", "")),
        EnzymeSet("Golden Gate", ("BsaI", "BsmBI")),
    ]
    assert sets[0].enzymes == ("EcoRI", "BamHI")
    write_enzyme_sets(sets, path)
    assert read_enzyme_sets(path) == sets


def test_resolving_a_set_reports_unknown_names() -> None:
    enzymes, missing = resolve_set(EnzymeSet("Old", ("XhoI", "NoSuchI", "bamhi")), rebase_enzymes())
    assert [e.name for e in enzymes] == ["BamHI", "XhoI"]
    assert missing == ["NoSuchI"]


def test_invalid_set_files(tmp_path) -> None:
    with pytest.raises(EnzymeSetError):
        EnzymeSet(" ", ())
    with pytest.raises(EnzymeSetError):
        write_enzyme_sets([EnzymeSet("A", ()), EnzymeSet("a", ())], tmp_path / "x.json")
    damaged = tmp_path / "damaged.json"
    damaged.write_text('{"format": "something else"}', encoding="utf-8")
    with pytest.raises(EnzymeSetError):
        read_enzyme_sets(damaged)
