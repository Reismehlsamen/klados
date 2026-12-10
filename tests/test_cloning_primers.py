"""Cloning primers: restriction tails, assembly overlaps and mutagenesis (core/cloning).

Expected values and their sources (see tests/reference/README.md):

- pBR322 (NCBI J01749.1) is the textbook example: it has a single site for EcoRI,
  HindIII, BamHI and SalI, and the sites of BamHI and SalI lie inside the tet gene
  (86..1276), which is why cloning into them inactivates tetracycline resistance, while
  EcoRI and HindIII lie outside it. The cut sites themselves come from the restriction
  analysis, which is tested against REBASE and Biopython in tests/test_restriction.py.
- The ends enzymes leave are those of their REBASE cut positions: EcoRI G^AATTC leaves a
  4-base 5' overhang AATT, HindIII A^AGCTT leaves AGCT, KpnI GGTAC^C a 3' overhang GTAC,
  SmaI CCC^GGG blunt ends.
- Every designed primer is checked against an independent route: the product is worked
  out again from the binding sites the primer search finds
  (core/analysis/primer.py), and the assembled or mutated sequence is compared with the
  sequence put together by hand in the test.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from core.analysis.primer import (
    LONGEST_STRUCTURE_OLIGO,
    DesignSettings,
    find_binding_sites,
)
from core.analysis.restriction import EndKind, Enzyme, find_cut_sites, rebase_enzymes
from core.cloning.assembly import (
    DEFAULT_OVERLAP,
    MAX_OVERLAP,
    assembled,
    design_assembly_primers,
    vector_backbone,
)
from core.cloning.mutagenesis import (
    ChangeKind,
    changed_sequence,
    design_mutagenesis_primers,
)
from core.cloning.primers import extend_to_tm, template_part
from core.cloning.restriction_cloning import (
    DEFAULT_PROTECTIVE_BASES,
    design_restriction_primers,
    protective_bases,
    protective_sequence,
    rate_enzymes,
    suitable_enzymes,
)
from core.io import read_file
from core.model import Strand
from core.model.alphabet import reverse_complement

TET = (85, 1276)  # the tet gene, 86..1276 in J01749.1


@pytest.fixture(scope="module")
def pbr322(reference_dir: Path) -> str:
    return read_file(reference_dir / "pBR322_J01749.1.gb").records[0].sequence


@pytest.fixture(scope="module")
def puc19(reference_dir: Path) -> str:
    return read_file(reference_dir / "pUC19_L09137.2.gb").records[0].sequence


@pytest.fixture(scope="module")
def enzymes() -> dict[str, Enzyme]:
    return {enzyme.name: enzyme for enzyme in rebase_enzymes().enzymes}


# --- the annealed part from a fixed 5' end --------------------------------------------


def test_a_primer_grows_from_its_five_prime_end(pbr322: str) -> None:
    settings = DesignSettings()
    sequence, location, tm = extend_to_tm(pbr322, 1000, Strand.FORWARD, settings=settings)
    assert sequence == pbr322[1000 : 1000 + len(sequence)]
    assert location.start == 1000 and location.segments[0].strand is Strand.FORWARD
    assert settings.min_length <= len(sequence) <= settings.max_length
    assert abs(tm - settings.opt_tm) < 3
    back, back_location, _ = extend_to_tm(pbr322, 1000, Strand.REVERSE, settings=settings)
    assert back == reverse_complement(pbr322[1000 - len(back) : 1000])
    assert back_location.segments[0].strand is Strand.REVERSE
    assert back_location.end == 1000
    # The two meet at 1000 and do not overlap: that is what back to back means.
    assert location.start == back_location.end


def test_a_primer_grows_across_the_origin_of_a_ring(pbr322: str) -> None:
    length = len(pbr322)
    sequence, location, _ = extend_to_tm(pbr322, length - 5, Strand.FORWARD, circular=True)
    assert sequence.startswith(pbr322[-5:])
    assert location.is_compound
    assert sequence == template_part(pbr322, length - 5, len(sequence), True)
    with pytest.raises(ValueError):  # a linear molecule ends there
        extend_to_tm(pbr322, length - 5, Strand.FORWARD, circular=False)


# --- which enzymes fit ----------------------------------------------------------------


def test_bamhi_and_sali_cut_the_tet_gene_but_ecori_and_hindiii_do_not(
    pbr322: str, enzymes: dict[str, Enzyme]
) -> None:
    names = ["EcoRI", "HindIII", "BamHI", "SalI"]
    rated = rate_enzymes(pbr322[slice(*TET)], [enzymes[n] for n in names], vector=pbr322)
    by_name = {entry.enzyme.name: entry for entry in rated}
    assert by_name["EcoRI"].insert_cuts == 0 and by_name["EcoRI"].is_suitable
    assert by_name["HindIII"].insert_cuts == 0 and by_name["HindIII"].is_suitable
    assert by_name["BamHI"].insert_cuts == 1 and not by_name["BamHI"].is_suitable
    assert by_name["SalI"].insert_cuts == 1 and not by_name["SalI"].is_suitable
    # Each of the four cuts the whole plasmid exactly once.
    assert all(entry.vector_cuts == 1 for entry in rated)
    assert [e.name for e in suitable_enzymes(rated)] == ["EcoRI", "HindIII"]


def test_enzymes_that_do_not_suit_this_kind_of_cloning(
    pbr322: str, enzymes: dict[str, Enzyme]
) -> None:
    picked = [enzymes["BsaI"], enzymes["HinfI"], enzymes["NotI"]]
    rated = {e.enzyme.name: e for e in rate_enzymes(pbr322[slice(*TET)], picked)}
    assert "Golden Gate" in " ".join(rated["BsaI"].reasons)  # cuts outside its site
    assert "single sequence" in " ".join(rated["HinfI"].reasons)  # GANTC
    assert rated["NotI"].is_suitable  # does not cut the insert, no vector given
    assert rated["NotI"].vector_cuts is None


def test_a_vector_must_be_cut_exactly_once(
    pbr322: str, puc19: str, enzymes: dict[str, Enzyme]
) -> None:
    # NotI does not cut pUC19 at all, so it cannot be used to open it.
    rated = {
        e.enzyme.name: e
        for e in rate_enzymes(
            pbr322[slice(*TET)], [enzymes["NotI"], enzymes["EcoRI"]], vector=puc19
        )
    }
    assert rated["NotI"].vector_cuts == 0 and not rated["NotI"].is_suitable
    assert rated["EcoRI"].vector_cuts == 1 and rated["EcoRI"].is_suitable


# --- restriction primers --------------------------------------------------------------


def test_protective_bases_default_to_six(enzymes: dict[str, Enzyme]) -> None:
    assert protective_bases(enzymes["EcoRI"]) == DEFAULT_PROTECTIVE_BASES == 6
    extra = protective_sequence(enzymes["EcoRI"], 6)
    assert len(extra) == 6 and set(extra) <= set("ACGT")
    assert protective_sequence(enzymes["EcoRI"], 0) == ""


def test_extra_bases_do_not_make_a_second_site(enzymes: dict[str, Enzyme]) -> None:
    # SspI is AATATT: filling with TT/AT would make a second site, so another filler wins.
    tail = protective_sequence(enzymes["SspI"], 6) + enzymes["SspI"].site
    assert tail.count("AATATT") == 1
    # With MseI (TTAA) as the other enzyme, poly-T next to GAATTC would make a TTAA site.
    both = protective_sequence(enzymes["EcoRI"], 6, others=(enzymes["MseI"],))
    assert (both + enzymes["EcoRI"].site).count("TTAA") == 0


def test_restriction_primers_carry_site_and_insert(pbr322: str, enzymes: dict[str, Enzyme]) -> None:
    ecori, hindiii = enzymes["EcoRI"], enzymes["HindIII"]
    designs = design_restriction_primers(pbr322, *TET, ecori, hindiii, circular=True)
    assert designs
    best = designs[0]
    forward, reverse = best.pair.forward, best.pair.reverse
    # Tail: extra bases then the site; the annealed part starts at the first base of tet.
    assert forward.tail.endswith(ecori.site) and len(forward.tail) == 6 + len(ecori.site)
    assert reverse.tail.endswith(hindiii.site)
    assert forward.annealed == pbr322[TET[0] : TET[0] + len(forward.annealed)]
    assert forward.annealed.startswith("ATG")  # tet starts with its start codon
    assert reverse.annealed == reverse_complement(pbr322[TET[1] - len(reverse.annealed) : TET[1]])
    # The product carries both sites once and the whole gene.
    product = best.pair.product
    assert product.startswith(forward.sequence)
    assert product.endswith(reverse_complement(reverse.sequence))
    assert pbr322[slice(*TET)] in product
    assert product.count(ecori.site) == 1 and product.count(hindiii.site) == 1
    assert best.check is not None and best.check.is_specific


def test_the_cut_product_has_the_ends_the_enzymes_leave(
    pbr322: str, enzymes: dict[str, Enzyme]
) -> None:
    best = design_restriction_primers(
        pbr322, *TET, enzymes["EcoRI"], enzymes["HindIII"], circular=True, check=False
    )[0]
    assert best.forward_end.end_kind is EndKind.FIVE_PRIME and best.forward_end.overhang == "AATT"
    assert best.reverse_end.end_kind is EndKind.FIVE_PRIME and best.reverse_end.overhang == "AGCT"
    assert best.compatible_ends  # different overhangs: the insert goes in one way only
    # KpnI leaves a 3' overhang, SmaI blunt ends.
    other = design_restriction_primers(
        pbr322, *TET, enzymes["KpnI"], enzymes["SmaI"], circular=True, check=False
    )[0]
    assert (
        other.forward_end.end_kind is EndKind.THREE_PRIME and other.forward_end.overhang == "GTAC"
    )
    assert other.reverse_end.is_blunt and other.reverse_end.overhang == ""
    # A blunt end does not ligate to an overhang, so this is directional as well.
    assert other.compatible_ends
    # Both ends blunt, or the same overhang: the insert can go either way round.
    blunt = design_restriction_primers(
        pbr322, *TET, enzymes["SmaI"], enzymes["SmaI"], circular=True, check=False
    )[0]
    assert not blunt.compatible_ends


def test_the_cut_product_really_carries_those_ends(pbr322: str, enzymes: dict[str, Enzyme]) -> None:
    """Cut the designed product with the two enzymes and see what comes out."""
    ecori, hindiii = enzymes["EcoRI"], enzymes["HindIII"]
    best = design_restriction_primers(pbr322, *TET, ecori, hindiii, circular=True, check=False)[0]
    sites = find_cut_sites(best.pair.product, [ecori, hindiii])
    assert [site.enzyme.name for site in sites] == ["EcoRI", "HindIII"]
    assert [site.overhang for site in sites] == ["AATT", "AGCT"]
    # What lies between the two cuts is the insert with a few bases of the sites.
    inner = best.pair.product[sites[0].top : sites[1].top]
    assert pbr322[slice(*TET)] in inner


def test_the_extra_bases_can_be_chosen(pbr322: str, enzymes: dict[str, Enzyme]) -> None:
    best = design_restriction_primers(
        pbr322,
        *TET,
        enzymes["EcoRI"],
        enzymes["HindIII"],
        circular=True,
        forward_extra=0,
        reverse_extra=3,
        check=False,
    )[0]
    assert best.pair.forward.tail == enzymes["EcoRI"].site
    assert len(best.pair.reverse.tail) == 3 + len(enzymes["HindIII"].site)


def test_restriction_primers_across_the_origin(pbr322: str, enzymes: dict[str, Enzyme]) -> None:
    length = len(pbr322)
    designs = design_restriction_primers(
        pbr322, length - 300, 200, enzymes["EcoRI"], enzymes["HindIII"], circular=True, check=False
    )
    assert designs
    pair = designs[0].pair
    assert pair.forward.location.is_compound or pair.forward.location.start >= length - 300
    expected = template_part(pbr322, length - 300, 500, True)
    assert expected in pair.product


# --- assembly (Gibson, HiFi) ----------------------------------------------------------


def test_the_backbone_is_what_stays_of_the_vector(puc19: str) -> None:
    length = len(puc19)
    # A stretch of 100 bases makes way: the backbone begins right after it.
    backbone = vector_backbone(puc19, 400, 500, circular=True)
    assert len(backbone) == length - 100
    assert backbone.startswith(puc19[500:520])
    assert backbone.endswith(puc19[380:400])
    # Only opened, nothing removed.
    opened = vector_backbone(puc19, 300, 300, circular=True)
    assert len(opened) == length and opened == puc19[300:] + puc19[:300]
    # Across the origin.
    across = vector_backbone(puc19, length - 50, 50, circular=True)
    assert len(across) == length - 100 and across.startswith(puc19[50:70])


def test_the_backbone_refuses_impossible_stretches(puc19: str) -> None:
    with pytest.raises(ValueError):
        vector_backbone(puc19, 10, 20, circular=False)  # two pieces
    with pytest.raises(ValueError):
        vector_backbone(puc19, 0, len(puc19), circular=False)  # nothing would be left
    with pytest.raises(ValueError):
        vector_backbone(puc19, 0, len(puc19) + 10, circular=True)
    # On a ring (0, length) is the same place as (0, 0): it opens the vector.
    assert vector_backbone(puc19, 0, len(puc19), circular=True) == puc19


def test_assembly_primers_carry_the_vector_ends(pbr322: str, puc19: str) -> None:
    backbone = vector_backbone(puc19, 400, 500, circular=True)
    designs = design_assembly_primers(pbr322, *TET, backbone, circular=True)
    assert designs
    best = designs[0]
    assert len(best.upstream) == len(best.downstream) == DEFAULT_OVERLAP
    assert best.pair.forward.tail == backbone[-DEFAULT_OVERLAP:]
    assert best.pair.reverse.tail == reverse_complement(backbone[:DEFAULT_OVERLAP])
    assert best.upstream.tm is not None and 30 < best.upstream.tm < 90
    # The assembled sequence is the backbone with the insert at its end, and both joins
    # are covered by a primer.
    assert best.assembled == assembled(backbone, pbr322[slice(*TET)])
    assert best.assembled.startswith(backbone)
    assert pbr322[slice(*TET)] in best.assembled
    assert best.pair.forward.sequence in best.assembled
    assert reverse_complement(best.pair.reverse.sequence) in best.assembled + best.assembled
    assert best.check is not None and best.check.is_specific


def test_the_overlap_length_can_be_set_and_is_bounded(pbr322: str, puc19: str) -> None:
    backbone = vector_backbone(puc19, 400, 500, circular=True)
    best = design_assembly_primers(pbr322, *TET, backbone, circular=True, overlap=35, check=False)[
        0
    ]
    assert len(best.upstream) == 35 and len(best.pair.forward.tail) == 35
    for bad in (5, 100):
        with pytest.raises(ValueError):
            design_assembly_primers(pbr322, *TET, backbone, circular=True, overlap=bad)
    with pytest.raises(ValueError):
        design_assembly_primers(pbr322, *TET, "ACGT", circular=True)


def test_the_assembled_sequence_is_circular_at_the_join(pbr322: str, puc19: str) -> None:
    """Both joins must read vector-insert without anything in between."""
    backbone = vector_backbone(puc19, 400, 500, circular=True)
    best = design_assembly_primers(pbr322, *TET, backbone, circular=True, check=False)[0]
    insert = best.assembled[len(backbone) :]
    assert insert == pbr322[slice(*TET)]
    ring = best.assembled + best.assembled
    # The second join, insert end to backbone start, exists in the circular product.
    assert insert[-10:] + backbone[:10] in ring


# --- mutagenesis ----------------------------------------------------------------------


@pytest.mark.parametrize(
    ("start", "end", "replacement", "kind"),
    [
        (1000, 1001, "A", ChangeKind.SUBSTITUTION),
        (1000, 1000, "GGT", ChangeKind.INSERTION),
        (1000, 1000, "ATGGCCGAATTCGGCCTA", ChangeKind.INSERTION),
        (1000, 1030, "", ChangeKind.DELETION),
        (1000, 1006, "TTTTCC", ChangeKind.SUBSTITUTION),
        (1000, 1010, "AC", ChangeKind.REPLACEMENT),
    ],
)
def test_mutagenesis_gives_the_sequence_that_was_asked_for(
    pbr322: str, start: int, end: int, replacement: str, kind: ChangeKind
) -> None:
    design = design_mutagenesis_primers(pbr322, start, end, replacement, circular=True)
    assert design.kind is kind
    assert design.result == pbr322[:start] + replacement + pbr322[end:]
    assert len(design.result) == len(pbr322) - (end - start) + len(replacement)
    # Back to back: the two annealed parts meet at the change and do not overlap.
    forward, reverse = design.pair.forward, design.pair.reverse
    assert forward.location.start == end % len(pbr322)
    assert reverse.location.end == start
    assert forward.annealed == pbr322[end : end + len(forward.annealed)]
    assert reverse.annealed == reverse_complement(pbr322[start - len(reverse.annealed) : start])
    # The new bases are the two tails together.
    assert reverse_complement(reverse.tail) + forward.tail == replacement
    assert design.is_specific


def test_circularising_the_product_gives_the_result(pbr322: str) -> None:
    """Ligating the ends of the linear product must give the mutated plasmid."""
    design = design_mutagenesis_primers(pbr322, 1000, 1006, "TTTTCC", circular=True)
    product = design.pair.product
    assert product.startswith(design.pair.forward.sequence)
    assert product.endswith(reverse_complement(design.pair.reverse.sequence))
    # The product read as a ring, rotated back to the start of the template.
    ring = product + product
    offset = len(product) - 1000
    assert ring[offset : offset + len(product)] == design.result


def test_long_changes_are_shared_between_the_two_primers(pbr322: str) -> None:
    short = design_mutagenesis_primers(pbr322, 1000, 1000, "GGTTAA", circular=True, check=False)
    assert short.split == 0 and short.pair.reverse.tail == ""
    long_change = "ATGGCCGAATTCGGCCTAGGT"
    shared = design_mutagenesis_primers(pbr322, 1000, 1000, long_change, circular=True, check=False)
    assert 0 < shared.split < len(long_change)
    assert reverse_complement(shared.pair.reverse.tail) == long_change[: shared.split]
    assert shared.pair.forward.tail == long_change[shared.split :]
    assert shared.result == pbr322[:1000] + long_change + pbr322[1000:]


def test_primers_too_long_to_fold_say_so_instead_of_failing(pbr322: str, puc19: str) -> None:
    insertion = "ATGGCCGAATTCGGCCTAGGT" * 5
    design = design_mutagenesis_primers(pbr322, 1000, 1000, insertion, circular=True, check=False)
    assert design.result == pbr322[:1000] + insertion + pbr322[1000:]
    backbone = vector_backbone(puc19, 400, 500, circular=True)
    assembly = design_assembly_primers(
        pbr322, *TET, backbone, circular=True, overlap=MAX_OVERLAP, check=False
    )[0]
    for pair in (design.pair, assembly.pair):
        assert pair.pair_structures == ()
        for primer in (pair.forward, pair.reverse):
            assert len(primer.sequence) > LONGEST_STRUCTURE_OLIGO
            assert primer.structures == ()
            assert any("not computed" in problem for problem in primer.problems)


def test_mutagenesis_across_the_origin(pbr322: str) -> None:
    length = len(pbr322)
    design = design_mutagenesis_primers(pbr322, length - 10, 10, "GGG", circular=True, check=False)
    assert design.kind is ChangeKind.REPLACEMENT
    assert len(design.result) == length - 20 + 3
    # What stays begins at the end of the change and the new bases come last.
    assert design.result == pbr322[10 : length - 10] + "GGG"
    assert changed_sequence(pbr322, length - 10, 10, "GGG", circular=True) == design.result


def test_mutagenesis_refuses_what_cannot_work(pbr322: str) -> None:
    with pytest.raises(ValueError):
        design_mutagenesis_primers(pbr322, 1000, 1000, "", circular=True)  # nothing changes
    with pytest.raises(ValueError):
        design_mutagenesis_primers(pbr322, 1000, 1010, "ACGTN", circular=True)  # degenerate
    with pytest.raises(ValueError):
        design_mutagenesis_primers(pbr322, 0, len(pbr322), "AC", circular=False)  # all of it
    with pytest.raises(ValueError):
        design_mutagenesis_primers(pbr322, 10, 5, "AC", circular=False)  # ends before it starts
    with pytest.raises(ValueError):
        # Nothing lies behind the end of a linear molecule, so the forward primer has no
        # place; on a ring the same change works.
        design_mutagenesis_primers(pbr322, len(pbr322) - 10, len(pbr322), "AC", circular=False)
    assert (
        design_mutagenesis_primers(
            pbr322, len(pbr322) - 10, len(pbr322), "AC", circular=True, check=False
        ).pair.forward.location.start
        == 0
    )
    with pytest.raises(ValueError):
        design_mutagenesis_primers("ACGTACGTAC", 2, 3, "T", circular=False)  # no room


def test_primers_bind_where_the_design_says(pbr322: str) -> None:
    """Independent route: find the binding sites of the designed primers again."""
    design = design_mutagenesis_primers(pbr322, 1000, 1001, "A", circular=True, check=False)
    for primer in (design.pair.forward, design.pair.reverse):
        sites = find_binding_sites(pbr322, primer.sequence, circular=True)
        assert len(sites) == 1
        site = sites[0]
        assert site.annealed.endswith(primer.annealed[-15:])
        assert site.strand is primer.strand
