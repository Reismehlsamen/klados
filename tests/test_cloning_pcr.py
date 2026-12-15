"""PCR simulation (core/cloning/pcr.py).

Expected values are worked out by hand from the coordinates of the primers on the template
(see tests/reference/README.md): a primer is its tail plus a stretch of the template (a
forward primer) or the reverse complement of one (a reverse primer), so the product must be
``tail + template[a:d] + reverse_complement(other tail)``. The template is 300 random bases
(seed 1, checked to have no 10-mer twice on either strand and no BamHI or EcoRI site), so
every primer binds once. Its first 200 bases are the ring.

Positions are 0-based, half-open. The first line of the template is ``[0:60]``, the second
``[60:120]`` and so on.
"""

from __future__ import annotations

import pytest

from core.cloning.pcr import MAX_PRODUCT_SIZE, PcrResult, simulate_pcr
from core.messages import Message
from core.model import Feature, Qualifier, SequenceRecord
from core.model.alphabet import reverse_complement
from core.model.history import OPERATION_PCR
from core.model.location import Location, Segment, Strand
from core.model.primer import Primer
from core.model.record import Topology

TEMPLATE = (
    "CAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATACGAGTCGGTTATCTTCGGAT"
    "ACTGTATAGTCCCACCTGGTGATCCTATGCTTGTGAGTACCCAGAAAATAGCGACGGACC"
    "GCGGTGTTAAGTGTCGAGCTACATCACTTCTCATGTAGCCAGAAGGCTGCAACTCATCGA"
    "CTCTATGTAGTGACCGCGTCGATGTCAAACCCCGGGGGGAGCTCAGATATCCGATACAGG"
    "GATGAAGAAATAACCTCATCCCATTGGTGACGAAAGGTTGTAAGTAGCTGGCCGCCGAGA"
)
RING = TEMPLATE[:200]


def feature(label: str, start: int, end: int, strand: Strand = Strand.FORWARD) -> Feature:
    location = Location.simple(start, end, strand)
    return Feature("misc_feature", location, (Qualifier("label", label),))


def linear(*features: Feature, sequence: str = TEMPLATE) -> SequenceRecord:
    return SequenceRecord("template", sequence, features=features)


def ring(*features: Feature) -> SequenceRecord:
    return SequenceRecord("ring", RING, Topology.CIRCULAR, features=features)


def forward(name: str, start: int, end: int, tail: str = "") -> Primer:
    return Primer(name, tail + TEMPLATE[start:end])


def backward(name: str, start: int, end: int, tail: str = "") -> Primer:
    """The primer that anneals to ``template[start:end]`` on the bottom strand."""
    return Primer(name, tail + reverse_complement(TEMPLATE[start:end]))


def features_of(result: PcrResult, index: int = 0) -> dict[str, Feature]:
    return {feature.label: feature for feature in result.products[index].record.features}


# --- a product with overhangs --------------------------------------------------------------

F_TAIL, R_TAIL = "ACGGATCC", "CTGAATTCG"


def overhang_product() -> PcrResult:
    """BamHI-type tail on the forward primer, EcoRI-type tail on the reverse one; the
    primers anneal to ``[40:60]`` and ``[230:250]``."""
    template = linear(
        feature("inside", 60, 110),
        feature("minus", 100, 140, Strand.REVERSE),
        feature("cut at the start", 20, 70),
        feature("cut at the end", 230, 270),
        feature("outside", 260, 290),
        feature("before", 0, 30),
    )
    return simulate_pcr(template, forward("F", 40, 60, F_TAIL), backward("R", 230, 250, R_TAIL))


def test_the_overhangs_are_part_of_the_product() -> None:
    result = overhang_product()
    assert result.problems == ()
    (product,) = result.products
    expected = F_TAIL + TEMPLATE[40:250] + reverse_complement(R_TAIL)
    assert product.record.sequence == expected
    # 8 + 210 + 9: the template between the outer ends of the annealed parts, and the tails.
    assert product.size == len(expected) == 227
    assert (product.forward_overhang, product.reverse_overhang) == (F_TAIL, R_TAIL)
    assert product.location == Location.simple(40, 250)
    assert product.record.sequence.startswith("ACGGATCC")
    assert product.record.sequence.endswith("CGAATTCAG")
    assert product.record.topology is Topology.LINEAR
    assert [primer.name for primer in (product.forward, product.reverse)] == ["F", "R"]


def test_features_of_the_template_come_along_shifted_by_the_overhang() -> None:
    found = features_of(overhang_product())
    assert set(found) == {"inside", "minus", "cut at the start", "cut at the end"}
    shift = len(F_TAIL) - 40  # product position = template position + shift
    assert found["inside"].location == Location.simple(60 + shift, 110 + shift)
    assert found["minus"].location == Location.simple(100 + shift, 140 + shift, Strand.REVERSE)
    # A feature that the product cuts is partial at the cut, and starts or ends there.
    start = found["cut at the start"].location.segments[0]
    assert (start.start, start.end, start.fuzzy_start) == (len(F_TAIL), 70 + shift, True)
    end = found["cut at the end"].location.segments[0]
    assert (end.start, end.end, end.fuzzy_end) == (230 + shift, 250 + shift, True)
    assert found["inside"].location.segments[0].fuzzy_start is False


def test_the_product_has_a_history_step_that_names_the_primers() -> None:
    (product,) = overhang_product().products
    (step,) = product.record.history
    assert step.operation == OPERATION_PCR
    assert step.inputs == ("template", "F", "R")
    assert "227 bp" in step.summary


def test_a_mismatch_is_in_the_product() -> None:
    changed = TEMPLATE[40:44] + "A" + TEMPLATE[45:60]  # position 44 is a T
    assert TEMPLATE[44] == "T"
    result = simulate_pcr(linear(), Primer("F", changed), backward("R", 230, 250))
    (product,) = result.products
    assert product.forward_site.mismatches == (4,)
    assert product.record.sequence == changed + TEMPLATE[60:250]
    assert product.record.sequence[4] == "A"


# --- across the origin of a ring -----------------------------------------------------------


def test_a_product_across_the_origin_of_a_ring() -> None:
    """The forward primer itself runs over the origin: ``[185:200] + [0:5]``."""
    template = ring(
        feature("at the start", 0, 10),
        feature("inside", 20, 50),
        feature("beyond", 120, 160),
    )
    primer = Primer("F", "GGTACCGT" + RING[185:] + RING[:5])
    reverse = Primer("R", "TCGACTTA" + reverse_complement(RING[60:80]))
    result = simulate_pcr(template, primer, reverse)
    assert result.problems == ()
    (product,) = result.products
    stretch = RING[185:] + RING[:80]
    assert product.record.sequence == "GGTACCGT" + stretch + "TAAGTCGA"
    assert product.size == 8 + 95 + 8 == 111
    assert product.location == Location((Segment(185, 200), Segment(0, 80)))
    found = features_of(result)
    assert set(found) == {"at the start", "inside"}
    assert found["inside"].location == Location.simple(8 + 15 + 20, 8 + 15 + 50)


def test_a_feature_across_the_origin_is_one_piece_in_the_product() -> None:
    spanning = Feature(
        "CDS",
        Location((Segment(190, 200, Strand.FORWARD), Segment(0, 10, Strand.FORWARD))),
        (Qualifier("label", "across"),),
    )
    primer = Primer("F", "GGTACCGT" + RING[185:] + RING[:5])
    reverse = Primer("R", "TCGACTTA" + reverse_complement(RING[60:80]))
    (product,) = simulate_pcr(ring(spanning), primer, reverse).products
    (found,) = product.record.features
    # 8 bases of tail, then 5 bases of template before the feature, which has no gap.
    assert found.location == Location.simple(8 + 5, 8 + 25)
    assert product.record.sequence[8 + 5 : 8 + 25] == RING[190:] + RING[:10]


def test_primers_that_point_away_from_each_other_make_a_product_around_a_ring() -> None:
    result = simulate_pcr(ring(), forward("F", 140, 160), backward("R", 60, 80))
    (product,) = result.products
    assert product.record.sequence == RING[140:] + RING[:80]
    assert product.size == 140


# --- no product, or several ------------------------------------------------------------------


def codes(result: PcrResult) -> list[str]:
    return [problem.code for problem in result.problems]


def test_no_product_when_a_primer_does_not_bind() -> None:
    nowhere = Primer("X", "GGGGGCCCCCAAAAATTTTTGGGCC")
    result = simulate_pcr(linear(), forward("F", 40, 60), nowhere)
    assert result.products == ()
    assert codes(result) == ["pcr.no_binding_site"]
    assert dict(result.problems[0].params) == {"primer": "X", "record": "template"}


def test_no_product_when_both_primers_read_the_same_way() -> None:
    result = simulate_pcr(linear(), forward("A", 40, 60), forward("B", 100, 120))
    assert result.products == ()
    assert codes(result) == ["pcr.same_direction"]


def test_no_product_when_primers_point_away_from_each_other_on_a_linear_molecule() -> None:
    result = simulate_pcr(linear(), forward("F", 240, 260), backward("R", 60, 80))
    assert result.products == ()
    assert codes(result) == ["pcr.facing_away"]


def test_no_product_when_the_primers_are_too_far_apart() -> None:
    result = simulate_pcr(linear(), forward("F", 40, 60), backward("R", 230, 250), max_size=100)
    assert result.products == ()
    assert codes(result) == ["pcr.too_far_apart"]
    # 210 bp of template between the outer ends, and no tails.
    assert dict(result.problems[0].params)["size"] == 210
    assert dict(result.problems[0].params)["limit"] == 100


def test_a_primer_that_binds_twice_makes_two_products_shortest_first() -> None:
    repeated = TEMPLATE[:120] + TEMPLATE[40:60] + TEMPLATE[140:]
    result = simulate_pcr(linear(sequence=repeated), forward("F", 40, 60), backward("R", 230, 250))
    assert [product.size for product in result.products] == [130, 210]
    assert [product.forward_site.three_prime_end for product in result.products] == [140, 60]


def test_one_primer_that_binds_both_strands_pairs_with_itself() -> None:
    """An inverted repeat: the primer is its own partner, and giving it twice is no more."""
    left = TEMPLATE[40:60]
    sequence = TEMPLATE[:100] + reverse_complement(left) + TEMPLATE[120:]
    result = simulate_pcr(linear(sequence=sequence), Primer("F", left), Primer("G", left))
    assert [product.size for product in result.products] == [20 + 20 + 40]


def test_the_longest_product_is_that_of_the_polymerases() -> None:
    assert MAX_PRODUCT_SIZE == 20_000


# --- what cannot be a template ------------------------------------------------------------------


def test_the_template_must_be_double_stranded_dna() -> None:
    rna = SequenceRecord("mRNA", "ACGU" * 20, molecule_type="mRNA")
    with pytest.raises(ValueError) as error:
        simulate_pcr(rna, forward("F", 40, 60), backward("R", 230, 250))
    assert isinstance(error.value.args[0], Message)
    assert error.value.args[0].code == "pcr.single_stranded"
