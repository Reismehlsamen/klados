"""Classical ligation: the products of a cut vector and cut inserts, and the amounts (core/cloning).

Expected values and their sources (see tests/reference/README.md):

- Sequences of the products are written out by hand from the REBASE cut positions (EcoRI
  G^AATTC, HindIII A^AGCTT, BamHI G^GATCC, BglII A^GATCT, SmaI CCC^GGG), the same
  hand-made rings as in ``test_cloning_construct.py``; each test says how they are put together.
- Hybrid sites of BamHI/BglII (``GGATCT``, ``AGATCC``) are textbook; checked here with the
  restriction search, which is tested against REBASE.
- Amounts: pmol = ng * 1000 / (bp * 650), NEB's rule of thumb. NEB's NEBuilder manual (E2621)
  gives 50 ng of 5000 bp as about 0.015 pmol and 50 ng of 500 bp as about 0.15 pmol (worked out
  here: 0.01538 and 0.1538). For a 4 kb vector (50 ng) and a 1 kb insert at 3:1, the insert is
  3 * 50 * 1000 / 4000 = 37.5 ng (arithmetic; it is also the example of NEB's T4 DNA ligase
  application note).
- A one-base overhang ligates poorly with T4 DNA ligase (NEB Blunt/TA application note).
"""

from __future__ import annotations

import pytest

from core.analysis.digest import digest
from core.analysis.restriction import EndKind, Enzyme, find_cut_sites, rebase_enzymes
from core.cloning.construct import End, Part, parts_from_digest
from core.cloning.ligation import (
    Dephosphorylation,
    ProductKind,
    insert_mass_ng,
    plan_ligation,
    pmol,
)
from core.model import SequenceRecord, Topology


@pytest.fixture(scope="module")
def enzymes() -> dict[str, Enzyme]:
    return {enzyme.name: enzyme for enzyme in rebase_enzymes().enzymes}


def _cut(sequence: str, circular: bool, enzymes, names: str, name: str = "") -> tuple[Part, ...]:
    # Parts are named after their record, and a ligation needs distinct names.
    record = SequenceRecord(
        name or ("vector" if circular else "insert"),
        sequence,
        Topology.CIRCULAR if circular else Topology.LINEAR,
    )
    chosen = [enzymes[name] for name in names.split()]
    return parts_from_digest(record, digest(sequence, chosen, circular=circular, methylation=None))


def _sequences(plan, kind: ProductKind) -> list[str]:
    return [product.record.sequence for product in plan.of_kind(kind)]


# --- two different enzymes: directed, no way to close the vector ----------------------------


def test_two_enzymes_give_one_directed_product_and_no_empty_vector(enzymes) -> None:
    core = "ATGGCCATGGT"
    vector = _cut("ACGTACGAATTCTTTTAAGCTTCATGCATGCA", True, enzymes, "EcoRI HindIII")
    backbone = max(vector, key=len)
    insert = _cut("TTGAATTC" + core + "AAGCTTAA", False, enzymes, "EcoRI HindIII")[1]
    plan = plan_ligation(backbone, [insert], name="clone")
    # By hand (see test_cloning_construct): the stuffer is replaced by the insert, the ring
    # starts at the HindIII cut.
    assert [(p.kind, p.product.record.sequence) for p in plan.products] == [
        (ProductKind.WANTED, "AGCTTCATGCATGCAACGTACGAATTC" + core + "A")
    ]
    assert plan.dephosphorylation is Dephosphorylation.NOT_NEEDED
    assert plan.notes == ()


# --- one enzyme: closing and both orientations ----------------------------------------------


def test_one_enzyme_gives_both_orientations_and_the_empty_vector(enzymes) -> None:
    (opened,) = _cut("ACGTACGAATTCCATGCATGCA", True, enzymes, "EcoRI")
    insert = _cut("TTGAATTCAAACCCGGGTGAATTCTT", False, enzymes, "EcoRI")[1]
    plan = plan_ligation(opened, [insert])
    cut_vector = "AATTCCATGCATGCAACGTACG"
    # The insert span is AATTC AAACCCGGGT G AATT; turned round it is its reverse complement.
    assert _sequences(plan, ProductKind.WANTED) == [cut_vector + "AATTCAAACCCGGGTG"]
    assert _sequences(plan, ProductKind.REORIENTED) == [cut_vector + "AATTCACCCGGGTTTG"]
    assert _sequences(plan, ProductKind.EMPTY_VECTOR) == [cut_vector]
    assert len(plan.products) == 3
    assert plan.dephosphorylation is Dephosphorylation.RECOMMENDED

    # Dephosphorylated: the vector cannot close any more, and the cut insert brings phosphates.
    plan = plan_ligation(opened.with_phosphate(False), [insert])
    assert [p.kind for p in plan.products] == [ProductKind.WANTED, ProductKind.REORIENTED]
    assert plan.dephosphorylation is Dephosphorylation.DONE

    # Several inserts only on request: four arrangements of two copies, each 22 + 2 * 16 bp.
    assert not plan.of_kind(ProductKind.SEVERAL_INSERTS)
    more = plan_ligation(opened, [insert], with_several_inserts=True)
    tandems = more.of_kind(ProductKind.SEVERAL_INSERTS)
    assert len(tandems) == 4 and {len(t.record) for t in tandems} == {54}
    assert len({t.record.sequence for t in tandems}) == 4


# --- BamHI with BglII -----------------------------------------------------------------------


def test_bamhi_vector_takes_a_bglii_insert_and_leaves_hybrid_sites(enzymes) -> None:
    (opened,) = _cut("ACGTACGTACGGATCCTTGCATTGCA", True, enzymes, "BamHI")
    insert = _cut("TTAGATCTCCCCAAAAGGAGATCTTT", False, enzymes, "BglII")[1]
    plan = plan_ligation(opened, [insert])
    backbone = "GATCCTTGCATTGCAACGTACGTACG"
    # By hand: the BglII fragment is GATC TCCCCAAAAGGA GATC, in the other orientation
    # its reverse complement GATC TCCTTTTGGGG AGATC.
    assert _sequences(plan, ProductKind.WANTED) == [backbone + "GATCTCCCCAAAAGGA"]
    assert _sequences(plan, ProductKind.REORIENTED) == [backbone + "GATCTCCTTTTGGGGA"]
    assert plan.dephosphorylation is Dephosphorylation.RECOMMENDED
    both = [enzymes["BamHI"], enzymes["BglII"]]
    for item in plan.products:
        text = item.product.record.sequence
        if item.kind is ProductKind.EMPTY_VECTOR:
            # The vector closes with its own ends: the BamHI site is back.
            assert [c.enzyme.name for c in find_cut_sites(text, both, circular=True)] == ["BamHI"]
        else:
            assert "GGATCT" in text + text[:5] and "AGATCC" in text + text[:5]
            assert find_cut_sites(text, both, circular=True) == []


# --- blunt ends -----------------------------------------------------------------------------


def test_blunt_ends_and_the_phosphate_that_dephosphorylation_needs(enzymes) -> None:
    (opened,) = _cut("TTAACCCGGGAATT", True, enzymes, "SmaI")
    insert = Part("insert", "ATGAAATTTGGC").with_phosphate(True)
    plan = plan_ligation(opened, [insert])
    ring = "GGGAATTTTAACCC"
    assert _sequences(plan, ProductKind.WANTED) == [ring + "ATGAAATTTGGC"]
    assert _sequences(plan, ProductKind.REORIENTED) == [ring + "GCCAAATTTCAT"]
    assert _sequences(plan, ProductKind.EMPTY_VECTOR) == [ring]
    assert plan.dephosphorylation is Dephosphorylation.RECOMMENDED
    assert plan_ligation(opened.with_phosphate(False), [insert]).dephosphorylation is (
        Dephosphorylation.DONE
    )

    # A PCR product has no 5' phosphate: dephosphorylating the vector would leave nothing.
    pcr = Part("pcr", "ATGAAATTTGGC")
    plan = plan_ligation(opened, [pcr])
    assert plan.dephosphorylation is Dephosphorylation.PREVENTS_PRODUCT
    assert len(plan.of_kind(ProductKind.WANTED)) == 1  # as it is, one nick per junction
    assert any("phosphorylate the insert" in note for note in plan.notes)
    plan = plan_ligation(opened.with_phosphate(False), [pcr])
    assert plan.products == ()
    assert plan.dephosphorylation is Dephosphorylation.PREVENTS_PRODUCT
    assert any(note.startswith("no molecule forms") for note in plan.notes)


# --- TA cloning -----------------------------------------------------------------------------


def test_ta_cloning_needs_no_closing_and_warns_about_the_single_base(enzymes) -> None:
    tail = End(EndKind.THREE_PRIME, 1, True)
    # A-tailed insert: 3' A on each strand; the span holds the T that pairs with the left A.
    insert = Part("taq", "T" + "ATGAAATTTGGC" + "A", tail, tail)
    # T-vector: 3' T on each strand, so the span starts with the A that pairs with it.
    vector = Part("t-vector", "A" + "GGGTTTAAACCC" + "T", tail, tail)
    plan = plan_ligation(vector, [insert])
    assert _sequences(plan, ProductKind.WANTED) == ["AGGGTTTAAACCCT" + "ATGAAATTTGGC"]
    assert _sequences(plan, ProductKind.REORIENTED) == ["AGGGTTTAAACCCT" + "GCCAAATTTCAT"]
    assert not plan.of_kind(ProductKind.EMPTY_VECTOR)  # T and A never pair with themselves
    assert plan.dephosphorylation is Dephosphorylation.NOT_NEEDED
    assert any("one-base overhang" in note for note in plan.notes)


def test_ta_cloning_from_a_blunt_cut_vector_and_a_pcr_product(enzymes) -> None:
    # The laboratory path: a vector cut blunt and T-tailed, a PCR product A-tailed. SmaI
    # CCC^GGG cuts AAAACCCGGGTTTT once, so the backbone reads from the cut: GGGTTTT AAAACCC.
    (cut,) = _cut("AAAACCCGGGTTTT", True, enzymes, "SmaI")
    assert cut.sequence == "GGGTTTTAAAACCC"
    vector = cut.tailed("T")
    insert = Part("insert", "ATGCATGC").tailed("A")
    plan = plan_ligation(vector, [insert])
    # 14 + 8 bases and the two T/A base pairs of the junctions: 24 bp.
    assert _sequences(plan, ProductKind.WANTED) == ["A" + "GGGTTTTAAAACCC" + "T" + "ATGCATGC"]
    assert _sequences(plan, ProductKind.REORIENTED) == ["A" + "GGGTTTTAAAACCC" + "T" + "GCATGCAT"]
    assert not plan.of_kind(ProductKind.EMPTY_VECTOR)
    # Only the vector carries 5' phosphates, so both junctions stay nicked.
    assert len(plan.products[0].product.warnings) == 2
    assert any("one-base overhang" in note for note in plan.notes)


# --- what does not close, and several inserts ------------------------------------------------


def test_one_matching_end_gives_only_a_linear_molecule(enzymes) -> None:
    core = "ATGGCCATGGT"
    backbone = max(
        _cut("ACGTACGAATTCTTTTAAGCTTCATGCATGCA", True, enzymes, "EcoRI HindIII"), key=len
    )
    insert = _cut("TTGAATTC" + core + "GGATCCAA", False, enzymes, "EcoRI BamHI")[1]
    plan = plan_ligation(backbone, [insert])
    assert [p.kind for p in plan.products] == [ProductKind.LINEAR]
    linear = plan.products[0].product
    # Vector span, then the insert without its shared AATT: AATTC core G GATC.
    assert linear.record.sequence == "AGCTTCATGCATGCAACGTACGAATT" + "C" + core + "GGATC"
    assert not linear.record.is_circular
    assert any("only a linear molecule" in note for note in plan.notes)


def test_ends_that_fit_nothing_give_no_product_and_say_why(enzymes) -> None:
    backbone = max(_cut("ACGTACGAATTCTTTTGGATCCCATGCATGCA", True, enzymes, "EcoRI BamHI"), key=len)
    insert = _cut("TTAAGCTTAAACCCGGGTAAGCTTTT", False, enzymes, "HindIII")[1]
    plan = plan_ligation(backbone, [insert])
    assert plan.products == ()
    assert "incompatible ends" in plan.notes[0]


def test_three_fragment_ligation_has_one_arrangement(enzymes) -> None:
    backbone = max(
        _cut("ACGTACGAATTCTTTTAAGCTTCATGCATGCA", True, enzymes, "EcoRI HindIII"), key=len
    )
    first = _cut("TTGAATTCATGGCCATGGTGGATCCAA", False, enzymes, "EcoRI BamHI", "first")[1]
    second = _cut("TTAGATCTCCCCAAAAGGAAGCTTAA", False, enzymes, "BglII HindIII", "second")[1]
    plan = plan_ligation(backbone, [first, second])
    # BamHI and BglII leave the same GATC, so the two inserts follow each other; each of the
    # three junctions shares four bases.
    (wanted,) = plan.products
    assert wanted.kind is ProductKind.WANTED
    assert [p.name for p in wanted.product.placed] == [backbone.name, first.name, second.name]
    assert len(wanted.product.record) == len(backbone) + len(first) + len(second) - 12


def test_a_ligation_needs_inserts_and_distinct_names() -> None:
    vector = Part("a", "ACGT")
    with pytest.raises(ValueError):
        plan_ligation(vector, [])
    with pytest.raises(ValueError):
        plan_ligation(vector, [Part("a", "ACGT")])


# --- amounts --------------------------------------------------------------------------------


def test_pmol_of_neb_examples() -> None:
    assert pmol(50, 5000) == pytest.approx(0.01538, abs=1e-5)
    assert pmol(50, 500) == pytest.approx(0.1538, abs=1e-4)


def test_insert_mass_for_a_molar_ratio() -> None:
    assert insert_mass_ng(50, 4000, 1000, 3) == pytest.approx(37.5)
    assert insert_mass_ng(50, 4000, 1000, 1) == pytest.approx(12.5)
    assert insert_mass_ng(50, 3000, 3000, 1) == pytest.approx(50)  # equal lengths, equal masses
    # The molar amounts really are 3:1.
    assert pmol(insert_mass_ng(50, 4000, 1000, 3), 1000) == pytest.approx(3 * pmol(50, 4000))
    with pytest.raises(ValueError):
        insert_mass_ng(50, 4000, 1000, 0)
    with pytest.raises(ValueError):
        pmol(50, 0)
