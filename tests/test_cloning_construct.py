"""The construct core: parts, which ends join, and the molecules they make (core/cloning).

Expected values and their sources (see tests/reference/README.md):

- The products of the sticky-end cases are written out by hand from the cut positions of
  REBASE: EcoRI G^AATTC (5' overhang AATT), HindIII A^AGCTT (AGCT), BamHI G^GATCC and
  BglII A^GATCT (both GATC), MfeI C^AATTG (AATT), SmaI CCC^GGG (blunt). Each test says
  how the expected sequence is put together.
- BamHI and BglII ends join and leave GGATCT / AGATCC, which neither enzyme cuts again
  (textbook; checked here with the restriction search, which is tested against REBASE).
- The round trip of pBR322 (NCBI J01749.1): cutting with BamHI and SalI and putting the
  two fragments together again must give the molecule back, rotated to the first cut, with
  every feature (also the tet gene, which both sites cut) where it was.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from core.analysis.digest import digest
from core.analysis.restriction import EndKind, Enzyme, find_cut_sites, rebase_enzymes
from core.cloning.construct import (
    AssemblyError,
    End,
    Part,
    assemble,
    assemble_unique,
    joins,
    parts_from_digest,
)
from core.io import read_file
from core.model import Feature, Location, Qualifier, Segment, SequenceRecord, Strand, Topology
from core.model.alphabet import reverse_complement
from core.model.history import OPERATION_ASSEMBLE


@pytest.fixture(scope="module")
def enzymes() -> dict[str, Enzyme]:
    return {enzyme.name: enzyme for enzyme in rebase_enzymes().enzymes}


@pytest.fixture(scope="module")
def pbr322(reference_dir: Path) -> SequenceRecord:
    return read_file(reference_dir / "pBR322_J01749.1.gb").records[0]


@pytest.fixture(scope="module")
def puc19(reference_dir: Path) -> SequenceRecord:
    return read_file(reference_dir / "pUC19_L09137.2.gb").records[0]


def _record(name: str, sequence: str, circular: bool, features=()) -> SequenceRecord:
    topology = Topology.CIRCULAR if circular else Topology.LINEAR
    return SequenceRecord(name, sequence, topology, features=tuple(features))


def _cut(record: SequenceRecord, enzymes, names: str) -> tuple[Part, ...]:
    chosen = [enzymes[name] for name in names.split()]
    return parts_from_digest(
        record, digest(record.sequence, chosen, circular=record.is_circular, methylation=None)
    )


def _ring_equal(a: str, b: str) -> bool:
    return len(a) == len(b) and a in b + b


# --- sticky ends: EcoRI and HindIII ---------------------------------------------------------


def test_directional_cloning_with_ecori_and_hindiii(enzymes) -> None:
    # Vector: ...ACGTAC GAATTC TTTT AAGCTT CATGCATGCA (ring); the stuffer TTTT is cut out.
    vector = _record("vector", "ACGTACGAATTCTTTTAAGCTTCATGCATGCA", True)
    insert_core = "ATGGCCATGGT"
    source = _record("pcr", "TTGAATTC" + insert_core + "AAGCTTAA", False)
    vector_parts = _cut(vector, enzymes, "EcoRI HindIII")
    insert_parts = _cut(source, enzymes, "EcoRI HindIII")
    # Spans by hand: stuffer AATTC TTTT A + AGCT (14), backbone AGCTT + 10 + ACGTAC + G + AATT (26).
    assert [len(p) for p in vector_parts] == [14, 26]
    _, backbone = vector_parts
    insert = insert_parts[1]
    # The end protruding strands, read 5'->3': EcoRI AATT, HindIII AGCT.
    assert (insert.left_overhang, insert.right_overhang) == ("AATT", "AGCT")
    assert insert.left.kind is EndKind.FIVE_PRIME and insert.left.phosphate

    products = assemble([backbone, insert], circular=True, name="clone")
    assert len(products) == 1  # the two enzymes leave only one way round
    # By hand: the backbone's span is AGCTT CATGCATGCA ACGTAC G AATT (it starts at the HindIII
    # cut and ends with the AATT of the EcoRI end); the insert goes in between, and the ring
    # is the original with the stuffer replaced, rotated to the HindIII cut.
    expected = "AGCTTCATGCATGCAACGTACGAATTC" + insert_core + "A"
    product = products[0]
    assert product.record.sequence == expected
    assert product.record.is_circular
    assert [j.shared for j in product.junctions] == ["AATT", "AGCT"]
    assert all(j.open_strands == 0 for j in product.junctions)
    # Self-check with the restriction search: one site of each enzyme, and the insert lies
    # between them.
    cuts = find_cut_sites(
        product.record.sequence, [enzymes["EcoRI"], enzymes["HindIII"]], circular=True
    )
    assert sorted(cut.enzyme.name for cut in cuts) == ["EcoRI", "HindIII"]


def test_ecori_ends_in_both_orientations(enzymes) -> None:
    vector = _record("vector", "ACGTACGAATTCCATGCATGCA", True)
    source = _record("pcr", "TTGAATTCAAACCCGGGTGAATTCTT", False)
    (backbone,) = _cut(vector, enzymes, "EcoRI")
    insert = _cut(source, enzymes, "EcoRI")[1]
    forward, backward = assemble([backbone, insert], circular=True)
    # backbone span: AATTC CATGCATGCA ACGTAC G AATT (top strand AATTC...G plus the AATT of
    # the bottom strand); the insert span: AATT C AAACCCGGGT G AATT.
    cut_vector = "AATTCCATGCATGCAACGTACG"
    assert forward.record.sequence == cut_vector + "AATTCAAACCCGGGTG"
    flipped_insert = reverse_complement("AATTCAAACCCGGGTGAATT")
    assert flipped_insert == "AATTCACCCGGGTTTGAATT"
    assert backward.record.sequence == cut_vector + "AATTCACCCGGGTTTG"
    assert [p.flipped for p in backward.placed] == [False, True]
    assert assemble_unique([backbone], circular=True).record.sequence == cut_vector  # religation


def test_hybrid_sites_of_bamhi_and_bglii(enzymes) -> None:
    vector = _record("vector", "ACGTACGTACGGATCCTTGCATTGCA", True)
    source = _record("frag", "TTAGATCTCCCCAAAAGGAGATCTTT", False)
    (opened,) = _cut(vector, enzymes, "BamHI")
    middle = _cut(source, enzymes, "BglII")[1]
    assert opened.left_overhang == middle.left_overhang == "GATC"
    assert joins(opened, middle) and joins(middle, opened)
    both = assemble([opened, middle], circular=True)
    # By hand. BamHI opened the ring after the first G of GGATCC: the span runs from GATCC
    # round to ...ACGTACG and GATC; the BglII fragment is GATCTCCCCAAAAGGA and GATC.
    backbone = "GATCCTTGCATTGCAACGTACGTACG"
    expected_forward = backbone + "GATCTCCCCAAAAGGA"
    expected_reverse = backbone + "GATCTCCTTTTGGGGA"
    # reverse complement of GATCT CCCCAAAAGG A GATC is GATC T CCTTTTGGGG AGATC
    assert [p.record.sequence for p in both] == [expected_forward, expected_reverse]
    for product in both:
        text = product.record.sequence
        assert "GGATCT" in text + text[:5] and "AGATCC" in text + text[:5]
        # The hybrid sites are the ones neither enzyme cuts: no site of either is left.
        cuts = find_cut_sites(text, [enzymes["BamHI"], enzymes["BglII"]], circular=True)
        assert cuts == []
        assert product.record.history[0].operation == OPERATION_ASSEMBLE
    with pytest.raises(AssemblyError, match="2 different molecules"):
        assemble_unique([opened, middle], circular=True)


def test_ecori_and_mfei_join_and_leave_a_site_neither_cuts(enzymes) -> None:
    vector = _record("vector", "ACGTACGTACGAATTCTTGCATTGCA", True)
    source = _record("frag", "TTCAATTGCCCCCAATTGTT", False)
    (opened,) = _cut(vector, enzymes, "EcoRI")
    middle = _cut(source, enzymes, "MfeI")[1]
    assert joins(opened, middle)
    for product in assemble([opened, middle], circular=True):
        text = product.record.sequence
        assert find_cut_sites(text, [enzymes["EcoRI"], enzymes["MfeI"]], circular=True) == []


# --- 3' overhangs and consistency with the digest --------------------------------------------


def test_overhangs_read_like_the_digest(puc19: SequenceRecord, enzymes) -> None:
    result = digest(
        puc19.sequence,
        [enzymes[name] for name in ("EcoRI", "KpnI", "SacI", "SmaI", "HindIII")],
        circular=True,
        methylation=None,
    )
    parts = parts_from_digest(puc19, result)
    assert len(parts) == len(result.fragments) == 5
    kinds = set()
    for part, fragment in zip(parts, result.fragments, strict=True):
        assert (part.left_overhang, part.right_overhang) == (
            fragment.left_overhang,
            fragment.right_overhang,
        )
        kinds |= {part.left.kind, part.right.kind}
        # The span minus what only one strand carries is the stretch of the top strand.
        top = puc19.extract(fragment.location())
        left = part.left.size if part.left.kind is EndKind.THREE_PRIME else 0
        right = part.right.size if part.right.kind is EndKind.FIVE_PRIME else 0
        assert part.sequence[left : len(part) - right] == top
        assert part.flipped().flipped() == part
    assert kinds == {EndKind.FIVE_PRIME, EndKind.THREE_PRIME, EndKind.BLUNT}


def test_three_prime_ends_join_and_close_a_ring(puc19: SequenceRecord, enzymes) -> None:
    # KpnI GGTAC^C leaves the 3' overhang GTAC; cutting once and closing gives the plasmid.
    (opened,) = _cut(puc19, enzymes, "KpnI")
    assert opened.left.kind is EndKind.THREE_PRIME
    product = assemble_unique([opened], circular=True)
    assert len(product.record) == len(puc19)
    assert _ring_equal(product.record.sequence, puc19.sequence)
    # The ring starts where the span starts: at the cut of the strand that protrudes. For a 3'
    # overhang that is the bottom-strand cut, G^GTAC^C: one base after the G.
    start = puc19.sequence.index("GGTACC") + 1
    assert product.record.sequence == puc19.sequence[start:] + puc19.sequence[:start]


# --- blunt ends and phosphates ---------------------------------------------------------------


def test_blunt_insert_goes_in_both_ways_and_a_missing_phosphate_leaves_a_nick(enzymes) -> None:
    vector = _record("vector", "TTAACCCGGGAATT", True)
    (opened,) = _cut(vector, enzymes, "SmaI")
    assert opened.left.kind is EndKind.BLUNT and opened.left.phosphate
    insert = Part("pcr", "ATGAAATTTGGC")  # blunt, as a PCR product with a proofreading enzyme
    forward, backward = assemble([opened, insert], circular=True)
    ring = "GGGAATTTTAACCC"  # by hand: the cut vector, from the cut round to the cut
    assert forward.record.sequence == ring + "ATGAAATTTGGC"
    assert backward.record.sequence == ring + "GCCAAATTTCAT"
    assert [j.open_strands for j in forward.junctions] == [1, 1]
    assert len(forward.warnings) == 2
    assert "nick" in forward.record.history[0].summary
    # Phosphorylated insert: sealed. Neither side phosphorylated: not ligated at all.
    sealed = assemble([opened, insert.with_phosphate(True)], circular=True)
    assert all(j.open_strands == 0 for p in sealed for j in p.junctions)
    with pytest.raises(AssemblyError, match="no 5' phosphate"):
        assemble([opened.with_phosphate(False), insert], circular=True)
    # One phosphate on each junction is enough.
    assert assemble([opened.with_phosphate(False), insert.with_phosphate(True)], circular=True)


def test_a_part_can_only_be_flipped_into_itself() -> None:
    part = Part("p", "AATTCGGTTTTGAATT", End(EndKind.FIVE_PRIME, 4), End(EndKind.FIVE_PRIME, 4))
    assert part.left_overhang == "AATT" and part.right_overhang == "AATT"
    flipped = part.flipped()
    assert flipped.sequence == reverse_complement(part.sequence)
    assert flipped.flipped() == part
    three = Part("q", "GTACCAAAAGGTAC", End(EndKind.THREE_PRIME, 4), End(EndKind.THREE_PRIME, 4))
    assert (three.left_overhang, three.right_overhang) == ("GTAC", "GTAC")
    with pytest.raises(ValueError):
        End(EndKind.BLUNT, 2)


# --- what does not go together ---------------------------------------------------------------


def test_incompatible_ends_are_refused_with_the_ends_named(enzymes) -> None:
    vector = _record("vector", "ACGTACGAATTCTTTTAAGCTTCATGCATGCA", True)
    source = _record("frag", "TTGAATTCCCCCGGGGGAATTCTT", False)
    _, backbone = _cut(vector, enzymes, "EcoRI HindIII")
    insert = _cut(source, enzymes, "EcoRI")[1]
    assert joins(backbone, insert) and not joins(insert, backbone)
    with pytest.raises(AssemblyError, match=r"incompatible ends.*vector fragment 2") as error:
        assemble([backbone, insert], circular=True)
    assert "AGCT" in str(error.value)
    # As a linear molecule the EcoRI junction is enough (the insert may lie either way round);
    # the other ends stay as they are and are reported with the product.
    lines = assemble([backbone, insert], circular=False)
    assert len(lines) == 2
    assert all(line.left and line.right and not line.record.is_circular for line in lines)


def test_a_5prime_overhang_never_joins_a_3prime_or_blunt_end() -> None:
    five = Part(
        "five",
        "AATTCCCC",
        End(EndKind.FIVE_PRIME, 4),
        End(),
    )
    three = Part("three", "CCCCAATT", End(), End(EndKind.THREE_PRIME, 4))
    blunt = Part("blunt", "CCCC")
    assert not joins(three, five) and not joins(blunt, five) and not joins(three, blunt)
    assert joins(blunt, blunt)
    with pytest.raises(AssemblyError):
        assemble([], circular=False)
    too_many = [Part(f"p{i}", "ACGT") for i in range(9)]
    with pytest.raises(AssemblyError, match="at most"):
        assemble(too_many, circular=False)


def test_ambiguity_is_reported_not_resolved() -> None:
    # Three blunt phosphorylated parts: every order and orientation fits.
    parts = [
        Part(name, seq).with_phosphate(True)
        for name, seq in (("a", "AAAC"), ("b", "GGGT"), ("c", "CCAT"))
    ]
    rings = assemble(parts, circular=True)
    assert len(rings) == 8  # (3-1)! orders of the others times 2**3 orientations, over the mirror
    assert len({p.record.sequence for p in rings}) == 8
    lines = assemble(parts, circular=False)
    assert len(lines) == 24  # 3! orders times 2**3 orientations, each molecule listed once
    with pytest.raises(AssemblyError, match="not one"):
        assemble_unique(parts, circular=True)


# --- features across the seams ---------------------------------------------------------------


def test_a_feature_across_the_origin_of_a_ring_has_two_segments(enzymes) -> None:
    sequence = "ACGTTAGCTAGCTAGGAATTCTTGACCAGTCAGTCAATG"
    cut = sequence.index("GAATTC") + 1  # the top-strand cut of EcoRI
    length = len(sequence)
    # One feature across the EcoRI cut, one reverse feature elsewhere, one that holds the site
    # and lies on both sides of the cut with a note and a translation.
    across = Feature("misc_feature", Location.simple(cut - 3, cut + 6), [Qualifier("note", "x")])
    reverse = Feature("gene", Location.simple(2, 9, Strand.REVERSE), [Qualifier("gene", "g")])
    protein = Feature("CDS", Location.simple(cut - 6, cut + 9), [Qualifier("translation", "MKV")])
    record = _record("ring", sequence, True, [across, reverse, protein])
    (opened,) = _cut(record, enzymes, "EcoRI")
    assert len(opened) == length + 4
    # Cut out of the ring, a feature on the cut is two partial pieces.
    assert any(s.fuzzy_end for f in opened.features for s in f.location.segments) and any(
        s.fuzzy_start for f in opened.features for s in f.location.segments
    )
    product = assemble_unique([opened], circular=True).record
    assert product.sequence == sequence[cut:] + sequence[:cut]
    by_label = {f.label: f for f in product.features}
    # The ring starts at the cut, so the feature that lay across it now lies across the
    # origin: two segments, the first up to the end of the sequence, no flag left.
    assert by_label["x"].location.segments == (
        Segment(length - 3, length),
        Segment(0, 6),
    )
    assert by_label["x"].location.to_insdc() == f"join({length - 2}..{length},1..6)"
    # The reverse feature lies behind the cut and has only moved.
    assert by_label["g"].location == Location.simple(
        2 - cut + length, 9 - cut + length, Strand.REVERSE
    )
    # The CDS was cut and joined again, but its translation is gone (open point).
    cds = by_label["CDS"]
    assert cds.location.segments == (Segment(length - 6, length), Segment(0, 9))
    assert cds.qualifier("translation") is None
    assert len(product.features) == 3


def test_round_trip_of_pbr322_with_a_gene_cut_by_both_enzymes(
    pbr322: SequenceRecord, enzymes
) -> None:
    result = digest(
        pbr322.sequence, [enzymes["BamHI"], enzymes["SalI"]], circular=True, methylation=None
    )
    parts = parts_from_digest(pbr322, result)
    assert len(parts) == 2
    # Directional: GATC (BamHI) and TCGA (SalI) never meet, so there is only one molecule.
    product = assemble_unique(parts, circular=True, name="pBR322 again").record
    start = result.fragments[0].start  # the molecule begins at the first cut
    length = len(pbr322)
    assert product.sequence == pbr322.sequence[start:] + pbr322.sequence[:start]
    expected = {}
    for feature in pbr322.features:
        expected.setdefault((feature.type, _rotated(feature.location, start, length).to_insdc()), 0)
        expected[(feature.type, _rotated(feature.location, start, length).to_insdc())] += 1
    found = {}
    for feature in product.features:
        key = (feature.type, feature.location.to_insdc())
        found[key] = found.get(key, 0) + 1
    assert found == expected
    # Features that no cut touched keep every qualifier; the cut genes lose /translation only.
    by_key = {(f.type, f.location.to_insdc()): f for f in product.features}
    bla = next(f for f in pbr322.features if f.type == "CDS" and f.qualifier("gene") == "bla")
    moved = by_key[("CDS", _rotated(bla.location, start, length).to_insdc())]
    assert moved.qualifiers == bla.qualifiers
    tet = next(f for f in pbr322.features if f.type == "CDS" and f.qualifier("gene") == "tet")
    joined = by_key[("CDS", _rotated(tet.location, start, length).to_insdc())]
    assert joined.location.is_compound  # the tet gene runs across the new origin
    assert all(not (s.fuzzy_start or s.fuzzy_end) for s in joined.location.segments)
    assert joined.qualifiers == tuple(q for q in tet.qualifiers if q.key != "translation")
    assert product.history[0].inputs == tuple(part.name for part in parts)


def _rotated(location: Location, start: int, length: int) -> Location:
    """A location of a ring in the coordinates of the ring rotated to begin at ``start``."""
    top = location.on_top_strand().segments
    pieces: list[Segment] = []
    for s in top:
        low, high = (s.start - start) % length, (s.end - start) % length or length
        if low < high or s.start == s.end:
            pieces.append(Segment(low, low + (s.end - s.start)))
        else:
            pieces.extend((Segment(low, length), Segment(0, high)))
    # Joining neighbours that now meet at the origin is not needed: segments of one stretch
    # stay apart exactly where the ring is cut.
    return Location(tuple(pieces)).on_strand(location.strand or Strand.FORWARD)


# --- refusals that guard against a silently wrong or endless answer --------------------------


def test_a_digest_of_the_other_topology_is_refused(enzymes) -> None:
    ring = _record("ring", "ACGTACGAATTCTTGCATGCAAGCTTCATGCAACGT", True)
    wrong = digest(ring.sequence, [enzymes["EcoRI"], enzymes["HindIII"]], circular=False)
    with pytest.raises(ValueError, match="topology"):
        parts_from_digest(ring, wrong)
    line = _record("line", ring.sequence, False)
    with pytest.raises(ValueError, match="topology"):
        parts_from_digest(
            line, digest(line.sequence, [enzymes["EcoRI"]], circular=True, methylation=None)
        )


def test_a_digest_of_another_record_of_the_same_length_is_refused(enzymes) -> None:
    mine = _record("mine", "ACGTACGAATTCTTGCATGCAAGCTTCATGCAACGT", True)
    other = _record("other", "ACGTACGTACGTTTGCATGCAGAATTCATGCAACGT", True)  # EcoRI elsewhere
    assert len(mine) == len(other)
    result = digest(other.sequence, [enzymes["EcoRI"]], circular=True, methylation=None)
    with pytest.raises(ValueError, match="not in the sequence"):
        parts_from_digest(mine, result)
    assert parts_from_digest(other, result)


def test_blunt_parts_that_fit_everywhere_are_refused_before_any_molecule_is_built() -> None:
    def parts(count: int) -> list[Part]:
        return [
            Part(f"p{i}", "ACGTAG"[i % 5 :] + "G" * i).with_phosphate(True) for i in range(count)
        ]

    assert len(assemble(parts(5), circular=True)) == 384  # 4! orders * 2**4 orientations
    for circular in (True, False):
        with pytest.raises(AssemblyError, match="too many ways"):
            assemble(parts(8), circular=circular)
    # A part that fits nothing must not make the search wander through every other order.
    odd = [*parts(7), Part("odd", "AATTCC", End(EndKind.FIVE_PRIME, 4)).with_phosphate(True)]
    with pytest.raises(AssemblyError):
        assemble(odd, circular=True)


def test_equal_features_of_different_records_are_not_joined(enzymes) -> None:
    qualifiers = [Qualifier("organism", "synthetic construct")]
    first = _record(
        "a",
        "AAAAAGAATTCCCCCCCC",
        False,
        [Feature("misc_feature", Location.simple(2, 16), qualifiers)],
    )
    second = _record(
        "b",
        "TTTTTGAATTCGGGGGGGGGG",
        False,
        [Feature("misc_feature", Location.simple(3, 18), qualifiers)],
    )
    left = _cut(first, enzymes, "EcoRI")[0]
    right = _cut(second, enzymes, "EcoRI")[1]
    (product,) = assemble([left, right], circular=False)
    assert product.record.sequence == "AAAAAGAATTCGGGGGGGGGG"
    # Two pieces of two unrelated features stay two partial features: the first ends at the
    # junction (a: 3..16 cut after 10), the second starts there (b: 4..18, from base 7 on).
    assert [f.location.to_insdc() for f in product.record.features] == ["3..>10", "<7..18"]
    # The two halves of one record still become one feature (see the pBR322 round trip).
    own = _cut(first, enzymes, "EcoRI")
    (again,) = assemble(own, circular=False)
    assert [f.location.to_insdc() for f in again.record.features] == ["3..16"]
