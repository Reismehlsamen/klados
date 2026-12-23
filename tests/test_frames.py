"""Whether the CDS features of a record still read in frame (core/analysis/frames.py).

Expected values are worked out by hand from the short sequences written out here, with
the standard genetic code (ATG the one start codon, TAA and TGA stops), so every finding
follows from the bases in the test itself. The products of a ligation and of Golden Gate
are put together from parts written out here as well, as in
``tests/test_cloning_golden_gate.py``: the ring is the vector from its own left overhang,
then the insert without the overhang it shares with the vector.
"""

from __future__ import annotations

import pytest

from core.analysis import RecordKind
from core.analysis.frames import check_frames
from core.analysis.record_analysis import AnalysisSettings, analyse
from core.analysis.restriction import EndKind, Enzyme, rebase_enzymes
from core.cloning.construct import End, Part
from core.cloning.golden_gate import plan_golden_gate
from core.cloning.ligation import ProductKind, plan_ligation
from core.io import read_file
from core.model import Feature, Location, Qualifier, SequenceRecord, Strand, Topology
from core.model.location import JoinOperator, Segment


@pytest.fixture(scope="module")
def enzymes() -> dict[str, Enzyme]:
    return {enzyme.name: enzyme for enzyme in rebase_enzymes().enzymes}


def _record(bases: str, *features: Feature, circular: bool = False) -> SequenceRecord:
    topology = Topology.CIRCULAR if circular else Topology.LINEAR
    return SequenceRecord("test", bases, topology, features=features)


def _cds(start: int, end: int, *qualifiers: Qualifier) -> Feature:
    return Feature("CDS", Location.simple(start, end), qualifiers)


def _codes(record: SequenceRecord) -> list[str]:
    return [problem.message.code for problem in check_frames(record)]


# --- the three findings ------------------------------------------------------------------


def test_a_cds_that_reads_through_says_nothing() -> None:
    assert check_frames(_record("ATGAAATAA", _cds(0, 9))) == ()


def test_one_base_more_breaks_the_length() -> None:
    # ATG AAA ATA, one base left over; still M K I, so the length is the only finding.
    (problem,) = check_frames(_record("ATGAAAATAA", _cds(0, 10)))
    assert problem.message.code == "frame.length"
    assert problem.message.params["extra"] == 1
    assert problem.feature.type == "CDS"
    assert problem.location == Location.simple(0, 10)


def test_a_stop_codon_inside_is_found() -> None:
    # ATG TAA AAA TAA: M * K *, the stop at the end is where one belongs.
    assert _codes(_record("ATGTAAAAATAA", _cds(0, 12))) == ["frame.inner_stop"]


def test_a_cds_without_a_start_codon_is_found() -> None:
    # GGG AAA TAA: G K *, the length and the stop are right, the first codon is not.
    (problem,) = check_frames(_record("GGGAAATAA", _cds(0, 9)))
    assert problem.message.code == "frame.no_start"
    assert problem.message.params["codon"] == "GGG"


# --- when it has to stay silent ----------------------------------------------------------


def test_an_open_end_says_nothing() -> None:
    bases = "ATGAAAATAA"  # one base too many, and GGG as the first codon below
    assert _codes(_record(bases, _cds(0, 10))) == ["frame.length"]
    for fuzzy in ({"fuzzy_start": True}, {"fuzzy_end": True}):
        location = Location((Segment(0, 10, Strand.FORWARD, **fuzzy),))
        assert check_frames(_record(bases, Feature("CDS", location))) == ()


def test_an_open_end_of_a_reverse_feature_says_nothing() -> None:
    # The top strand reads CTTATTTCAT, the feature ATG AAA TAA G: one base left over.
    bases = "CTTATTTCAT"
    reverse = Location((Segment(0, 10, Strand.REVERSE),))
    assert _codes(_record(bases, Feature("CDS", reverse))) == ["frame.length"]
    # The 5' end of a reverse feature is the end of its first segment.
    open_5prime = Location((Segment(0, 10, Strand.REVERSE, fuzzy_end=True),))
    assert check_frames(_record(bases, Feature("CDS", open_5prime))) == ()


def test_parts_listed_with_order_say_nothing() -> None:
    location = Location(
        (Segment(0, 4, Strand.FORWARD), Segment(6, 9, Strand.FORWARD)), JoinOperator.ORDER
    )
    assert check_frames(_record("ATGAAATAATAA", Feature("CDS", location))) == ()


def test_only_a_cds_is_looked_at() -> None:
    assert check_frames(_record("GGGAAAATAA", Feature("gene", Location.simple(0, 10)))) == ()


def test_a_codon_start_already_says_the_start_lies_outside() -> None:
    # From base 2: GGG AAA TAA, a complete protein whose first codon is no start codon.
    feature = _cds(0, 10, Qualifier("codon_start", "2"))
    assert check_frames(_record("GGGGAAATAA", feature)) == ()
    # The same holds for the other two findings: the 5' end of such a feature is cut off,
    # whether or not the file also writes a "<".
    length = _cds(0, 11, Qualifier("codon_start", "2"))
    assert check_frames(_record("GGGGAAATAAC", length)) == ()
    inner_stop = _cds(0, 13, Qualifier("codon_start", "2"))
    assert check_frames(_record("GGGTAAAAATAAA", inner_stop)) == ()


def test_a_pseudogene_says_nothing() -> None:
    # ATG TAA AAA TAA with one base too many: a stop inside and a length that does not
    # come out are what a pseudogene looks like, so both findings are wrong there.
    bases = "ATGTAAAAATAAC"
    assert _codes(_record(bases, _cds(0, 13))) == ["frame.length", "frame.inner_stop"]
    for qualifier in (Qualifier("pseudo"), Qualifier("pseudogene", "unitary")):
        assert check_frames(_record(bases, _cds(0, 13, qualifier))) == ()


def test_less_than_one_codon_says_nothing() -> None:
    # A location between two bases (INSDC 4^4) is allowed and is no gene to judge.
    between = Location((Segment(3, 3),))
    assert check_frames(_record("ATGAAATAA", Feature("CDS", between))) == ()
    assert check_frames(_record("ATGAAATAA", _cds(0, 2))) == ()


# --- joins and strands ---------------------------------------------------------------------


def test_a_cds_across_the_origin() -> None:
    bases = "AAATAACCCATG"  # the CDS reads ATG (bases 10-12) + AAATAA (bases 1-6)
    across = Location((Segment(9, 12), Segment(0, 6)))
    assert check_frames(_record(bases, Feature("CDS", across), circular=True)) == ()
    one_more = Location((Segment(8, 12), Segment(0, 6)))  # CATG AAATAA
    assert "frame.length" in _codes(_record(bases, Feature("CDS", one_more), circular=True))


def test_a_cds_on_the_reverse_strand() -> None:
    # The top strand reads TTATTTCAT, the feature ATG AAA TAA.
    reverse = Location((Segment(0, 9, Strand.REVERSE),))
    assert check_frames(_record("TTATTTCAT", Feature("CDS", reverse))) == ()


# --- the analysis of a record ----------------------------------------------------------------


def test_the_analysis_carries_the_problems_and_keeps_them() -> None:
    record = _record("ATGAAAATAA", _cds(0, 10))
    settings = AnalysisSettings(orfs=None)
    result = analyse(record, RecordKind.SEQUENCE, settings)
    assert [problem.message.code for problem in result.frame_problems] == ["frame.length"]
    again = analyse(record, RecordKind.SEQUENCE, settings, result)
    assert again.frame_problems is result.frame_problems


# --- after a construct is put together ---------------------------------------------------


def _sticky(bases: str) -> End:
    """A cut end with a 5' overhang of as many bases, phosphorylated."""
    return End(EndKind.FIVE_PRIME, len(bases), True)


def test_a_ligation_product_names_the_junction_in_the_feature() -> None:
    # EcoRI leaves AATT. The vector's CDS runs into its right overhang: ATG AAA GGG AAA
    # AAT T, 16 bases, one left over, so the insert comes in out of frame.
    end = _sticky("AATT")
    cds = _cds(10, 26)
    vector = Part("vector", "AATT" + "CCCCCC" + "ATGAAAGGGAAA" + "AATT", end, end, (cds,))
    insert = Part("insert", "AATT" + "GGGTTTCCC" + "AATT", end, end)
    plan = plan_ligation(vector, [insert], name="clone")
    (wanted,) = plan.of_kind(ProductKind.WANTED)
    # 26 + 17 bases, each shared overhang counted once: 35 bases, the junctions at 22 and 0.
    assert len(wanted.record) == 35
    (warning,) = [w for w in wanted.warnings if w.code.startswith("construct.frame")]
    assert warning.code == "construct.frame_junction"
    assert warning.params["junction"] == "vector | insert"
    assert warning.params["problem"].code == "frame.length"


def test_a_golden_gate_product_names_the_junction_in_the_feature(enzymes) -> None:
    # BsaI leaves four bases. As above, the vector's CDS runs into its right fusion site.
    end = _sticky("GCTT")
    bases = "AATG" + "TTTTTTTTTT" + "ATGAAAGGGAAA" + "GCTT"
    vector = Part("vector", bases, end, end, (_cds(14, 30),))
    insert = Part("insert", "GCTT" + "AAACCCTTTGGG" + "AATG", end, end)
    plan = plan_golden_gate(enzymes["BsaI"], [vector, insert], name="clone")
    assert len(plan.product.record) == 42  # 30 + 20 bases, the two fusion sites once each
    (warning,) = [w for w in plan.product.warnings if w.code.startswith("construct.frame")]
    assert warning.params["junction"] == "vector | insert"
    assert warning.params["problem"].code == "frame.length"


def test_the_annotated_plasmids_of_the_reference_say_nothing(reference_dir) -> None:
    """No finding on ordinary files: pBR322 and pDONR carry complete CDS features, the two
    pUC19 entries none at all, and the CDS of the synthetic construct is partial (``>``)."""
    for path in sorted(reference_dir.glob("*.gb")):
        for record in read_file(path).records:
            assert check_frames(record) == (), path.name
