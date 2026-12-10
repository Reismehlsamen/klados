"""The analysis of a record (core/analysis/record_analysis.py).

The searches themselves are checked against references in test_restriction.py,
test_digest.py and test_orf.py. Here: an analysis that reuses an earlier one gives what a
fresh analysis gives, and only what applies to a record is computed.
"""

from __future__ import annotations

import dataclasses
import random

from core.analysis import CutFilter, RecordKind, digest, rebase_enzymes
from core.analysis.orf import OrfSettings
from core.analysis.record_analysis import AnalysisSettings, analyse
from core.model import SequenceRecord, Topology, replace_bases

ENZYMES = tuple(rebase_enzymes().get(name) for name in ("EcoRI", "BamHI", "XbaI", "BsaI"))
HINDIII = rebase_enzymes().get("HindIII")


def _record(seed: int = 3, length: int = 5000) -> SequenceRecord:
    generator = random.Random(seed)
    sequence = "".join(generator.choice("ACGT") for _ in range(length))
    return SequenceRecord("random", sequence, Topology.CIRCULAR)


def _comparable(result):
    return (
        result.cut_sites,
        result.listed,
        result.shown_cuts,
        result.orfs,
        result.open_frames,
        result.digests,
    )


SETTINGS = AnalysisSettings(
    enzymes=ENZYMES,
    cut_filter=CutFilter.ALL,
    orfs=OrfSettings(min_codons=30),
    lanes=((), ENZYMES[:1], (ENZYMES[0], HINDIII)),
)


def test_reusing_an_analysis_after_edits_gives_a_fresh_result() -> None:
    generator = random.Random(8)
    record = _record()
    result = analyse(record, RecordKind.SEQUENCE, SETTINGS)
    for _ in range(25):
        position = generator.randrange(len(record))
        bases = "".join(generator.choice("ACGT") for _ in range(generator.choice([1, 6])))
        record = replace_bases(record, position, position + generator.choice([0, 0, 3]), bases)
        result = analyse(record, RecordKind.SEQUENCE, SETTINGS, result)
        assert _comparable(result) == _comparable(analyse(record, RecordKind.SEQUENCE, SETTINGS))


def test_lanes_with_enzymes_outside_the_selection_are_cut_right() -> None:
    record = _record()
    result = analyse(record, RecordKind.SEQUENCE, SETTINGS)
    # HindIII is not among the chosen enzymes: the table leaves it out, the lane has it.
    assert all(cut.enzyme.name != "HindIII" for cut in result.cut_sites)
    expected = digest(
        record.sequence, (ENZYMES[0], HINDIII), circular=True, methylation={"Dam", "Dcm"}
    )
    assert result.digests[2] == expected


def test_changing_the_filter_keeps_the_search() -> None:
    record = _record()
    result = analyse(record, RecordKind.SEQUENCE, SETTINGS)
    unique = analyse(
        record,
        RecordKind.SEQUENCE,
        dataclasses.replace(SETTINGS, cut_filter=CutFilter.UNIQUE),
        result,
    )
    assert unique.search is result.search
    assert unique.orfs is result.orfs
    assert all(count == 1 for _, count in unique.listed)


def test_another_methylation_searches_again() -> None:
    record = SequenceRecord("xbai", "A" * 30 + "TCTAGATC" + "A" * 30)
    result = analyse(record, RecordKind.SEQUENCE, SETTINGS)
    assert [cut.is_blocked for cut in result.cut_sites] == [True]
    unmethylated = analyse(
        record, RecordKind.SEQUENCE, dataclasses.replace(SETTINGS, methylation=frozenset()), result
    )
    assert [cut.is_blocked for cut in unmethylated.cut_sites] == [False]


def test_primers_reads_and_single_strands() -> None:
    record = _record()
    for kind in (RecordKind.PRIMER, RecordKind.SEQUENCING_READ):
        result = analyse(record, kind, SETTINGS)
        assert result.cut_sites == () and result.digests == () and result.orfs == ()
        assert not result.cuts_apply
    single = dataclasses.replace(record, molecule_type="ss-DNA")
    result = analyse(single, RecordKind.SEQUENCE, SETTINGS)
    assert result.cut_sites == () and not result.cuts_apply
    assert result.orfs and all(orf.frame > 0 for orf in result.orfs)


def test_no_record() -> None:
    result = analyse(None, RecordKind.SEQUENCE, SETTINGS)
    assert result.record is None and result.cut_sites == () and not result.cuts_apply


def test_digests_without_orfs() -> None:
    # A digest tab analyses its record for the lanes only; it leaves the ORFs out.
    record = _record()
    settings = AnalysisSettings(orfs=None, lanes=((HINDIII,),))
    result = analyse(record, RecordKind.SEQUENCE, settings)
    assert result.orfs == () and result.open_frames == ()
    full = analyse(record, RecordKind.SEQUENCE, dataclasses.replace(settings, orfs=OrfSettings()))
    assert full.orfs and result.digests == full.digests
