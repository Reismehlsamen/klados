"""Translation of single features (core/analysis/translation.py, translate_feature).

Expected proteins are worked out by hand from the bases in tests/reference/README.md with
the standard genetic code, or taken from the /translation of the reference file; the
origin-spanning case with codon_start 2 was checked with Biopython's
SeqFeature.translate(cds=False), and GTG as a start of table 11 with
Seq.translate(table=11, cds=True).
"""

from __future__ import annotations

from core.analysis.translation import translate_feature
from core.io import read_file
from core.model import Feature, Location, Qualifier, Segment, SequenceRecord, Strand
from core.model.location import JoinOperator


def _construct(reference_dir) -> SequenceRecord:
    (record,) = read_file(reference_dir / "synthetic_circular.gb").records
    return record


def _feature(record: SequenceRecord, label: str) -> Feature:
    (feature,) = [f for f in record.features if f.label == label]
    return feature


def test_the_cds_of_the_construct_gives_its_translation(reference_dir) -> None:
    record = _construct(reference_dir)
    (cds,) = [f for f in record.features if f.type == "CDS"]
    result = translate_feature(record, cds)
    assert result.protein == "MTMITPSLHACRSTLEDPRVPSSNSLAVVLQRRDWENPGV"
    assert result.problems == ()
    assert (result.table, result.codon_start) == (1, 1)


def test_across_the_origin_with_codon_start_and_table(reference_dir) -> None:
    record = _construct(reference_dir)
    location = _feature(record, "spans origin").location  # join(111..120,1..10)
    feature = Feature(
        "misc_feature",
        location,
        (Qualifier("codon_start", "2"), Qualifier("transl_table", "11")),
    )
    # CCCTGGCGTTATGACCATGA from base 2: CCT GGC GTT ATG ACC ATG, one base left over.
    result = translate_feature(record, feature)
    assert result.protein == "PGVMTM"
    assert (result.table, result.codon_start) == (11, 2)
    assert any("multiple of three" in p for p in result.problems)


def test_reverse_strand_across_the_origin(reference_dir) -> None:
    record = _construct(reference_dir)
    feature = _feature(record, "spans origin, reverse")
    # complement(join(115..120,1..6)) reads GGTCATAACGCC: GGT CAT AAC GCC.
    assert translate_feature(record, feature).protein == "GHNA"


def _record(bases: str) -> SequenceRecord:
    return SequenceRecord("test", bases)


def test_an_alternative_start_codon_reads_as_methionine_in_a_cds_only() -> None:
    record = _record("GTGAAATAA")
    table11 = (Qualifier("transl_table", "11"),)
    cds = Feature("CDS", Location.simple(0, 9), table11)
    assert translate_feature(record, cds).protein == "MK*"
    other = Feature("misc_feature", Location.simple(0, 9), table11)
    assert translate_feature(record, other).protein == "VK*"
    # GTG is no start codon of the standard code.
    assert translate_feature(record, Feature("CDS", Location.simple(0, 9))).protein == "VK*"
    # An open 5' end: the real start lies outside, so the first codon is read as it is.
    fuzzy = Location((Segment(0, 9, Strand.FORWARD, fuzzy_start=True),))
    assert translate_feature(record, Feature("CDS", fuzzy, table11)).protein == "VK*"


def test_problems_are_named() -> None:
    record = _record("ATGTAAGGGTGA")
    location = Location.simple(0, 12)
    stop_inside = translate_feature(record, Feature("CDS", location))
    assert stop_inside.protein == "M*G*"
    assert any("stop codon inside" in p for p in stop_inside.problems)

    differs = Feature("CDS", Location.simple(0, 6), (Qualifier("translation", "MK"),))
    assert any("differs" in p for p in translate_feature(record, differs).problems)
    same = Feature("CDS", Location.simple(0, 6), (Qualifier("translation", "M"),))
    assert translate_feature(record, same).problems == ()

    bad = Feature("CDS", location, (Qualifier("codon_start", "4"), Qualifier("transl_table", "99")))
    result = translate_feature(record, bad)
    assert (result.codon_start, result.table) == (1, 1)
    assert len(result.problems) >= 2

    ordered = Location(
        (Segment(0, 3, Strand.FORWARD), Segment(6, 9, Strand.FORWARD)), JoinOperator.ORDER
    )
    assert any("order" in p for p in translate_feature(record, Feature("CDS", ordered)).problems)
