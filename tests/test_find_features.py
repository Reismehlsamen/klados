"""Searching features by name (core/analysis/search.py, find_features).

The features are those of the synthetic reference construct (tests/reference/README.md).
"""

from __future__ import annotations

from core.analysis.search import find_features
from core.io import read_file
from core.model import Feature, Location, Qualifier


def _features(reference_dir):
    (record,) = read_file(reference_dir / "synthetic_circular.gb").records
    return record.features


def _labels(features, hits):
    return [features[i].label for i in hits]


def test_finds_parts_of_names_ignoring_case(reference_dir) -> None:
    features = _features(reference_dir)
    assert _labels(features, find_features(features, "ORIGIN")) == [
        "spans origin",
        "spans origin, reverse",
    ]
    # The CDS is named by /gene=lacZ-alpha; "LACZ" finds it through that qualifier.
    assert [features[i].type for i in find_features(features, "lacz")] == ["CDS"]


def test_finds_words_in_notes_and_exact_types(reference_dir) -> None:
    features = _features(reference_dir)
    assert _labels(features, find_features(features, "quoted")) == ["single base"]
    assert [features[i].type for i in find_features(features, "cds")] == ["CDS"]


def test_never_finds_source_or_nothing(reference_dir) -> None:
    features = _features(reference_dir)
    assert find_features(features, "source") == []
    assert find_features(features, "   ") == []
    assert find_features(features, "no such feature") == []


def test_other_name_qualifiers() -> None:
    location = Location.simple(0, 10)
    features = [
        Feature("misc_feature", location, (Qualifier("locus_tag", "b0344"),)),
        Feature("gene", location, (Qualifier("allele", "lacZ-M15"),)),
        Feature("misc_feature", location, (Qualifier("db_xref", "lacZ"),)),
    ]
    assert find_features(features, "b0344") == [0]
    assert find_features(features, "m15") == [1]
    assert find_features(features, "lacZ") == [1]  # a database link is no name
