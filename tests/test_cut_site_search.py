"""Searching cut sites again after an edit (``CutSiteSearch.for_sequence``).

The reference is the full search, which tests/test_restriction.py checks against REBASE,
hand-worked sequences and Biopython: after any edit, searching only around the change
must give exactly what a full search of the edited sequence gives, in the same order.
"""

from __future__ import annotations

import random

import pytest

from core.analysis import rebase_enzymes
from core.analysis.restriction import CutSiteSearch, find_cut_sites

ALL_ENZYMES = rebase_enzymes().enzymes
# Short sites cut often; enzymes cutting outside their site (BaeI, BsaI) or on both sides
# of it reach far; DpnI depends on Dam methylation. Together they exercise every rule.
SOME = [
    rebase_enzymes().get(name)
    for name in (
        "EcoRI",
        "BsaI",
        "BaeI",
        "DpnI",
        "MboI",
        "XbaI",
        "Acc65I",
        "CviAII",
        "BglI",
        "BcgI",
        "AloI",
    )
]


def _random_edit(generator: random.Random, sequence: str) -> str:
    n = len(sequence)
    kind = generator.choice(["insert", "delete", "replace", "origin"])
    size = generator.choice([1, 1, 2, 4, 7, 30])
    position = generator.randrange(n)
    bases = "".join(generator.choice("ACGTGATCCWGG") for _ in range(size)).replace("W", "A")
    if kind == "insert":
        return sequence[:position] + bases + sequence[position:]
    if kind == "delete":
        return sequence[:position] + sequence[position + size :]
    if kind == "replace":
        return sequence[:position] + bases + sequence[position + size :]
    # Near the origin, where circular sites wrap.
    if generator.random() < 0.5:
        return bases + sequence[size:]
    return sequence[: n - size] + bases


def _assert_same(search: CutSiteSearch, sequence: str, circular: bool, methylation) -> None:
    expected = find_cut_sites(sequence, search.enzymes, circular=circular, methylation=methylation)
    assert list(search.cuts) == expected
    # The locations, which are built only when asked for, agree as well.
    assert [cut.site for cut in search.cuts] == [cut.site for cut in expected]


@pytest.mark.parametrize("circular", [False, True])
@pytest.mark.parametrize("methylation", [None, frozenset(), frozenset({"Dam", "Dcm"})])
def test_after_random_edits_the_result_is_that_of_a_full_search(circular, methylation) -> None:
    generator = random.Random(hash((circular, methylation is None, bool(methylation))) & 0xFFFF)
    # Many GATC and CCWGG, so that methylation matters.
    sequence = "".join(generator.choice(["A", "C", "G", "T", "GATC", "CCTGG"]) for _ in range(900))
    search = CutSiteSearch.run(sequence, SOME, circular=circular, methylation=methylation)
    for _ in range(60):
        sequence = _random_edit(generator, sequence)
        search = search.for_sequence(sequence)
        _assert_same(search, sequence, circular, methylation)


@pytest.mark.parametrize("circular", [False, True])
def test_all_enzymes_after_edits(circular) -> None:
    generator = random.Random(11)
    sequence = "".join(generator.choice("ACGT") for _ in range(6000))
    methylation = {"Dam", "Dcm"}
    search = CutSiteSearch.run(sequence, ALL_ENZYMES, circular=circular, methylation=methylation)
    for _ in range(12):
        sequence = _random_edit(generator, sequence)
        search = search.for_sequence(sequence)
        _assert_same(search, sequence, circular, methylation)


def test_short_sequences_and_large_changes_are_searched_in_full() -> None:
    search = CutSiteSearch.run("GAATTC", SOME, circular=True)
    for sequence in ("GAATTCA", "", "A", "GAATTCGAATTC" * 3, "TTTT"):
        search = search.for_sequence(sequence)
        _assert_same(search, sequence, True, None)


def test_the_topology_may_change() -> None:
    sequence = "GGTCTCAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAGAATT" * 3 + "C"
    search = CutSiteSearch.run(sequence, SOME, circular=False)
    search = search.for_sequence(sequence, circular=True)
    _assert_same(search, sequence, True, None)


def test_an_unchanged_sequence_keeps_the_search() -> None:
    search = CutSiteSearch.run("ACGAATTCGT" * 50, SOME)
    assert search.for_sequence("acgaattcgt" * 50) is search
