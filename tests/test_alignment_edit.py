"""Editing an alignment by hand: every expected row below is worked out by hand, and
random edits are checked against what must always hold (no residue changed or moved past
another, rows equally long, undoing a slide gives the same alignment)."""

from __future__ import annotations

import random

import pytest

from core.align import (
    AlignmentEditError,
    AlignSource,
    MultipleAlignment,
    SequenceKind,
    alignment_from_rows,
    empty_columns,
    insert_gaps,
    move_rows,
    remove_empty_columns,
    remove_gaps,
    remove_rows,
    slide,
    slide_limits,
)


def _alignment(*rows: str) -> MultipleAlignment:
    return alignment_from_rows([(f"r{i}", row) for i, row in enumerate(rows)])


def test_gaps_are_inserted_in_the_chosen_rows_only() -> None:
    before = _alignment("ACGTACGT", "ACG--CGT", "ACGTAC--")
    after = insert_gaps(before, range(0, 1), 2, 3)
    assert after.rows == ("AC---GTACGT", "ACG--CGT---", "ACGTAC-----")
    assert before.rows == ("ACGTACGT", "ACG--CGT", "ACGTAC--")
    assert insert_gaps(before, range(0, 3), 0, 1).rows == ("-ACGTACGT", "-ACG--CGT", "-ACGTAC--")


def test_gaps_behind_everything_are_not_kept() -> None:
    before = _alignment("ACGT", "AC--")
    assert insert_gaps(before, range(0, 2), 4, 2).rows == before.rows


def test_only_gaps_can_be_removed() -> None:
    before = _alignment("AC--GT", "ACTTGT")
    assert remove_gaps(before, range(0, 1), 2, 4).rows == ("ACGT--", "ACTTGT")
    with pytest.raises(AlignmentEditError, match="only gaps"):
        remove_gaps(before, range(0, 2), 2, 4)
    with pytest.raises(AlignmentEditError, match="only gaps"):
        remove_gaps(before, range(0, 1), 1, 3)


def test_removing_and_inserting_are_each_others_opposite() -> None:
    before = _alignment("ACGTA-CGT", "ACGTATCGT")
    inserted = insert_gaps(before, range(0, 1), 3, 2)
    assert remove_gaps(inserted, range(0, 1), 3, 5).rows == before.rows


def test_a_block_slides_over_the_gaps_beside_it() -> None:
    before = _alignment("AC--GT-A", "ACGTGTTA")
    assert slide_limits(before, range(0, 1), 4, 6) == (2, 1)
    assert slide(before, range(0, 1), 4, 6, -2).rows == ("ACGT---A", "ACGTGTTA")
    assert slide(before, range(0, 1), 4, 6, 1).rows == ("AC---GTA", "ACGTGTTA")
    for shift in (-3, 2):
        with pytest.raises(AlignmentEditError, match="only slide over gaps"):
            slide(before, range(0, 1), 4, 6, shift)
    assert slide(before, range(0, 1), 4, 6, 0) is before


def test_a_block_of_rows_slides_as_far_as_all_of_them_can() -> None:
    before = _alignment("A---CGT", "AA--CGT", "AAACCGT")
    assert slide_limits(before, range(0, 2), 4, 6) == (2, 0)
    assert slide(before, range(0, 2), 4, 6, -2).rows == ("A-CG--T", "AACG--T", "AAACCGT")


def test_the_end_of_a_row_slides_beyond_the_last_column() -> None:
    before = _alignment("ACGT", "ACGT")
    assert slide_limits(before, range(0, 1), 2, 4) == (0, None)
    assert slide(before, range(0, 1), 2, 4, 3).rows == ("AC---GT", "ACGT---")
    # With gaps behind the block, too, and only as many columns as are needed.
    padded = _alignment("ACGT--", "ACGTAC")
    assert slide(padded, range(0, 1), 2, 4, 2).rows == ("AC--GT", "ACGTAC")
    assert slide(padded, range(0, 1), 2, 4, 3).rows == ("AC---GT", "ACGTAC-")


def test_empty_columns_are_found_and_dropped() -> None:
    before = _alignment("A-C--G", "A-CT-G", "A--T-G")
    assert empty_columns(before) == (1, 4)
    assert remove_empty_columns(before).rows == ("AC-G", "ACTG", "A-TG")
    full = _alignment("ACGT", "A-GT")
    assert remove_empty_columns(full) is full


def test_rows_move_with_their_sources() -> None:
    before = _alignment("ACGT", "AC-T", "A--T", "ACG-")
    assert move_rows(before, range(0, 2), 1).names == ("r2", "r0", "r1", "r3")
    after = move_rows(before, range(2, 4), -2)
    assert after.names == ("r2", "r3", "r0", "r1")
    assert after.rows == ("A--T", "ACG-", "ACGT", "AC-T")
    assert move_rows(before, range(0, 1), -1) is before
    assert move_rows(before, range(3, 4), 5) is before


def test_rows_can_be_removed_down_to_two() -> None:
    before = _alignment("AC-GT", "ACTGT", "AC-GT")
    after = remove_rows(before, range(1, 2))
    assert after.names == ("r0", "r2")
    assert after.rows == ("AC-GT", "AC-GT")
    assert remove_empty_columns(after).rows == ("ACGT", "ACGT")
    with pytest.raises(AlignmentEditError, match="at least 2"):
        remove_rows(before, range(0, 2))


@pytest.mark.parametrize(
    "edit",
    [
        lambda a: insert_gaps(a, range(0, 3), 0, 1),
        lambda a: insert_gaps(a, range(1, 1), 0, 1),
        lambda a: insert_gaps(a, range(0, 1), 5, 1),
        lambda a: insert_gaps(a, range(0, 1), 0, 0),
        lambda a: remove_gaps(a, range(0, 1), 3, 5),
        lambda a: remove_gaps(a, range(0, 1), 2, 2),
        lambda a: slide(a, range(-1, 1), 0, 1, 1),
        lambda a: move_rows(a, range(1, 3), 1),
        lambda a: remove_rows(a, range(2, 3)),
    ],
)
def test_out_of_range_is_refused(edit) -> None:
    with pytest.raises(AlignmentEditError):
        edit(_alignment("ACGT", "A-GT"))


def test_what_is_calculated_follows_the_edit() -> None:
    before = _alignment("ACGTA-CC", "ACGTATCC")
    assert before.consensus() == "ACGTATCC"
    assert before.residue_indices(0)[6] == 5
    after = slide(before, range(0, 1), 4, 5, 1)
    assert after.rows[0] == "ACGT-ACC"
    assert after.residue_indices(0) == (0, 1, 2, 3, -1, 4, 5, 6)
    assert after.consensus() == "ACGTAWCC"
    assert before.identity(0, 1) == 7 / 8
    assert after.identity(0, 1) == 6 / 8


def test_random_edits_never_change_a_sequence() -> None:
    rng = random.Random(5)
    for _ in range(300):
        sources = ["".join(rng.choice("ACGT") for _ in range(12)) for _ in range(4)]
        rows = []
        for letters in sources:
            row = list(letters)
            for _ in range(8):
                row.insert(rng.randrange(len(row) + 1), "-")
            rows.append("".join(row))
        alignment = _alignment(*rows)
        for _ in range(6):
            first = rng.randrange(4)
            block = range(first, rng.randint(first + 1, 4))
            start = rng.randrange(len(alignment))
            end = rng.randint(start + 1, len(alignment))
            left, right = slide_limits(alignment, block, start, end)
            shift = rng.randint(-left, 5 if right is None else right)
            slid = slide(alignment, block, start, end, shift)
            if len(slid) >= end + shift:  # nothing but gaps behind it was dropped
                back = slide(slid, block, start + shift, end + shift, -shift)
                assert (
                    back.rows == alignment.rows
                    or back.rows
                    == _alignment(
                        *(row.rstrip("-").ljust(len(back), "-") for row in alignment.rows)
                    ).rows
                )
            alignment = insert_gaps(slid, block, rng.randrange(len(slid)), rng.randint(1, 3))
            assert [row.replace("-", "") for row in alignment.rows] == sources
            assert len({len(row) for row in alignment.rows}) == 1


def test_an_edit_that_changes_a_sequence_is_caught() -> None:
    # A source that does not belong to its row: the check after every edit sees it.
    sources = (
        AlignSource("a", "ACGT", SequenceKind.DNA),
        AlignSource("b", "ACGA", SequenceKind.DNA),
    )
    wrong = MultipleAlignment(sources, ("ACGT", "ACGT"), SequenceKind.DNA)
    with pytest.raises(AlignmentEditError, match="change the sequence of b"):
        insert_gaps(wrong, range(0, 1), 0, 1)
