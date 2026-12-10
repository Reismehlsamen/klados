"""Every edit leaves a step in the history of the construct (core/model/edit.py,
core/model/history.py), and small edits at one place become one step.

Expected positions are worked out by hand from the short sequences below.
"""

from __future__ import annotations

import dataclasses
import itertools
from datetime import UTC, datetime, timedelta

import pytest

from core.model import (
    OPERATION_IMPORT,
    Feature,
    HistoryEntry,
    Location,
    Qualifier,
    Segment,
    SequenceChange,
    SequenceRecord,
    Topology,
    add_feature,
    delete_bases,
    delete_location,
    insert_bases,
    merge_last_step,
    remove_feature,
    replace_bases,
    replace_feature,
)
from core.model.history import (
    MERGE_WINDOW,
    OPERATION_ADD_FEATURE,
    OPERATION_DELETE,
    OPERATION_EDIT_FEATURE,
    OPERATION_INSERT,
    OPERATION_REMOVE_FEATURE,
    OPERATION_REPLACE,
    base_edit_entry,
    merge_steps,
)

IMPORT = HistoryEntry(OPERATION_IMPORT, "Imported from test.gb (GenBank)", ("test.gb",))


def _cds(start: int, end: int, name: str = "geneA") -> Feature:
    return Feature("CDS", Location((Segment(start, end),)), (Qualifier("gene", name),))


@pytest.fixture
def record() -> SequenceRecord:
    # 40 bases: ten times ACGT. geneA is 11..20, geneB 31..34 (1-based).
    return SequenceRecord(
        "pTest",
        "ACGT" * 10,
        Topology.CIRCULAR,
        features=(_cds(10, 20), _cds(30, 34, "geneB")),
        history=(IMPORT,),
    )


# --------------------------------------------------------------------------- one step


def test_each_edit_of_bases_adds_one_step(record: SequenceRecord) -> None:
    inserted = insert_bases(record, 5, "GGG")
    assert inserted.history[:-1] == record.history
    step = inserted.history[-1]
    assert step.operation == OPERATION_INSERT
    assert step.change == SequenceChange(5, 5, 3)
    assert step.summary == "Inserted 3 bp at 5^6"
    assert step.timestamp is not None and step.timestamp.tzinfo is not None

    deleted = delete_bases(record, 0, 4)
    assert deleted.history[-1].operation == OPERATION_DELETE
    assert deleted.history[-1].change == SequenceChange(0, 4, 0)
    assert deleted.history[-1].summary == "Deleted 4 bp at 1..4"

    one = delete_bases(record, 7, 8)
    assert one.history[-1].summary == "Deleted 1 bp at 8"

    replaced = replace_bases(record, 2, 4, "TTTTT")
    assert replaced.history[-1].operation == OPERATION_REPLACE
    assert replaced.history[-1].change == SequenceChange(2, 4, 5)
    assert replaced.history[-1].summary == "Replaced 2 bp at 3..4 by 5 bp"
    # The record the edit started from is untouched.
    assert record.history == (IMPORT,)


def test_an_edit_that_changes_nothing_adds_no_step(record: SequenceRecord) -> None:
    assert insert_bases(record, 3, "") is record
    assert delete_bases(record, 3, 3) is record


def test_the_step_names_features_the_edit_removed(record: SequenceRecord) -> None:
    edited = delete_bases(record, 28, 36)
    assert edited.history[-1].summary == "Deleted 8 bp at 29..36; removed feature geneB"
    both = delete_bases(record, 5, 36)
    assert both.history[-1].summary.endswith("; removed features geneA, geneB")


def test_a_deletion_of_several_parts_is_one_step(record: SequenceRecord) -> None:
    location = Location((Segment(30, 40), Segment(0, 2)))  # across the origin
    edited = delete_location(record, location)
    assert len(edited) == 28
    assert len(edited.history) == 2
    step = edited.history[-1]
    assert step.operation == OPERATION_DELETE and step.change is None
    # In the order of the selection, 5' to 3' across the origin.
    assert step.summary == "Deleted 12 bp at join(31..40,1..2); removed feature geneB"
    # A single part is an ordinary deletion with its change.
    single = delete_location(record, Location((Segment(0, 2),)))
    assert single.history[-1].change == SequenceChange(0, 2, 0)


def test_each_edit_of_features_adds_one_step(record: SequenceRecord) -> None:
    added = add_feature(record, Feature("promoter", Location((Segment(0, 8),))))
    assert added.history[-1].operation == OPERATION_ADD_FEATURE
    assert added.history[-1].summary == "Added feature promoter (promoter, 1..8)"

    changed_feature = dataclasses.replace(
        record.features[0],
        location=Location((Segment(10, 22),)),
        qualifiers=(Qualifier("gene", "geneA"), Qualifier("note", "longer")),
    )
    changed = replace_feature(record, 0, changed_feature)
    assert changed.history[-1].operation == OPERATION_EDIT_FEATURE
    assert changed.history[-1].summary == (
        "Changed feature geneA (CDS, 11..20): location 11..20 -> 11..22; qualifier note"
    )
    assert replace_feature(record, 0, record.features[0]) is record

    removed = remove_feature(record, 1)
    assert removed.history[-1].operation == OPERATION_REMOVE_FEATURE
    assert removed.history[-1].summary == "Removed feature geneB (CDS, 31..34)"


# --------------------------------------------------------------------------- merging


def test_typing_on_becomes_one_step(record: SequenceRecord) -> None:
    edited = record
    for offset, base in enumerate("GATTACA"):
        edited = merge_last_step(edited, insert_bases(edited, 5 + offset, base))
    assert edited.sequence == "ACGTA" + "GATTACA" + "CGT" + "ACGT" * 8
    assert edited.history == (IMPORT, edited.history[-1])
    assert edited.history[-1].change == SequenceChange(5, 5, 7)
    assert edited.history[-1].summary == "Inserted 7 bp at 5^6"


def test_deleting_backwards_and_forwards_becomes_one_step(record: SequenceRecord) -> None:
    edited = record
    for position in (9, 8, 7):  # backspace three times from position 10
        edited = merge_last_step(edited, delete_bases(edited, position, position + 1))
    for _ in range(2):  # then delete twice forwards at the cursor
        edited = merge_last_step(edited, delete_bases(edited, 7, 8))
    assert edited.sequence == record.sequence[:7] + record.sequence[12:]
    assert len(edited.history) == 2
    assert edited.history[-1].change == SequenceChange(7, 12, 0)
    assert edited.history[-1].summary == "Deleted 5 bp at 8..12"


def test_correcting_what_was_just_typed_stays_one_step(record: SequenceRecord) -> None:
    typed = merge_last_step(record, insert_bases(record, 4, "GGGG"))
    corrected = merge_last_step(typed, replace_bases(typed, 5, 6, "T"))
    assert corrected.sequence == "ACGT" + "GTGG" + "ACGT" * 9
    assert corrected.history[-1].change == SequenceChange(4, 4, 4)
    # Deleting past the typed bases turns the insertion into a replacement.
    further = merge_last_step(corrected, delete_bases(corrected, 6, 10))
    assert further.sequence == "ACGT" + "GT" + "GT" + "ACGT" * 8
    assert further.history[-1].change == SequenceChange(4, 6, 2)
    assert further.history[-1].operation == OPERATION_REPLACE


def test_edits_that_cancel_out_leave_no_step(record: SequenceRecord) -> None:
    typed = merge_last_step(record, insert_bases(record, 4, "GG"))
    undone = merge_last_step(typed, delete_bases(typed, 4, 6), record)
    assert undone.sequence == record.sequence
    assert undone.history == record.history
    # Without the record from before, nobody can say the features are as they were.
    kept = merge_last_step(typed, delete_bases(typed, 4, 6))
    assert [step.operation for step in kept.history[1:]] == ["insert", "delete"]


def test_edits_that_cancel_out_but_changed_a_feature_stay(record: SequenceRecord) -> None:
    # Typing into a CDS removes its /translation; deleting the bases does not restore it.
    cds = Feature(
        "CDS",
        Location((Segment(0, 12),)),
        (Qualifier("gene", "geneT"), Qualifier("translation", "TYV")),
    )
    start = dataclasses.replace(record, features=(cds,))
    typed = merge_last_step(start, insert_bases(start, 6, "GGG"), start)
    undone = merge_last_step(typed, delete_bases(typed, 6, 9), start)
    assert undone.sequence == start.sequence
    assert undone.features != start.features
    assert [step.operation for step in undone.history[1:]] == ["insert", "delete"]


def test_insertions_at_the_ends_name_valid_positions(record: SequenceRecord) -> None:
    # On a circle both ends are the gap between the last and the first base.
    assert insert_bases(record, 0, "G").history[-1].summary == "Inserted 1 bp at 40^1"
    assert insert_bases(record, 40, "G").history[-1].summary == "Inserted 1 bp at 40^1"
    assert insert_bases(record, 10, "G").history[-1].summary == "Inserted 1 bp at 10^11"
    linear = dataclasses.replace(record, topology=Topology.LINEAR)
    assert insert_bases(linear, 0, "GG").history[-1].summary == "Inserted 2 bp before 1"
    assert insert_bases(linear, 40, "GG").history[-1].summary == "Inserted 2 bp after 40"
    # The change itself stays 0-based and half-open.
    assert insert_bases(linear, 40, "GG").history[-1].change == SequenceChange(40, 40, 2)


def test_a_merged_insertion_at_the_end_names_the_old_length(record: SequenceRecord) -> None:
    linear = dataclasses.replace(record, topology=Topology.LINEAR)
    typed = merge_last_step(linear, insert_bases(linear, 40, "G"))
    more = merge_last_step(typed, insert_bases(typed, 41, "T"))
    assert more.history[-1].summary == "Inserted 2 bp after 40"


def test_an_edit_elsewhere_is_a_step_of_its_own(record: SequenceRecord) -> None:
    first = merge_last_step(record, insert_bases(record, 4, "GG"))
    second = merge_last_step(first, insert_bases(first, 30, "T"))
    assert [e.change for e in second.history[1:]] == [
        SequenceChange(4, 4, 2),
        SequenceChange(30, 30, 1),
    ]


def test_features_and_removals_are_never_merged(record: SequenceRecord) -> None:
    typed = merge_last_step(record, insert_bases(record, 4, "GG"))
    annotated = merge_last_step(typed, add_feature(typed, _cds(0, 4, "geneC")))
    assert len(annotated.history) == 3
    again = merge_last_step(annotated, add_feature(annotated, _cds(0, 4, "geneD")))
    assert len(again.history) == 4
    # A deletion that removed a feature stays visible as a step of its own.
    cut = merge_last_step(record, delete_bases(record, 30, 34))
    more = merge_last_step(cut, delete_bases(cut, 29, 30))
    assert len(more.history) == 3


def test_merge_last_step_only_joins_a_single_new_step(record: SequenceRecord) -> None:
    typed = insert_bases(record, 4, "GG")
    twice = insert_bases(insert_bases(typed, 6, "A"), 7, "A")
    assert merge_last_step(typed, twice) is twice  # two steps behind, not one
    assert merge_last_step(record, record) is record


def test_a_step_long_after_the_last_is_not_merged() -> None:
    first = base_edit_entry(SequenceChange(4, 4, 2))
    assert first.timestamp is not None
    soon = dataclasses.replace(
        base_edit_entry(SequenceChange(6, 6, 1)), timestamp=first.timestamp + MERGE_WINDOW
    )
    merged = merge_steps(first, soon)
    assert merged is not None and merged[0].change == SequenceChange(4, 4, 3)
    assert merged[0].timestamp == soon.timestamp
    late = dataclasses.replace(soon, timestamp=soon.timestamp + timedelta(seconds=1))
    assert merge_steps(first, late) is None
    # A step from before cannot join one that came later.
    earlier = dataclasses.replace(soon, timestamp=datetime(2020, 1, 1, tzinfo=UTC))
    assert merge_steps(first, earlier) is None


@pytest.mark.parametrize(
    ("first", "second", "expected"),
    [
        # (start, end, inserted) of the first and the second change, and the result
        ((5, 5, 3), (8, 8, 2), (5, 5, 5)),  # typing on
        ((5, 5, 3), (5, 5, 1), (5, 5, 4)),  # typing in front of it
        ((5, 5, 3), (6, 7, 0), (5, 5, 2)),  # deleting one of the new bases
        ((5, 6, 0), (4, 5, 0), (4, 6, 0)),  # backspace
        ((5, 6, 0), (5, 6, 0), (5, 7, 0)),  # delete forwards
        ((5, 7, 1), (4, 7, 0), (4, 8, 0)),  # deleting across the new base and on
        ((5, 5, 3), (9, 9, 1), None),  # one base apart
        ((5, 6, 0), (3, 4, 0), None),
    ],
)
def test_how_changes_combine(first, second, expected) -> None:
    combined = SequenceChange(*first).then(SequenceChange(*second))
    assert combined == (SequenceChange(*expected) if expected else None)


def test_a_change_combines_like_the_edits_themselves() -> None:
    """Two edits in a row and the one combined change give the same sequence."""
    sequence = "ACGTACGTACGTACGTACGT"
    edits = [(5, 5, "GGG"), (6, 9, "T"), (3, 6, ""), (3, 3, "CC"), (2, 5, "AAAA")]
    for (s1, e1, b1), (s2, e2, b2) in itertools.pairwise(edits):
        middle = sequence[:s1] + b1 + sequence[e1:]
        after = middle[:s2] + b2 + middle[e2:]
        combined = SequenceChange(s1, e1, len(b1)).then(SequenceChange(s2, e2, len(b2)))
        assert combined is not None
        new = after[combined.start : combined.start + combined.inserted]
        assert sequence[: combined.start] + new + sequence[combined.end :] == after
