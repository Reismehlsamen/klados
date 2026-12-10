"""Helpers shared by the alignments of this package: the columns of a Biopython alignment,
and the convention for where a gap lies."""

from __future__ import annotations

import numpy


def columns_from_coordinates(
    coordinates: numpy.ndarray,
) -> tuple[list[int], list[int]]:
    """The columns of a Biopython alignment as two lists, the positions of the target and
    of the query in each column, ``-1`` where that sequence has a gap."""
    targets: list[int] = []
    queries: list[int] = []
    for column in range(coordinates.shape[1] - 1):
        t0, t1 = int(coordinates[0, column]), int(coordinates[0, column + 1])
        q0, q1 = int(coordinates[1, column]), int(coordinates[1, column + 1])
        if t1 - t0 and q1 - q0:
            targets.extend(range(t0, t1))
            queries.extend(range(q0, q1))
        elif t1 - t0:
            targets.extend(range(t0, t1))
            queries.extend([-1] * (t1 - t0))
        else:
            targets.extend([-1] * (q1 - q0))
            queries.extend(range(q0, q1))
    return targets, queries


def shift_gaps_left(targets: list[int], queries: list[int], target: str, query: str) -> None:
    """Move every gap as far left as it goes without changing the alignment's score.

    In a run of equal bases a gap can lie anywhere; leftmost is the convention (as in
    the normalisation of VCF files), so that the same read always reports the same
    position. A gap moves one column left while the column before it is a match of the
    same base as the last base the gap faces.
    """
    rows = (targets, queries)
    texts = (target, query)
    column = 1
    while column < len(targets):
        gapped = 0 if targets[column] < 0 else 1 if queries[column] < 0 else -1
        if gapped < 0:
            column += 1
            continue
        row, other = rows[gapped], rows[1 - gapped]
        end = column
        while end + 1 < len(targets) and row[end + 1] < 0 and other[end + 1] >= 0:
            end += 1
        start = column
        while start > 0:
            before = start - 1
            if row[before] < 0 or other[before] < 0:
                break
            base_before = texts[1 - gapped][other[before]]
            if (
                base_before != texts[gapped][row[before]]
                or base_before != texts[1 - gapped][other[end]]
            ):
                break
            row[end] = row[before]
            row[before] = -1
            start, end = before, end - 1
        column = end + 1
