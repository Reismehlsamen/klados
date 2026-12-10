"""Editing a multiple alignment by hand: where the gaps are, never the residues.

Every function takes an alignment and gives a new one (the model is never changed), so
that undo is keeping the old one. What holds after every edit:

- Each row without its gaps is the sequence of its source, letter for letter. An edit that
  would lose or move a residue past another is refused (:class:`AlignmentEditError`), so a
  click on a residue still finds the right base of the record.
- All rows are equally long: shorter ones are filled with gaps at the end, and columns at
  the end that hold nothing but gaps are dropped.

A block is a range of rows and a range of columns, both half-open. What can be done:

- **Insert gaps**: columns of gaps in some rows before a column; what stands to the right
  in those rows moves on.
- **Remove gaps**: the block must be gaps only; what stands to the right in its rows moves
  up.
- **Slide**: the block moves over gaps beside it and leaves the same number behind; nothing
  else moves. :func:`slide_limits` says how far. To the right there is always room behind
  the last column.
- **Empty columns** (gaps in every row, as after removing a row) can be dropped.
- **Rows** can be moved and removed; at least ``MIN_SEQUENCES`` remain.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import replace

from core.align.multiple import MIN_SEQUENCES, MultipleAlignment


class AlignmentEditError(ValueError):
    """The edit would change more than where the gaps are, or is out of range."""


def _edited(
    alignment: MultipleAlignment, rows: Sequence[str], order: Sequence[int] | None = None
) -> MultipleAlignment:
    """The alignment with these rows; ``order`` names the old row of each new one."""
    sources = alignment.sources
    if order is not None:
        sources = tuple(sources[index] for index in order)
    width = max(len(row.rstrip("-")) for row in rows)
    rows = tuple(row.rstrip("-").ljust(width, "-") for row in rows)
    for row, source in zip(rows, sources, strict=True):
        if row.replace("-", "") != source.sequence:
            raise AlignmentEditError(f"the edit would change the sequence of {source.name}")
    return replace(alignment, sources=sources, rows=rows, _cache={})


def _check_rows(alignment: MultipleAlignment, rows: range) -> None:
    if not rows or rows.start < 0 or rows.stop > len(alignment.rows) or rows.step != 1:
        raise AlignmentEditError("there are no such rows in the alignment")


def _check_block(alignment: MultipleAlignment, rows: range, start: int, end: int) -> None:
    _check_rows(alignment, rows)
    if not 0 <= start < end <= len(alignment):
        raise AlignmentEditError("there are no such columns in the alignment")


def insert_gaps(
    alignment: MultipleAlignment, rows: range, column: int, count: int
) -> MultipleAlignment:
    """``count`` gaps before ``column`` in these rows.

    Raises:
        AlignmentEditError: for rows, a column or a count out of range.
    """
    _check_rows(alignment, rows)
    if not 0 <= column <= len(alignment) or count < 1:
        raise AlignmentEditError("there are no such columns in the alignment")
    return _edited(
        alignment,
        [
            row[:column] + "-" * count + row[column:] if index in rows else row
            for index, row in enumerate(alignment.rows)
        ],
    )


def remove_gaps(
    alignment: MultipleAlignment, rows: range, start: int, end: int
) -> MultipleAlignment:
    """Without the gaps of this block.

    Raises:
        AlignmentEditError: if the block holds a residue or is out of range.
    """
    _check_block(alignment, rows, start, end)
    if any(alignment.rows[index][start:end].strip("-") for index in rows):
        raise AlignmentEditError("only gaps can be removed; the selection holds residues")
    return _edited(
        alignment,
        [
            row[:start] + row[end:] if index in rows else row
            for index, row in enumerate(alignment.rows)
        ],
    )


def slide_limits(
    alignment: MultipleAlignment, rows: range, start: int, end: int
) -> tuple[int, int | None]:
    """How many columns the block can slide to the left and to the right; ``None`` if
    there is nothing but gaps to its right, so that it can slide on forever.

    Raises:
        AlignmentEditError: for a block out of range.
    """
    _check_block(alignment, rows, start, end)
    left = min(
        len(before) - len(before.rstrip("-"))
        for before in (alignment.rows[index][:start] for index in rows)
    )
    room = [
        len(after) - len(after.lstrip("-"))
        for after in (alignment.rows[index][end:] for index in rows)
        if after.strip("-")
    ]
    return left, min(room) if room else None


def slide(
    alignment: MultipleAlignment, rows: range, start: int, end: int, shift: int
) -> MultipleAlignment:
    """The block moved ``shift`` columns to the right (to the left, if negative).

    Raises:
        AlignmentEditError: if residues are in the way, or for a block out of range.
    """
    left, right = slide_limits(alignment, rows, start, end)
    if -shift > left or (right is not None and shift > right):
        raise AlignmentEditError("the selection can only slide over gaps")
    if not shift:
        return alignment
    changed = list(alignment.rows)
    for index in rows:
        row = changed[index].ljust(end + max(shift, 0), "-")
        before, block, after = row[:start], row[start:end], row[end:]
        if shift > 0:
            changed[index] = before + "-" * shift + block + after[shift:]
        else:
            changed[index] = before[:shift] + block + "-" * -shift + after
    return _edited(alignment, changed)


def empty_columns(alignment: MultipleAlignment) -> tuple[int, ...]:
    """The columns that hold a gap in every row."""
    return tuple(
        index
        for index, column in enumerate(zip(*alignment.rows, strict=True))
        if all(letter == "-" for letter in column)
    )


def remove_empty_columns(alignment: MultipleAlignment) -> MultipleAlignment:
    empty = set(empty_columns(alignment))
    if not empty:
        return alignment
    return _edited(
        alignment,
        [
            "".join(letter for index, letter in enumerate(row) if index not in empty)
            for row in alignment.rows
        ],
    )


def move_rows(alignment: MultipleAlignment, rows: range, shift: int) -> MultipleAlignment:
    """These rows ``shift`` places further down (up, if negative), as far as there are any.

    Raises:
        AlignmentEditError: for rows out of range.
    """
    _check_rows(alignment, rows)
    shift = max(-rows.start, min(shift, len(alignment.rows) - rows.stop))
    if not shift:
        return alignment
    order = [index for index in range(len(alignment.rows)) if index not in rows]
    order[rows.start + shift : rows.start + shift] = list(rows)
    return _edited(alignment, [alignment.rows[index] for index in order], order)


def remove_rows(alignment: MultipleAlignment, rows: range) -> MultipleAlignment:
    """Without these rows; columns that are empty then stay (``remove_empty_columns``).

    Raises:
        AlignmentEditError: for rows out of range, or if too few would remain.
    """
    _check_rows(alignment, rows)
    order = [index for index in range(len(alignment.rows)) if index not in rows]
    if len(order) < MIN_SEQUENCES:
        raise AlignmentEditError(f"at least {MIN_SEQUENCES} sequences must remain")
    return _edited(alignment, [alignment.rows[index] for index in order], order)
