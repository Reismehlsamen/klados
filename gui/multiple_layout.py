"""Where a multiple alignment is drawn: a ruler, one row per sequence, the consensus and
the conservation line.

No Qt here; ``gui/multiple_view.py`` paints from it, and the tests check it directly.
Every column of the alignment is one column of the drawing. The ruler counts columns of
the alignment (every tenth); where a residue lies in its own sequence the tooltip says,
since each sequence has its own numbering. The names stand in a gutter on the left that
does not scroll sideways.
"""

from __future__ import annotations

from dataclasses import dataclass

TICK = 10


@dataclass(frozen=True, slots=True)
class Block:
    """Sequences and columns that are selected together, half-open; never empty."""

    first_row: int
    last_row: int
    start: int
    end: int

    @classmethod
    def spanning(cls, one: tuple[int, int], other: tuple[int, int]) -> Block:
        """The block with these two (sequence, column) as opposite corners."""
        rows = sorted((one[0], other[0]))
        columns = sorted((one[1], other[1]))
        return cls(rows[0], rows[1] + 1, columns[0], columns[1] + 1)

    @property
    def rows(self) -> range:
        return range(self.first_row, self.last_row)

    @property
    def width(self) -> int:
        return self.end - self.start

    def contains(self, row: int, column: int) -> bool:
        return self.first_row <= row < self.last_row and self.start <= column < self.end

    def moved(self, rows: int = 0, columns: int = 0) -> Block:
        return Block(
            self.first_row + rows, self.last_row + rows, self.start + columns, self.end + columns
        )

    def within(self, row_count: int, column_count: int) -> Block | None:
        """What of it lies in an alignment of this size."""
        block = Block(
            max(self.first_row, 0),
            min(self.last_row, row_count),
            max(self.start, 0),
            min(self.end, column_count),
        )
        empty = block.first_row >= block.last_row or block.start >= block.end
        return None if empty else block


@dataclass(frozen=True, slots=True)
class MultipleMetrics:
    base_width: float
    line_height: float
    gutter: float = 140.0
    gap: float = 6.0


class MultipleLayout:
    def __init__(self, columns: int, sequences: int, metrics: MultipleMetrics) -> None:
        self.column_count = columns
        self.sequence_count = sequences
        self.metrics = metrics

    # ------------------------------------------------------------------ columns

    def x(self, column: int) -> float:
        """The left edge of a column, from the left of the letters (after the gutter)."""
        return column * self.metrics.base_width

    def column_at_x(self, x: float) -> int:
        return int(x // self.metrics.base_width)

    @property
    def width(self) -> float:
        return self.column_count * self.metrics.base_width

    def ticks(self, first: int, last: int) -> list[int]:
        """The columns from ``first`` to ``last`` whose number (1-based) the ruler shows."""
        first = max(first, 0)
        last = min(last, self.column_count - 1)
        start = (first // TICK) * TICK + TICK - 1
        return [column for column in range(start, last + 1, TICK) if column >= first]

    # ------------------------------------------------------------------ rows

    @property
    def row_height(self) -> float:
        return self.metrics.line_height * 1.3

    @property
    def ruler_height(self) -> float:
        return self.metrics.line_height * 1.2

    def sequence_top(self, row: int) -> float:
        return self.ruler_height + row * self.row_height

    @property
    def consensus_top(self) -> float:
        return self.sequence_top(self.sequence_count) + self.metrics.gap

    @property
    def conservation_top(self) -> float:
        return self.consensus_top + self.row_height

    @property
    def height(self) -> float:
        return self.conservation_top + self.row_height + self.metrics.gap

    def row_at_y(self, y: float) -> int | None:
        """The sequence at a height; ``-1`` for the consensus and conservation, ``None``
        for the ruler and the space around."""
        if self.ruler_height <= y < self.sequence_top(self.sequence_count):
            return int((y - self.ruler_height) // self.row_height)
        if self.consensus_top <= y < self.conservation_top + self.row_height:
            return -1
        return None

    def rows_between(self, top: float, bottom: float) -> range:
        """The sequences that show between two heights."""
        first = max(0, int((top - self.ruler_height) // self.row_height))
        last = min(self.sequence_count, int((bottom - self.ruler_height) // self.row_height) + 1)
        return range(first, max(first, last))
