"""Where a pairwise alignment is drawn: columns, rows, numbers, the overview strip.

No Qt here; ``gui/pairwise_view.py`` paints from it, and the tests check it directly.

**Columns.** Every column of the alignment is one column of the drawing, gaps included:
unlike the sequencing alignment (``gui/alignment_layout.py``) there is no reference the
columns are counted on, both sequences are equal. A local alignment shows only the
columns it has.

**Rows.** From the top: the numbers of the first sequence, its letters, the match line
(``*`` identical, ``:`` similar), the letters of the second sequence, its numbers, and the
consensus. The numbers are the positions in each sequence as it came (1-based), every
tenth residue; after a rotation or on the other strand (``AlignSource.oriented``) they
are those of the original, so they may run backwards or jump at its origin.

**Overview.** A strip as wide as the view shows the whole alignment: each pixel stands for
the columns under it and takes the most serious kind among them (gap, then mismatch, then
similar), so that a single difference in 10 kb stays visible.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

from core.align import ColumnKind, PairwiseAlignment

ROWS = ("first_numbers", "first", "match", "second", "second_numbers", "consensus")
TICK = 10
# Most serious first; the overview shows the first kind found under a pixel.
_SEVERITY = (
    ColumnKind.GAP_IN_FIRST,
    ColumnKind.GAP_IN_SECOND,
    ColumnKind.MISMATCH,
    ColumnKind.SIMILAR,
)


@dataclass(frozen=True, slots=True)
class PairMetrics:
    base_width: float
    line_height: float
    gutter: float = 120.0  # room for the names on the left
    overview_height: float = 16.0
    gap: float = 6.0


class PairwiseLayout:
    def __init__(
        self,
        alignment: PairwiseAlignment,
        metrics: PairMetrics,
        first_number: Callable[[int], int] | None = None,
        second_number: Callable[[int], int] | None = None,
    ) -> None:
        """``first_number`` and ``second_number`` turn a position in the aligned letters
        into the position to show (0-based); by default the same."""
        self.alignment = alignment
        self.metrics = metrics
        self._numbers = {
            "first": first_number or (lambda index: index),
            "second": second_number or (lambda index: index),
        }
        self.column_count = len(alignment)

    # ------------------------------------------------------------------ columns

    def x(self, column: int) -> float:
        """The left edge of a column, counted from the left of the letters (after the
        gutter)."""
        return column * self.metrics.base_width

    def column_at_x(self, x: float) -> int:
        return int(x // self.metrics.base_width)

    @property
    def width(self) -> float:
        return self.column_count * self.metrics.base_width

    def ticks(self, which: str, first: int, last: int) -> list[tuple[int, int]]:
        """``(column, number)`` of the residues of ``which`` ("first" or "second") in
        columns ``first`` to ``last`` whose shown position (1-based) is a multiple of 10."""
        columns = (
            self.alignment.first_columns if which == "first" else self.alignment.second_columns
        )
        number = self._numbers[which]
        found = []
        for column in range(max(first, 0), min(last, self.column_count - 1) + 1):
            index = columns[column]
            if index >= 0:
                shown = number(index) + 1
                if shown % TICK == 0:
                    found.append((column, shown))
        return found

    def number_at(self, which: str, column: int) -> int | None:
        """The shown position (1-based) of the residue of ``which`` in a column; ``None``
        in a gap."""
        columns = (
            self.alignment.first_columns if which == "first" else self.alignment.second_columns
        )
        if not 0 <= column < self.column_count or columns[column] < 0:
            return None
        return self._numbers[which](columns[column]) + 1

    # ------------------------------------------------------------------ rows

    def row_top(self, row: str) -> float:
        m = self.metrics
        heights = {
            "first_numbers": m.line_height,
            "first": m.line_height * 1.3,
            "match": m.line_height,
            "second": m.line_height * 1.3,
            "second_numbers": m.line_height + m.gap,
            "consensus": m.line_height * 1.3,
        }
        top = m.overview_height + m.gap
        for name in ROWS:
            if name == row:
                return top
            top += heights[name]
        return top

    def row_height(self, row: str) -> float:
        following = ROWS.index(row) + 1
        bottom = self.row_top(ROWS[following]) if following < len(ROWS) else self.height
        return bottom - self.row_top(row)

    @property
    def height(self) -> float:
        return self.row_top("consensus") + self.metrics.line_height * 1.3 + self.metrics.gap

    def row_at_y(self, y: float) -> str | None:
        for row in reversed(ROWS):
            top = self.row_top(row)
            if top <= y < top + self.row_height(row):
                return row
        return None

    # ------------------------------------------------------------------ overview

    def overview(self, pixels: int) -> list[ColumnKind | None]:
        """Per pixel of a strip ``pixels`` wide: the most serious kind of column under it,
        ``None`` where all columns are identical."""
        if pixels <= 0 or not self.column_count:
            return []
        kinds = self.alignment.kinds
        result: list[ColumnKind | None] = []
        for pixel in range(pixels):
            start = pixel * self.column_count // pixels
            end = max((pixel + 1) * self.column_count // pixels, start + 1)
            present = set(kinds[start:end])
            result.append(next((kind for kind in _SEVERITY if kind in present), None))
        return result

    def overview_column(self, x: float, pixels: int) -> int:
        """The column a click on the overview strip at ``x`` (of ``pixels``) goes to."""
        if pixels <= 0:
            return 0
        column = int(x / pixels * self.column_count)
        return max(0, min(column, self.column_count - 1))
