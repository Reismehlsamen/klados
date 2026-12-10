"""Where everything sits in the sequence view. Plain numbers, no Qt.

The sequence is laid out in rows of blocks of ten bases. Under the strands each row has
as many lanes of feature bars as it needs, and above them as many lines of enzyme names
as its cut sites need, so rows differ in height. The layout knows the position of every
row, base, bar and enzyme name, which is what painting and mouse handling need.
"""

from __future__ import annotations

import bisect
import math
import operator
from collections.abc import Sequence
from dataclasses import dataclass
from typing import NamedTuple

from core.model import Location, Strand
from gui.map_layout import assign_lanes

BLOCK = 10
_MAX_LANES = 8
_MAX_CUT_LANES = 6


@dataclass(frozen=True, slots=True)
class Metrics:
    """Sizes in pixels, taken from the fonts in use."""

    char_width: float
    line_height: float
    bar_height: float
    gutter_width: float  # room for the position numbers left of the sequence
    strands: int = 2
    translation_lines: int = 0  # lines of protein under the strands
    bar_gap: float = 3.0
    top_padding: float = 8.0
    bottom_padding: float = 10.0
    cut_label_height: float = 0.0  # height of a line of enzyme names


@dataclass(frozen=True, slots=True)
class Bar:
    """The part of a feature that lies in one row.

    ``start == end`` marks a site between two bases. ``tip`` says where the feature's
    3' end is: 1 at the right end of this bar, -1 at the left end, 0 not in this bar.
    """

    feature_index: int
    start: int
    end: int
    lane: int
    tip: int = 0


class CutMark(NamedTuple):
    """A cut site: where the two strands are cut (positions between bases), the number of
    bases between the two cuts, and how wide its label is in pixels.

    A named tuple rather than a dataclass because there is one for every cut shown, ten
    thousand and more on a large construct, and a tuple is made several times faster.
    """

    cut_index: int
    top: int
    bottom: int
    overhang: int
    label_width: float

    @property
    def wraps(self) -> bool:
        """True if the two cuts lie on either side of the origin of a circular sequence."""
        return abs(self.top - self.bottom) != self.overhang


@dataclass(frozen=True, slots=True)
class CutLabel:
    """The name of an enzyme above the strands, starting at its top-strand cut."""

    cut_index: int
    position: int
    lane: int  # 0 is the line nearest to the strands
    width: float


def bases_per_row(available_width: float, metrics: Metrics) -> int:
    """How many bases fit in a row: whole blocks of ten, at least one block."""
    usable = available_width - metrics.gutter_width - metrics.char_width
    blocks = int(usable // (metrics.char_width * (BLOCK + 1)))
    return max(1, blocks) * BLOCK


class SequenceLayout:
    """The layout of a sequence in rows.

    ``previous``, a layout made before, lends its enzyme names to the rows whose names
    have not changed: a row whose cut marks are the very same objects, in the same
    order, at the same place in a row of the same length and with the same metrics,
    gets the same lines of names. After an edit that is every row in front of it, since
    the cut sites there are kept as they are (see ``CutSiteSearch``) and so are their
    marks (see ``cut_marks_for`` in gui/sequence_paint.py).
    """

    def __init__(
        self,
        length: int,
        features: Sequence[tuple[int, Location]],
        row_length: int,
        metrics: Metrics,
        cuts: Sequence[CutMark] = (),
        previous: SequenceLayout | None = None,
    ) -> None:
        self.length = length
        self.bases_per_row = row_length
        self.metrics = metrics
        self.row_count = max(1, math.ceil(length / row_length))
        self.cuts = tuple(cuts)
        if previous is not None and (
            previous.bases_per_row != row_length or previous.metrics != metrics
        ):
            previous = None
        self._lay_out_cuts(self.cuts, previous)

        pieces: list[list[tuple[int, int, int, int]]] = [[] for _ in range(self.row_count)]
        for feature_index, location in features:
            segments = location.on_top_strand().segments
            strand = location.strand
            for position, segment in enumerate(segments):
                if segment.length == 0:
                    row = self.row_of(segment.start)
                    pieces[row].append((feature_index, segment.start, segment.start, 0))
                    continue
                points_right = strand is Strand.FORWARD and position == len(segments) - 1
                points_left = strand is Strand.REVERSE and position == 0
                first_row = segment.start // row_length
                last_row = (segment.end - 1) // row_length
                for row in range(first_row, last_row + 1):
                    start = max(segment.start, row * row_length)
                    end = min(segment.end, (row + 1) * row_length)
                    tip = 0
                    if points_right and end == segment.end:
                        tip = 1
                    elif points_left and start == segment.start:
                        tip = -1
                    pieces[row].append((feature_index, start, end, tip))

        self._bars: list[tuple[Bar, ...]] = []
        self._tops: list[float] = []
        top = 0.0
        strands_height = (metrics.strands + metrics.translation_lines) * metrics.line_height
        for row, row_pieces in enumerate(pieces):
            if not row_pieces:  # most rows of a large construct
                self._bars.append(())
                self._tops.append(top)
                top += (
                    metrics.top_padding
                    + self._labels_height(row)
                    + strands_height
                    + metrics.bottom_padding
                )
                continue
            extents = [
                (start, end) if end > start else (start - 0.5, start + 0.5)
                for _, start, end, _ in row_pieces
            ]
            lanes = assign_lanes(extents, max_lanes=_MAX_LANES)
            self._bars.append(
                tuple(
                    Bar(feature_index, start, end, lane, tip)
                    for (feature_index, start, end, tip), lane in zip(
                        row_pieces, lanes, strict=True
                    )
                )
            )
            lane_count = max(lanes, default=-1) + 1
            bars_height = 4 + lane_count * (metrics.bar_height + metrics.bar_gap) if lanes else 0
            self._tops.append(top)
            top += (
                metrics.top_padding
                + self._labels_height(row)
                + strands_height
                + bars_height
                + metrics.bottom_padding
            )
        self.total_height = top

    def _lay_out_cuts(self, cuts: Sequence[CutMark], previous: SequenceLayout | None) -> None:
        """Which cut marks each row shows, and on which line each enzyme name goes.

        A large construct can show ten thousand cuts and more, and this runs after every
        edit, so the methods for rows and positions are written out here. Only the
        number of lines of names is needed for every row, for its height; the labels
        themselves are made when a row is asked for them (:meth:`cut_labels`).
        """
        row_count, per_row = self.row_count, self.bases_per_row
        last = row_count - 1
        marks: list[list[CutMark]] = [[] for _ in range(row_count)]
        labels: list[list[CutMark]] = [[] for _ in range(row_count)]
        row_of = self.row_of
        for cut in cuts:
            top, bottom = cut.top, cut.bottom
            if top <= bottom:
                low, high, span = top, bottom, bottom - top
            else:
                low, high, span = bottom, top, top - bottom
            if low < 0 or high // per_row > last:  # what row_of clamps; rare
                top_row, first, final = row_of(top), row_of(low), row_of(high)
            else:
                top_row, first, final = top // per_row, low // per_row, high // per_row
            labels[top_row].append(cut)
            if span != cut.overhang:  # wraps: across the origin
                bottom_row = final if top_row == first else first
                marks[top_row].append(cut)
                if bottom_row != top_row:
                    marks[bottom_row].append(cut)
            elif first == final:
                marks[first].append(cut)
            else:
                for row in range(first, final + 1):
                    marks[row].append(cut)
        self._cut_marks = [tuple(row_marks) for row_marks in marks]

        # Names never overlap; one that finds no room is left out, its cut stays marked.
        gutter, char_width = self.metrics.gutter_width, self.metrics.char_width
        line_height = self.metrics.cut_label_height
        self._label_cuts = labels
        self._label_lanes: list[tuple[int | None, ...] | None] = [None] * row_count
        self._label_heights = [0.0] * row_count
        self._cut_labels: list[tuple[CutLabel, ...] | None] = [None] * row_count
        same = operator.is_
        for row, row_cuts in enumerate(labels):
            if not row_cuts:
                self._cut_labels[row] = ()
                continue
            start = row * per_row
            row_length = max(0, min(per_row, self.length - start))
            if previous is not None and row < previous.row_count:
                before = previous._label_cuts[row]
                if (
                    len(before) == len(row_cuts)
                    and all(map(same, before, row_cuts))
                    and previous.row_length(row) == row_length
                ):
                    self._label_lanes[row] = previous._label_lanes[row]
                    self._label_heights[row] = previous._label_heights[row]
                    self._cut_labels[row] = previous._cut_labels[row]
                    continue
            lefts = []
            for cut in row_cuts:
                offset = cut.top - start
                if offset < row_length or offset == 0:  # x_of_boundary
                    lefts.append(gutter + (offset + offset // BLOCK) * char_width)
                else:
                    offset -= 1
                    lefts.append(gutter + (offset + offset // BLOCK) * char_width + char_width)
            lanes = _place_names(lefts, [cut.label_width for cut in row_cuts])
            self._label_lanes[row] = lanes
            count = max((lane for lane in lanes if lane is not None), default=-1) + 1
            self._label_heights[row] = count * line_height + (3 if count else 0)

    def _labels_height(self, row: int) -> float:
        return self._label_heights[row]

    # ------------------------------------------------------------------ rows

    def row_of(self, position: int) -> int:
        """The row a base lies in; the position after the last base counts as the last row."""
        return min(max(position, 0) // self.bases_per_row, self.row_count - 1)

    def row_start(self, row: int) -> int:
        return row * self.bases_per_row

    def row_length(self, row: int) -> int:
        return max(0, min(self.bases_per_row, self.length - self.row_start(row)))

    def row_top(self, row: int) -> float:
        return self._tops[row]

    def row_height(self, row: int) -> float:
        following = self._tops[row + 1] if row + 1 < self.row_count else self.total_height
        return following - self._tops[row]

    def row_at(self, y: float) -> int:
        """The row at a vertical position, clamped to the first and last row."""
        return min(max(bisect.bisect_right(self._tops, y) - 1, 0), self.row_count - 1)

    def bars(self, row: int) -> tuple[Bar, ...]:
        return self._bars[row]

    # ------------------------------------------------------------------ geometry

    def x_of(self, offset: int) -> float:
        """Left edge of the base ``offset`` bases into a row."""
        return self.metrics.gutter_width + (offset + offset // BLOCK) * self.metrics.char_width

    def strands_top(self, row: int) -> float:
        return self._tops[row] + self.metrics.top_padding + self._labels_height(row)

    def strands_bottom(self, row: int) -> float:
        return self.strands_top(row) + self.metrics.strands * self.metrics.line_height

    def translation_top(self, row: int, line: int) -> float:
        """Top of one of the lines of protein under the strands."""
        return self.strands_bottom(row) + line * self.metrics.line_height

    def bars_top(self, row: int) -> float:
        return self.translation_top(row, self.metrics.translation_lines) + 4

    def x_of_boundary(self, row: int, offset: int) -> float:
        """Where the gap in front of the base ``offset`` bases into a row is drawn."""
        if offset < self.row_length(row) or offset == 0:
            return self.x_of(offset)
        return self.x_of(offset - 1) + self.metrics.char_width

    def bar_rect(self, row: int, bar: Bar) -> tuple[float, float, float, float]:
        """``(left, top, right, bottom)`` of a bar."""
        metrics = self.metrics
        offset = bar.start - self.row_start(row)
        if bar.end > bar.start:
            left = self.x_of(offset)
            right = self.x_of(bar.end - 1 - self.row_start(row)) + metrics.char_width
        else:
            # A site between two bases: a thin marker on the boundary.
            boundary = self.x_of_boundary(row, offset)
            left, right = boundary - 1.5, boundary + 1.5
        top = self.bars_top(row) + bar.lane * (metrics.bar_height + metrics.bar_gap)
        return left, top, right, top + metrics.bar_height

    def x_of_position(self, row: int, position: int) -> float:
        """Where a position between bases is drawn, clamped to the ends of a row."""
        offset = min(max(position - self.row_start(row), 0), self.row_length(row))
        return self.x_of_boundary(row, offset)

    # ------------------------------------------------------------------ cut sites

    def cut_marks(self, row: int) -> tuple[CutMark, ...]:
        """The cut sites with a cut, or the stretch between two cuts, in a row."""
        return self._cut_marks[row]

    def cut_labels(self, row: int) -> tuple[CutLabel, ...]:
        labels = self._cut_labels[row]
        if labels is None:
            lanes = self._label_lanes[row]
            assert lanes is not None
            labels = self._cut_labels[row] = tuple(
                CutLabel(cut.cut_index, cut.top, lane, cut.label_width)
                for cut, lane in zip(self._label_cuts[row], lanes, strict=True)
                if lane is not None
            )
        return labels

    def cut_label_rect(self, row: int, label: CutLabel) -> tuple[float, float, float, float]:
        """``(left, top, right, bottom)`` of an enzyme name."""
        left = self.x_of_boundary(row, label.position - self.row_start(row))
        bottom = self.strands_top(row) - 3 - label.lane * self.metrics.cut_label_height
        return left, bottom - self.metrics.cut_label_height, left + label.width, bottom

    def cut_label_at(self, x: float, y: float) -> int | None:
        """The cut site whose enzyme name is at a point, or ``None``."""
        row = self.row_at(y)
        for label in self.cut_labels(row):
            left, top, right, bottom = self.cut_label_rect(row, label)
            if left <= x <= right and top <= y <= bottom:
                return label.cut_index
        return None

    # ------------------------------------------------------------------ hit testing

    def bar_at(self, x: float, y: float) -> Bar | None:
        row = self.row_at(y)
        for bar in self._bars[row]:
            left, top, right, bottom = self.bar_rect(row, bar)
            if left - 1 <= x <= right + 1 and top <= y <= bottom:
                return bar
        return None

    def base_at(self, x: float, y: float) -> int | None:
        """The base under a point on one of the strands, or ``None``."""
        row = self.row_at(y)
        if not self.strands_top(row) <= y <= self.strands_bottom(row):
            return None
        row_length = self.row_length(row)
        if row_length == 0 or x < self.metrics.gutter_width:
            return None
        if x > self.x_of(row_length - 1) + self.metrics.char_width:
            return None
        return self.nearest_base(x, y)

    def boundary_at(self, x: float, y: float) -> int | None:
        """The position between bases closest to a point on the strands, or ``None``.

        Positions run from 0 (in front of the first base) to the length of the sequence.
        """
        row = self.row_at(y)
        if not self.strands_top(row) <= y <= self.strands_bottom(row):
            return None
        row_length = self.row_length(row)
        slack = self.metrics.char_width / 2
        if x < self.metrics.gutter_width - slack:
            return None
        if row_length and x > self.x_of(row_length - 1) + self.metrics.char_width + slack:
            return None
        return self.nearest_boundary(x, y)

    def nearest_boundary(self, x: float, y: float) -> int:
        """The position between bases closest to a point; used while dragging."""
        row = self.row_at(y)
        column = max((x - self.metrics.gutter_width) / self.metrics.char_width, 0.0)
        block = int(column // (BLOCK + 1))
        within = min(column - block * (BLOCK + 1), float(BLOCK))
        offset = min(block * BLOCK + math.floor(within + 0.5), self.row_length(row))
        return self.row_start(row) + offset

    def nearest_base(self, x: float, y: float) -> int:
        """The base closest to a point; used while dragging a selection."""
        row = self.row_at(y)
        row_length = self.row_length(row)
        if row_length == 0:
            return max(self.length - 1, 0)
        column = max((x - self.metrics.gutter_width) / self.metrics.char_width, 0.0)
        block = int(column // (BLOCK + 1))
        within = min(int(column - block * (BLOCK + 1)), BLOCK - 1)
        offset = min(block * BLOCK + within, row_length - 1)
        return self.row_start(row) + offset


def _place_names(lefts: list[float], widths: list[float]) -> tuple[int | None, ...]:
    """The line of each enzyme name of a row, or ``None`` where none has room.

    The same as ``place_in_rows`` with the left edges as priorities and a gap of 6 px,
    for names: they are placed from left to right, so every name already on a line
    begins left of the one being placed, and that one fits on a line exactly if it
    begins at least the gap after the right end of all names there. That needs only the
    rightmost end of each line instead of every name on it.
    """
    gap = 6.0
    ends = [-math.inf] * _MAX_CUT_LANES
    lanes: list[int | None] = [None] * len(lefts)
    for index in sorted(range(len(lefts)), key=lefts.__getitem__):
        left = lefts[index]
        for lane, end in enumerate(ends):
            if left >= end + gap:
                ends[lane] = max(end, left + widths[index])
                lanes[index] = lane
                break
    return tuple(lanes)


def paginate(layout: SequenceLayout, page_height: float) -> list[range]:
    """Split the rows into pages of at most ``page_height``, for printing.

    A row is never split. A row taller than a page gets a page of its own and is cut off
    at its bottom. There is always at least one page, also for an empty sequence.
    """
    pages: list[range] = []
    first = 0
    used = 0.0
    for row in range(layout.row_count):
        height = layout.row_height(row)
        if row > first and used + height > page_height:
            pages.append(range(first, row))
            first, used = row, 0.0
        used += height
    pages.append(range(first, layout.row_count))
    return pages
