"""Where the reads of the sequencing alignment are drawn: columns, rows, curves.

No Qt here; the view in ``gui/alignment_view.py`` paints from it, and the tests check it
directly.

**Columns.** Every base of the reference gets one column. Where any read has bases the
reference lacks (an insertion), columns are added after that reference base, as many as
the longest insertion there, and every other row shows a gap in them. So all reads line
up under the reference, however many insertions each has. The columns run over the
whole reference, from position 0; a read across the origin of a circular reference
therefore shows its end on the right and its start on the left.

**Curves.** Under each base of a read its curves are drawn so that the peak of the base
sits in the middle of its column. Between two bases the curves are stretched or squeezed
to the distance of their columns; across a gap (a deletion in the read, or an insertion
in another read) they are therefore drawn out over the gap, never left out.

**Rows.** From the top: a ruler, the reference and the features of the record, which
stay in place; then per read its bases, a bar per base for its quality and its curves.
A read gets only the rows it has data for: one read from a FASTA file, without qualities
and curves, is a single line of bases, so many of them stack closely. The names stand
in a column of their own left of the drawing (``gui/alignment_view.py``).

**Features.** Each feature of the record (as the view passes them, without ``source``)
lies under the reference as a bar over its columns; overlapping features go to further
lanes, the longest first (:func:`gui.map_layout.pack_lanes`). A feature across the origin
of a ring has two bars on one lane.

**Overview.** The whole reference in one strip: each read as a bar from its first to its
last column. Reads that do not overlap share a lane, so a plate of reads tiling a
plasmid takes one or two lanes.
"""

from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections.abc import Sequence
from dataclasses import dataclass
from itertools import pairwise

from core.align import DifferenceKind, ReadAlignment, span_location
from core.model import Feature, Location, Strand
from gui.map_layout import has_direction, pack_lanes

QUALITY_SCALE = 60  # a quality bar is full at this Phred value
FEATURE_LANES = 4  # more overlapping features share the last lane
OVERVIEW_LANES = 8  # more overlapping reads share the last lane, which marks where (stacks)


@dataclass(frozen=True, slots=True)
class Metrics:
    base_width: float
    line_height: float
    quality_height: float = 14.0
    trace_height: float = 72.0
    read_gap: float = 10.0  # the space above and below the rows of a read, together
    feature_height: float = 16.0  # one lane of features


@dataclass(frozen=True, slots=True)
class ReadRows:
    """The vertical stretches of one read, top to bottom. A row the read has no data for
    has no height: without qualities ``quality == trace``, without curves
    ``trace == bottom - padding``."""

    top: float
    bases: float
    quality: float
    trace: float
    bottom: float


@dataclass(frozen=True, slots=True)
class FeatureBar:
    """A feature under the reference: its lane and its stretches of columns
    (``(first, end)``, end exclusive), left to right; two across the origin."""

    index: int  # of the feature in what the view passed
    feature: Feature
    lane: int
    spans: tuple[tuple[int, int], ...]
    arrow: int  # 1 head on the right, -1 on the left, 0 none

    @property
    def label(self) -> str:
        return self.feature.label


@dataclass(frozen=True, slots=True)
class Anchor:
    """A base of a read: the middle of its column, and the scan of its peak."""

    x: float
    scan: int


class AlignmentLayout:
    def __init__(
        self,
        reference_length: int,
        circular: bool,
        alignments: Sequence[ReadAlignment],
        metrics: Metrics,
        features: Sequence[Feature] = (),
    ) -> None:
        self.reference_length = reference_length
        self.circular = circular
        self.alignments = tuple(alignments)
        self.metrics = metrics
        inserted: dict[int, int] = {}
        for alignment in self.alignments:
            last, run = -1, 0
            for position in alignment.reference_columns:
                if position >= 0:
                    last, run = position, 0
                else:
                    run += 1
                    inserted[last] = max(inserted.get(last, 0), run)
        self._keys = sorted(inserted)
        self._counts = [inserted[key] for key in self._keys]
        self._before: list[int] = [0]
        for count in self._counts:
            self._before.append(self._before[-1] + count)
        self.column_count = reference_length + self._before[-1]
        self._columns = [self._read_columns(alignment) for alignment in self.alignments]
        self._kinds = [self._column_kinds(alignment) for alignment in self.alignments]
        self._cache: dict[tuple[str, int], object] = {}
        self.feature_bars = self._feature_bars(features)
        self.feature_lanes = 1 + max((bar.lane for bar in self.feature_bars), default=-1)
        self._tops: list[float] = []
        top = self.header_bottom
        for alignment in self.alignments:
            self._tops.append(top)
            top += self._read_height(alignment)
        self._end = top

    # ------------------------------------------------------------------ columns

    def column_of(self, position: int) -> int:
        """The column of a reference base."""
        return position + self._before[bisect_left(self._keys, position)]

    def insertion_column(self, after: int, index: int) -> int:
        """The column of the ``index``-th inserted base after reference base ``after``."""
        return self.column_of(after) + 1 + index

    def insertions_after(self, position: int) -> int:
        """How many columns follow a reference base before the next one."""
        found = bisect_left(self._keys, position)
        if found < len(self._keys) and self._keys[found] == position:
            return self._counts[found]
        return 0

    def position_at(self, column: int) -> tuple[int, int]:
        """What a column holds: ``(position, -1)`` for a reference base, ``(position, k)``
        for the ``k``-th inserted column after reference base ``position``."""
        if self.reference_length == 0:
            return 0, -1
        column = max(0, min(column, self.column_count - 1))
        position = bisect_right(range(self.reference_length), column, key=self.column_of) - 1
        offset = column - self.column_of(position)
        return position, offset - 1

    def columns_between(self, first: int, last: int):
        """``(column, position, k)`` for the columns ``first`` to ``last``, as
        :meth:`position_at` gives them, without looking each one up."""
        first = max(first, 0)
        last = min(last, self.column_count - 1)
        if first > last:
            return
        position, k = self.position_at(first)
        column = first
        while column <= last:
            yield column, position, k
            column += 1
            k += 1
            if k >= self.insertions_after(position):
                position, k = position + 1, -1

    def location_at(self, column: int) -> Location:
        """The bases a click on a column selects: its reference base, or for an inserted
        column the two reference bases around it."""
        position, k = self.position_at(column)
        if k < 0:
            return span_location(position, 1, self.reference_length, self.circular)
        if not self.circular and position + 1 >= self.reference_length:
            return Location.simple(position, position + 1)
        return span_location(position, 2, self.reference_length, self.circular)

    def x(self, column: int) -> float:
        return column * self.metrics.base_width

    def column_at_x(self, x: float) -> int:
        return int(x // self.metrics.base_width)

    @property
    def width(self) -> float:
        return self.column_count * self.metrics.base_width

    def columns_of(self, read: int) -> tuple[int, ...]:
        """The column of each column of a read's alignment."""
        return self._columns[read]

    def kinds_of(self, read: int) -> tuple[DifferenceKind | None, ...]:
        """Per column of a read's alignment: the kind of difference there, if any."""
        return self._kinds[read]

    def read_range(self, read: int) -> tuple[int, int]:
        """First and last column of a read (first > last across the origin)."""
        columns = self._columns[read]
        return (columns[0], columns[-1]) if columns else (0, -1)

    def gap_columns(self, read: int) -> tuple[int, ...]:
        """Inserted columns inside a read where it has no base, because another read has
        an insertion there."""
        key = ("gaps", read)
        if key not in self._cache:
            self._cache[key] = self._gap_columns(read)
        return self._cache[key]  # type: ignore[return-value]

    def _gap_columns(self, read: int) -> tuple[int, ...]:
        positions = self.alignments[read].reference_columns
        bases = [column for column, position in enumerate(positions) if position >= 0]
        result: list[int] = []
        for here, following in pairwise(bases):
            own = following - here - 1
            extra = self.insertions_after(positions[here])
            result.extend(self.insertion_column(positions[here], k) for k in range(own, extra))
        return tuple(result)

    def _read_columns(self, alignment: ReadAlignment) -> tuple[int, ...]:
        columns = []
        last, run = -1, 0
        for position in alignment.reference_columns:
            if position >= 0:
                last, run = position, 0
                columns.append(self.column_of(position))
            else:
                columns.append(self.insertion_column(last, run))
                run += 1
        return tuple(columns)

    @staticmethod
    def _column_kinds(alignment: ReadAlignment) -> tuple[DifferenceKind | None, ...]:
        kinds: list[DifferenceKind | None] = [None] * len(alignment.reference_columns)
        for difference in alignment.differences:
            for column in range(difference.first_column, difference.last_column + 1):
                kinds[column] = difference.kind
        return tuple(kinds)

    # ------------------------------------------------------------------ curves

    def anchors(self, read: int) -> tuple[tuple[Anchor, ...], ...]:
        """The bases of a read that have a peak, in runs whose columns increase from
        left to right; a read across the origin of a circular reference has two runs."""
        key = ("anchors", read)
        if key not in self._cache:
            self._cache[key] = self._anchors(read)
        return self._cache[key]  # type: ignore[return-value]

    def _anchors(self, read: int) -> tuple[tuple[Anchor, ...], ...]:
        alignment = self.alignments[read]
        oriented = alignment.oriented
        if not oriented.has_curves:
            return ()
        half = self.metrics.base_width / 2
        runs: list[list[Anchor]] = [[]]
        for column, index in zip(self._columns[read], alignment.read_columns, strict=True):
            if index < 0:
                continue
            anchor = Anchor(self.x(column) + half, oriented.peaks[index])
            if runs[-1] and anchor.x < runs[-1][-1].x:
                runs.append([])
            runs[-1].append(anchor)
        return tuple(tuple(run) for run in runs if run)

    @staticmethod
    def curve_points(
        first: Anchor, second: Anchor, curve: Sequence[int]
    ) -> list[tuple[float, int]]:
        """The points of a curve between the peaks of two neighbouring bases: one per
        scan, placed linearly between the two columns."""
        scans = second.scan - first.scan
        if scans <= 0:
            return [(first.x, curve[first.scan]), (second.x, curve[second.scan])]
        step = (second.x - first.x) / scans
        return [(first.x + step * i, curve[first.scan + i]) for i in range(scans + 1)]

    def curve_maximum(self, read: int) -> int:
        """The highest value of the curves between the first and the last aligned base,
        which the drawing scales to the height of the row."""
        key = ("maximum", read)
        if key not in self._cache:
            self._cache[key] = self._curve_maximum(read)
        return self._cache[key]  # type: ignore[return-value]

    def _curve_maximum(self, read: int) -> int:
        alignment = self.alignments[read]
        oriented = alignment.oriented
        indices = [index for index in alignment.read_columns if index >= 0]
        if not oriented.has_curves or not indices:
            return 0
        low, high = oriented.peaks[min(indices)], oriented.peaks[max(indices)]
        return max(max(curve[low : high + 1]) for curve in oriented.curves)

    # ------------------------------------------------------------------ features

    def _feature_bars(self, features: Sequence[Feature]) -> tuple[FeatureBar, ...]:
        found: list[tuple[int, Feature, tuple[tuple[int, int], ...]]] = []
        for index, feature in enumerate(features):
            spans = []
            for segment in feature.location.on_top_strand().segments:
                start = min(segment.start, self.reference_length - 1)
                end = min(segment.end, self.reference_length)
                if end <= start:
                    continue
                spans.append((self.column_of(start), self.column_of(end - 1) + 1))
            if spans:
                found.append((index, feature, tuple(spans)))
        if not found:
            return ()
        count = self.column_count
        extents = []
        for _, _, spans in found:
            first, last = spans[0][0], spans[-1][1]
            extents.append((first, last if last > first else last + count))
        lanes = pack_lanes(
            extents,
            period=count if self.circular else None,
            gap=1,
            max_lanes=FEATURE_LANES,
        )
        bars = []
        for (index, feature, spans), lane in zip(found, lanes, strict=True):
            strand = feature.location.strand
            arrow = 0
            if has_direction(feature.type, None if strand is None else int(strand)):
                arrow = -1 if strand is Strand.REVERSE else 1
            bars.append(FeatureBar(index, feature, lane, tuple(sorted(spans)), arrow))
        return tuple(bars)

    def feature_at(self, column: int, y: float) -> FeatureBar | None:
        """The feature bar at a column and a height of the feature track."""
        if not self.reference_bottom <= y < self.header_bottom:
            return None
        lane = int((y - self.features_top) // self.metrics.feature_height)
        for bar in self.feature_bars:
            if bar.lane == lane and any(first <= column < end for first, end in bar.spans):
                return bar
        return None

    # ------------------------------------------------------------------ overview

    def overview_lanes(self) -> list[int]:
        """The lane of each read in the overview; reads that do not overlap share one."""
        if not self.alignments:
            return []
        count = self.column_count
        extents = []
        for read in range(len(self.alignments)):
            first, last = self.read_range(read)
            extents.append((first, last + 1 if last >= first else last + 1 + count))
        return pack_lanes(
            extents,
            period=count if self.circular else None,
            gap=count / 200,
            max_lanes=OVERVIEW_LANES,
        )

    def overview_stacks(self, lanes: Sequence[int] | None = None) -> list[tuple[int, int, int]]:
        """Where reads lie on top of each other in the last lane of the overview, which
        takes every read that found no lane of its own: ``(first, end, depth)`` for each
        stretch of columns (end exclusive) with the same number, at least two, of reads
        there, left to right. Empty while the reads find lanes of their own, or while no two of
        those in the last lane overlap.

        Args:
            lanes: ``overview_lanes()``, if the caller has it already.
        """
        if lanes is None:
            lanes = self.overview_lanes()
        if len(lanes) < 2 or max(lanes) < OVERVIEW_LANES - 1:
            return []
        count = self.column_count
        changes: dict[int, int] = {}
        for read, lane in enumerate(lanes):
            if lane != OVERVIEW_LANES - 1:
                continue
            first, last = self.read_range(read)
            if last < first and not (first == 0 and last == -1):
                spans = [(first, count), (0, last + 1)]
            else:
                spans = [(first, last + 1)]
            for start, end in spans:
                if end > start:
                    changes[start] = changes.get(start, 0) + 1
                    changes[end] = changes.get(end, 0) - 1
        stacks: list[tuple[int, int, int]] = []
        depth = 0
        begin = 0
        for column in sorted(changes):
            if depth >= 2:
                if stacks and stacks[-1][1] == begin and stacks[-1][2] == depth:
                    stacks[-1] = (stacks[-1][0], column, depth)
                else:
                    stacks.append((begin, column, depth))
            depth += changes[column]
            begin = column
        return stacks

    def difference_columns(self, read: int) -> tuple[int, ...]:
        """The first column of each difference of a read that is more than low quality."""
        columns = self._columns[read]
        return tuple(
            columns[difference.first_column]
            for difference in self.alignments[read].differences
            if difference.kind is not DifferenceKind.LOW_QUALITY and not difference.is_low_quality
        )

    # ------------------------------------------------------------------ rows

    @property
    def ruler_height(self) -> float:
        return self.metrics.line_height * 1.3

    @property
    def reference_top(self) -> float:
        return self.ruler_height

    @property
    def reference_bottom(self) -> float:
        return self.reference_top + self.metrics.line_height * 1.4

    @property
    def features_top(self) -> float:
        return self.reference_bottom + (4 if self.feature_lanes else 0)

    @property
    def header_bottom(self) -> float:
        """Where the reads begin: below the ruler, the reference and the features, which
        stay in place while the reads scroll."""
        if not self.feature_lanes:
            return self.reference_bottom
        return self.features_top + self.feature_lanes * self.metrics.feature_height + 4

    def _read_height(self, alignment: ReadAlignment) -> float:
        m = self.metrics
        height = m.read_gap + m.line_height * 1.4
        if alignment.oriented.has_qualities:
            height += m.quality_height + 2
        if alignment.oriented.has_curves:
            height += m.trace_height + 2
        return height

    def rows(self, read: int) -> ReadRows:
        m = self.metrics
        alignment = self.alignments[read]
        top = self._tops[read]
        bases = top + m.read_gap / 2
        quality = bases + m.line_height * 1.4
        trace = quality + (m.quality_height + 2 if alignment.oriented.has_qualities else 0)
        bottom = trace + (m.trace_height + 2 if alignment.oriented.has_curves else 0)
        return ReadRows(top, bases, quality, trace, bottom + m.read_gap / 2)

    @property
    def height(self) -> float:
        return self._end + (self.metrics.read_gap if self.alignments else 0)

    def read_at_y(self, y: float) -> int | None:
        """The read whose rows lie at a height; ``-1`` for the ruler, the reference and the
        features."""
        if y < self.header_bottom:
            return -1
        found = bisect_right(self._tops, y) - 1
        if found >= 0 and y < self.rows(found).bottom:
            return found
        return None

    def column_in_read(self, read: int, column: int) -> int | None:
        """The column of a read's alignment that lies in a column of the layout."""
        try:
            return self._columns[read].index(column)
        except ValueError:
            return None


def tick_step(length: int, slots: int) -> int:
    """A round distance between numbered ticks (1, 2 or 5 times a power of ten) that puts
    at most ``slots`` ticks along ``length`` bases."""
    if length <= 0 or slots <= 0:
        return 1
    step = 1
    while True:
        for factor in (1, 2, 5):
            if length / (step * factor) <= slots:
                return step * factor
        step *= 10


def tick_numbers(length: int, step: int) -> list[int]:
    """The 1-based positions that get a numbered tick: the first base, then every
    ``step``-th base, each once."""
    if length <= 0:
        return []
    return sorted({1, *range(step, length + 1, step)})
