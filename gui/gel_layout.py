"""Where everything sits on the virtual gel. Plain numbers, no Qt.

How far a band runs is an approximation: the distance grows linearly with the logarithm
of the fragment length, over the whole gel. A real gel does that only in its middle
range; long fragments bunch together near the wells, and where exactly a band ends up
depends on agarose, buffer, voltage and time. The picture shows which bands to expect
and in which order, not distances to measure.

Left to itself the gel fits its scale to what is on it (below). Given a :class:`GelRun`
the scale is that of a real run instead, from the agarose and the time:

- Agarose decides which lengths the gel can tell apart. The table of the effective range of
  separation of linear DNA (Sambrook, Fritsch & Maniatis 1989, Molecular Cloning, 2nd ed.,
  p. 6.5) gives for 0.7 % 0.8 to 10 kb, for 1.2 % 0.4 to 6 kb, for 1.5 % 0.2 to 3 kb and for
  2.0 % 0.1 to 2 kb; in between both ends move evenly on the logarithmic scale, and there
  is no value outside 0.7 to 2.0 %. The top of the scale is the longest length of the range:
  anything longer is not told apart and bunches at the wells, as it does on a real gel.
- The distance a fragment runs grows linearly with the time. After :data:`REFERENCE_MINUTES`
  the shortest length of the range has reached the end of the gel; after half as long the
  fragments that reach it are much shorter, after twice as long those below the geometric
  mean of the range have run off, which is how a gel is over-run. What ran off is drawn as
  the pale band of fragments too small to see.
- The minutes are a unit, not a measurement: the gel is as long as the run of
  :data:`REFERENCE_MINUTES` makes it, whatever voltage, buffer and length the real one has.

The scale is fitted to what is on the gel: its top stands for a length a little above
the longest fragment, its bottom for one a little below the shortest. Next to a ladder
the scale ends at a fifth of the smallest ladder band, though. Shorter fragments cannot
be seen on such a gel: they are not drawn one by one but gathered into one pale band at
the bottom of their lane. Without that rule a fragment of a few bases would stretch the
scale until the bands that matter sit squeezed at the top.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from itertools import pairwise

from gui.map_layout import spread

# The scale reaches this factor beyond the longest and the shortest fragment ...
_HEADROOM = 1.25
# ... and covers at least this ratio, so that a single band does not sit on an empty scale.
_MIN_RATIO = 10.0
# Fragments shorter than the smallest ladder band divided by this are too small to see.
RUN_OFF = 5.0
_GATHERED_ZONE = 16.0  # room at the bottom of the gel for the bands of gathered fragments

# Effective range of separation by agarose, in percent: (percent, shortest, longest) in bp.
_SEPARATION = ((0.7, 800, 10_000), (1.2, 400, 6_000), (1.5, 200, 3_000), (2.0, 100, 2_000))
MIN_AGAROSE, MAX_AGAROSE = _SEPARATION[0][0], _SEPARATION[-1][0]
# The run that takes the shortest length of the range to the end of the gel. An assumption
# that no source backs, as is the whole unit.
REFERENCE_MINUTES = 60.0

MAX_LANE_WIDTH = 60.0
MIN_LANE_WIDTH = 12.0


@dataclass(frozen=True, slots=True)
class GelRun:
    """A gel cast with ``agarose`` percent and run for ``minutes`` (see the module header)."""

    agarose: float
    minutes: float = REFERENCE_MINUTES

    def __post_init__(self) -> None:
        if not MIN_AGAROSE <= self.agarose <= MAX_AGAROSE:
            raise ValueError(f"there is no data for {self.agarose} % agarose")
        if self.minutes <= 0:
            raise ValueError("a run takes time")

    def separation(self) -> tuple[float, float]:
        """The shortest and the longest length that the agarose tells apart, in bp."""
        for (low, small, large), (high, small_end, large_end) in pairwise(_SEPARATION):
            if self.agarose <= high:
                at = (self.agarose - low) / (high - low)
                return (
                    math.exp(math.log(small) + at * (math.log(small_end) - math.log(small))),
                    math.exp(math.log(large) + at * (math.log(large_end) - math.log(large))),
                )
        raise AssertionError("the agarose was checked")

    def scale(self) -> tuple[float, float]:
        """The lengths that the top and the bottom of the gel stand for."""
        shortest, longest = self.separation()
        return longest, longest * (shortest / longest) ** (REFERENCE_MINUTES / self.minutes)


@dataclass(frozen=True, slots=True)
class BandSpec:
    """A fragment to draw. ``amount`` is the DNA in it relative to the heaviest band of
    its lane (0 to 1]. ``uncertain`` marks what does not run by its length: an uncut
    circle."""

    size: int
    amount: float = 1.0
    uncertain: bool = False


@dataclass(frozen=True, slots=True)
class LaneSpec:
    """A lane: its bands, on which side their sizes are written (-1 left of the lane,
    1 right of it, 0 not at all), and whether it is a ladder, which the scale is fitted
    around."""

    bands: tuple[BandSpec, ...]
    label_side: int = 0
    is_ladder: bool = False


@dataclass(frozen=True, slots=True)
class Metrics:
    """Sizes in pixels, taken from the fonts in use."""

    label_width: float  # the widest size label
    label_height: float
    header_height: float  # the line of lane names above the gel
    label_gap: float = 14.0  # between a lane and its size labels
    lane_gap: float = 10.0
    well_height: float = 5.0
    padding: float = 12.0  # between the wells and the longest fragment, and at the bottom


@dataclass(frozen=True, slots=True)
class Band:
    lane: int
    index: int  # position in the bands of the lane
    size: int
    y: float  # centre
    height: float
    opacity: float
    uncertain: bool


@dataclass(frozen=True, slots=True)
class Gathered:
    """The fragments of a lane that are too small to see, drawn as one band."""

    lane: int
    indices: tuple[int, ...]  # positions in the bands of the lane, longest first
    y: float
    height: float


@dataclass(frozen=True, slots=True)
class SizeLabel:
    """The size written next to a band. ``y`` is the centre of the text, moved away from
    ``band_y`` where labels would overlap. ``x`` is the edge of the text that faces the
    lane, ``lane_x`` the edge of the lane it points to."""

    lane: int
    size: int
    side: int
    x: float
    y: float
    lane_x: float
    band_y: float


def run_off_limit(ladder_sizes: Sequence[int]) -> float:
    """Fragments shorter than this cannot be seen on a gel with these ladder bands."""
    return min(ladder_sizes) / RUN_OFF if ladder_sizes else 0.0


def scale_limits(sizes: Sequence[int], ladder_sizes: Sequence[int] = ()) -> tuple[float, float]:
    """The lengths that the top and the bottom of the gel stand for.

    ``sizes`` are all fragments on the gel, those of the ladders included.
    """
    limit = run_off_limit(ladder_sizes)
    sizes = [size for size in sizes if size >= limit]
    if not sizes:
        return 10_000.0, 100.0
    top = max(sizes) * _HEADROOM
    bottom = max(min(sizes) / _HEADROOM, 1.0)
    if top / bottom < _MIN_RATIO:
        # Widen evenly on the logarithmic scale.
        stretch = math.sqrt(_MIN_RATIO / (top / bottom))
        top *= stretch
        bottom = max(bottom / stretch, 1.0)
    return top, bottom


def migration(size: int, top: float, bottom: float) -> float:
    """How far a fragment has run: 0 at the top of the scale, 1 at its bottom."""
    if size <= 0 or top <= bottom:
        return 0.0
    distance = (math.log(top) - math.log(size)) / (math.log(top) - math.log(bottom))
    return min(max(distance, 0.0), 1.0)


def band_height(amount: float) -> float:
    return 2.5 + 2.5 * min(max(amount, 0.0), 1.0)


def band_opacity(amount: float) -> float:
    """Faint bands stay visible: the square root lifts small amounts."""
    return 0.3 + 0.7 * math.sqrt(min(max(amount, 0.0), 1.0))


class GelLayout:
    """The gel for a list of lanes in an area of ``width`` x ``height`` pixels.

    The gel is as wide as its lanes need, up to the room there is, and sits in the
    middle between the size labels on its two sides.
    """

    def __init__(
        self,
        lanes: Sequence[LaneSpec],
        width: float,
        height: float,
        metrics: Metrics,
        run: GelRun | None = None,
    ) -> None:
        self.lanes = tuple(lanes)
        self.metrics = metrics
        sizes = [band.size for lane in self.lanes for band in lane.bands]
        ladder_sizes = [band.size for lane in self.lanes if lane.is_ladder for band in lane.bands]
        if run is None:
            self.run_off = run_off_limit(ladder_sizes)
            self.top_size, self.bottom_size = scale_limits(sizes, ladder_sizes)
        else:  # what has run beyond the end of the gel is gone, like what is too small to see
            self.top_size, self.bottom_size = run.scale()
            self.run_off = self.bottom_size

        count = max(len(self.lanes), 1)
        label_room = metrics.label_width + metrics.label_gap
        left_room = label_room if any(lane.label_side < 0 for lane in self.lanes) else 0.0
        right_room = label_room if any(lane.label_side > 0 for lane in self.lanes) else 0.0
        gap = metrics.lane_gap
        available = width - left_room - right_room - gap * (count + 1)
        self.lane_width = min(max(available / count, MIN_LANE_WIDTH), MAX_LANE_WIDTH)
        gel_width = count * self.lane_width + gap * (count + 1)
        spare = max(width - left_room - right_room - gel_width, 0.0)
        self.gel_left = left_room + spare / 2
        self.gel_right = self.gel_left + gel_width
        self.gel_top = metrics.header_height
        self.gel_bottom = max(height, self.gel_top + 40.0)

        gathered = {
            lane_index: tuple(
                sorted(
                    (i for i, band in enumerate(lane.bands) if band.size < self.run_off),
                    key=lambda i: (-lane.bands[i].size, i),
                )
            )
            for lane_index, lane in enumerate(self.lanes)
        }
        zone = _GATHERED_ZONE if any(gathered.values()) else 0.0
        self.well_top = self.gel_top + 6.0
        self.run_top = self.well_top + metrics.well_height + metrics.padding
        self.run_bottom = max(self.gel_bottom - metrics.padding - zone, self.run_top + 1.0)
        self.gathered: tuple[Gathered, ...] = tuple(
            Gathered(lane_index, indices, self.gel_bottom - metrics.padding, 6.0)
            for lane_index, indices in gathered.items()
            if indices
        )

        self.bands: tuple[Band, ...] = tuple(
            Band(
                lane_index,
                index,
                band.size,
                self.y_of(band.size),
                band_height(band.amount),
                band_opacity(band.amount),
                band.uncertain,
            )
            for lane_index, lane in enumerate(self.lanes)
            for index, band in enumerate(lane.bands)
            if band.size >= self.run_off
        )
        self.labels: tuple[SizeLabel, ...] = tuple(
            label
            for lane_index, lane in enumerate(self.lanes)
            if lane.label_side
            for label in self._labels(lane_index, lane)
        )

    # -- geometry

    def lane_span(self, lane: int) -> tuple[float, float]:
        """Left and right edge of a lane."""
        left = (
            self.gel_left + self.metrics.lane_gap + lane * (self.lane_width + self.metrics.lane_gap)
        )
        return left, left + self.lane_width

    def lane_centre(self, lane: int) -> float:
        left, right = self.lane_span(lane)
        return (left + right) / 2

    def y_of(self, size: int) -> float:
        """Where a fragment of this length ends up."""
        distance = migration(size, self.top_size, self.bottom_size)
        return self.run_top + distance * (self.run_bottom - self.run_top)

    def bands_of(self, lane: int) -> tuple[Band, ...]:
        return tuple(band for band in self.bands if band.lane == lane)

    def gathered_of(self, lane: int) -> Gathered | None:
        return next((item for item in self.gathered if item.lane == lane), None)

    def bands_near(self, band: Band, distance: float = 2.0) -> tuple[Band, ...]:
        """The bands of the same lane that lie so close that they look like one,
        longest first; ``band`` itself is among them."""
        return tuple(
            sorted(
                (
                    other
                    for other in self.bands_of(band.lane)
                    if abs(other.y - band.y) <= distance and other.uncertain == band.uncertain
                ),
                key=lambda other: (-other.size, other.index),
            )
        )

    # -- hit testing

    def lane_at(self, x: float) -> int | None:
        for lane in range(len(self.lanes)):
            left, right = self.lane_span(lane)
            if left <= x <= right:
                return lane
        return None

    def band_at(self, x: float, y: float, tolerance: float = 3.0) -> Band | None:
        """The band under a point: the nearest one of its lane within reach."""
        lane = self.lane_at(x)
        if lane is None:
            return None
        reachable = [
            band for band in self.bands_of(lane) if abs(band.y - y) <= band.height / 2 + tolerance
        ]
        return min(reachable, key=lambda band: abs(band.y - y), default=None)

    def gathered_at(self, x: float, y: float, tolerance: float = 3.0) -> Gathered | None:
        """The band of gathered small fragments under a point."""
        lane = self.lane_at(x)
        item = self.gathered_of(lane) if lane is not None else None
        if item is not None and abs(item.y - y) <= item.height / 2 + tolerance:
            return item
        return None

    # -- size labels

    def _labels(self, lane_index: int, lane: LaneSpec) -> list[SizeLabel]:
        metrics = self.metrics
        # Fragments of the same length share a label; those too small to see have none.
        wanted = sorted(
            {band.size for band in lane.bands if band.size >= self.run_off}, reverse=True
        )
        positions = [self.y_of(size) for size in wanted]
        room = self.gel_bottom - self.gel_top
        capacity = max(int(room // metrics.label_height), 1)
        # Too many for the height: drop the most crowded ones, never the two outermost.
        while len(wanted) > capacity and len(wanted) > 2:
            crowded = min(
                range(1, len(wanted) - 1), key=lambda i: positions[i + 1] - positions[i - 1]
            )
            del wanted[crowded], positions[crowded]
        if len(wanted) > capacity:
            wanted, positions = wanted[:capacity], positions[:capacity]

        half = metrics.label_height / 2
        placed = spread(
            positions, metrics.label_height, self.gel_top + half, self.gel_bottom - half
        )
        left, right = self.lane_span(lane_index)
        if lane.label_side < 0:
            lane_x, x = left, left - metrics.label_gap
        else:
            lane_x, x = right, right + metrics.label_gap
        return [
            SizeLabel(lane_index, size, lane.label_side, x, y, lane_x, band_y)
            for size, y, band_y in zip(wanted, placed, positions, strict=True)
        ]
