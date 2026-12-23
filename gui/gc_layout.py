"""Where the GC curve sits on its panel. Plain numbers, no Qt, so it can be tested directly.

The whole molecule lies across the width, base 0 at the left edge: a column of pixels
stands for ``length / width`` bases, and the curve neither scrolls nor zooms. More points
than pixels is the normal case on a long molecule, so a column carries the smallest and
the largest fraction of the points that fall on it; stroked from one column to the next
that draws the outline of the curve, and no peak falls away because its pixel went to a
neighbour. A column is a gap only where no point on it could be counted at all (a stretch
of N); one unknown window among measured ones does not tear the curve apart.

The axis covers what the curve and the whole molecule's GC need, rounded out to tenths and
at least twenty percentage points wide. A fixed 0 to 100 % axis would draw the 45 to 55 %
swing of a plasmid as a straight line, a free one would blow a flat curve up into noise;
both ends carry their number, so the height of a peak cannot be misread.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass

from core.analysis.gc import GcProfile
from gui.map_layout import nice_step, tick_values

#: The axis is never narrower than this, in fractions, so a flat curve stays flat.
MIN_SPAN = 0.2

#: One position number per this many pixels at least, as on the linear map.
_PIXELS_PER_TICK = 100


def _tenth_down(value: float) -> float:
    # Rounded first: 0.45 - 0.35 is a hair under 0.1 in binary, which would fall a whole
    # tenth and cut the top off the curve.
    return math.floor(round(value * 10, 6)) / 10


def axis_range(fractions: Sequence[float | None]) -> tuple[float, float]:
    """The bottom and the top of the axis: the values rounded out to tenths, at least
    :data:`MIN_SPAN` apart and inside 0 to 1. Without any value, 0.4 to 0.6."""
    values = [value for value in fractions if value is not None]
    low = _tenth_down(min(values)) if values else 0.4
    high = -_tenth_down(-max(values)) if values else 0.6
    if high - low < MIN_SPAN:  # a flat curve: widen around the middle, not from one end
        low = _tenth_down((low + high) / 2 - MIN_SPAN / 2)
        high = low + MIN_SPAN
    if low < 0:
        low, high = 0.0, high - low
    if high > 1:
        low, high = max(0.0, low - (high - 1)), 1.0
    return round(low, 3), round(high, 3)


@dataclass(frozen=True, slots=True)
class Column:
    """One pixel column of the curve: the smallest and the largest fraction on it."""

    x: float
    low: float
    high: float


@dataclass(frozen=True, slots=True)
class CurveLayout:
    """The curve of one profile on a panel ``width`` by ``height`` pixels.

    ``runs`` are the stretches of the curve that are drawn, each a list of neighbouring
    columns; a gap starts a new run. ``grid`` are the fractions that get a line and a
    number, ``ticks`` the 1-based positions that get one along the bottom.
    """

    profile: GcProfile
    width: float
    height: float
    low: float
    high: float
    runs: tuple[tuple[Column, ...], ...]
    grid: tuple[float, ...]
    ticks: tuple[int, ...]

    def x_at_position(self, position: float) -> float:
        """Where a base sits from the left edge; the length itself lands at the right edge."""
        return position / self.profile.length * self.width

    def position_at_x(self, x: float) -> int:
        """The base a pixel stands for, 0-based, pulled into the molecule."""
        position = int(x / self.width * self.profile.length)
        return max(0, min(self.profile.length - 1, position))

    def point_at_x(self, x: float) -> int:
        """The window whose centre lies nearest to a pixel, as an index into the profile."""
        points = len(self.profile.fractions)
        position = self.position_at_x(x)
        if self.profile.circular:
            return round(position / self.profile.step) % points
        index = round((position - self.profile.window // 2) / self.profile.step)
        return max(0, min(points - 1, index))

    def y_of(self, fraction: float) -> float:
        """Where a fraction sits from the top edge."""
        return (self.high - fraction) / (self.high - self.low) * self.height


def layout_curve(profile: GcProfile, *, width: float, height: float) -> CurveLayout:
    """Lay the curve of a profile out on a panel of this size; see the module docstring."""
    low, high = axis_range((*profile.fractions, profile.overall))
    runs: list[tuple[Column, ...]] = []
    current: list[Column] = []
    column: int | None = None
    values: list[float] = []

    def close() -> None:
        """Finish the column being gathered; a column without a value ends the run."""
        if column is None:
            return
        if values:
            current.append(Column(float(column), min(values), max(values)))
        elif current:
            runs.append(tuple(current))
            current.clear()

    for index, fraction in enumerate(profile.fractions):
        at = min(int(profile.center(index) / profile.length * width), int(width) - 1)
        if at != column:
            close()
            column, values = at, []
        if fraction is not None:
            values.append(fraction)
    close()
    if current:
        runs.append(tuple(current))

    ticks = tick_values(
        profile.length,
        nice_step(profile.length, max(2, round(width / _PIXELS_PER_TICK))),
        circular=profile.circular,
    )
    grid = tuple(round(low + index / 10, 3) for index in range(round((high - low) * 10) + 1))
    return CurveLayout(
        profile=profile,
        width=float(width),
        height=float(height),
        low=low,
        high=high,
        runs=tuple(runs),
        grid=grid,
        ticks=tuple(ticks),
    )
