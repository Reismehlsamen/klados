"""Where each base of a secondary structure is drawn: the classic loop drawing, without Qt.

Coordinates are in units of the distance between two neighbouring bases, with y pointing
up (the view turns it the right way round for the screen).

- Paired bases are one unit apart, and so are neighbours inside stems and loops.
- A stem is a ladder: each stacked pair one unit further along the stem's direction.
- Every loop (hairpin, bulge, interior or multiloop) is a regular polygon on a circle: its
  closing pair, its unpaired bases and the pairs of the stems that branch off it, each
  one unit apart. It is walked from the 5' base of the closing pair the long way round to
  its 3' base, and each branching stem points away from the circle's centre.
- The outer (exterior) loop is a horizontal line with the stems pointing up. Each domain
  starts one unit to the right of the one before, so neighbouring domains never overlap;
  the backbone between them is stretched for that.
- A free 5' or 3' end (the unpaired bases before the first and after the last pair) runs
  along that line, unless it would come closer than :data:`CLEARANCE` to the rest of the
  drawing there; then it hangs straight down from its stem, if that touches less.

Branches inside one domain can still run into each other on long sequences; the drawing
does not move them apart.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass

Point = tuple[float, float]

_DOWN: Point = (0.0, -1.0)
_UP: Point = (0.0, 1.0)
_LEFT: Point = (-1.0, 0.0)
_RIGHT: Point = (1.0, 0.0)

#: How close a free end may come to other bases, in units.
CLEARANCE = 0.8


@dataclass(frozen=True, slots=True)
class StructureLayout:
    """Positions of the bases, and for each a unit vector pointing away from the drawing,
    where its number goes."""

    positions: tuple[Point, ...]
    outward: tuple[Point, ...]
    pairs: tuple[tuple[int, int], ...]

    def bounds(self) -> tuple[float, float, float, float]:
        """Smallest x, smallest y, largest x, largest y of all bases."""
        if not self.positions:
            return (0.0, 0.0, 0.0, 0.0)
        xs = [x for x, _ in self.positions]
        ys = [y for _, y in self.positions]
        return (min(xs), min(ys), max(xs), max(ys))


def _unit(x: float, y: float) -> Point:
    length = math.hypot(x, y)
    return (x / length, y / length) if length > 1e-12 else _UP


def layout_structure(length: int, pairs: Sequence[tuple[int, int]]) -> StructureLayout:
    """The loop drawing of ``length`` bases with these non-crossing ``pairs`` (i < j)."""
    partner: list[int | None] = [None] * length
    for i, j in pairs:
        partner[i] = j
        partner[j] = i
    positions: list[Point | None] = [None] * length
    outward: list[Point | None] = [None] * length

    x = 0.0
    right = -math.inf  # right edge of the domains placed so far
    k = 0
    while k < length:
        j = partner[k]
        if j is None:
            positions[k] = (x, 0.0)
            outward[k] = _DOWN
            x += 1.0
            k += 1
            continue
        # Lay the domain out at the origin first, to see how far it reaches to the left.
        domain: list[Point | None] = [None] * length
        _place_domain(partner, k, j, (0.0, 0.0), (1.0, 0.0), domain, outward)
        reach = min(p[0] for p in domain[k : j + 1] if p is not None)
        shift = max(x, right + 1.0 - reach)
        for m in range(k, j + 1):
            px, py = domain[m]  # type: ignore[misc]
            positions[m] = (px + shift, py)
        right = max(p[0] for p in positions[k : j + 1] if p is not None)
        x = shift + 2.0
        k = j + 1

    placed: list[Point] = [p for p in positions if p is not None]
    if pairs:
        first = min(i for i, _ in pairs)
        last = max(j for _, j in pairs)
        _hang_if_clearer(placed, outward, range(first - 1, -1, -1), first, _LEFT)
        _hang_if_clearer(placed, outward, range(last + 1, length), last, _RIGHT)

    return StructureLayout(
        tuple(placed),
        tuple(o for o in outward if o is not None),
        tuple(sorted((i, j) for i, j in pairs)),
    )


def _hang_if_clearer(
    positions: list[Point],
    outward: list[Point | None],
    end: range,
    stem: int,
    side: Point,
) -> None:
    """Let the free end (bases in ``end``, from the stem outwards) hang down from base
    ``stem`` if it touches fewer bases that way than along the outer line."""
    bases = list(end)
    if not bases:
        return
    others = set(range(len(positions))) - set(bases)
    grid: dict[tuple[int, int], list[int]] = {}
    for m in others:
        x, y = positions[m]
        grid.setdefault((math.floor(x), math.floor(y)), []).append(m)

    def touches(points: list[Point]) -> int:
        count = 0
        for k, (x, y) in zip(bases, points, strict=True):
            cx, cy = math.floor(x), math.floor(y)
            for gx in (cx - 1, cx, cx + 1):
                for gy in (cy - 1, cy, cy + 1):
                    for m in grid.get((gx, gy), ()):
                        if abs(k - m) > 1 and math.dist(positions[m], (x, y)) < CLEARANCE:
                            count += 1
        return count

    along = [positions[k] for k in bases]
    sx, sy = positions[stem]
    hanging = [(sx, sy - step) for step in range(1, len(bases) + 1)]
    if touches(along) and touches(hanging) < touches(along):
        for k, point in zip(bases, hanging, strict=True):
            positions[k] = point
            outward[k] = side


def _place_domain(
    partner: Sequence[int | None],
    first: int,
    last: int,
    at_first: Point,
    at_last: Point,
    positions: list[Point | None],
    outward: list[Point | None],
) -> None:
    """Place the stem closed by ``(first, last)`` and everything inside it; the stem
    starts at the two given points and grows to the left of first → last."""
    dx, dy = at_last[0] - at_first[0], at_last[1] - at_first[1]
    stack = [(first, last, at_first, at_last, _unit(-dy, dx))]
    while stack:
        i, j, at_i, at_j, direction = stack.pop()
        positions[i], positions[j] = at_i, at_j
        # The ladder.
        while partner[i + 1] == j - 1 and i + 1 < j - 1:
            outward[i] = _unit(at_i[0] - at_j[0], at_i[1] - at_j[1])
            outward[j] = _unit(at_j[0] - at_i[0], at_j[1] - at_i[1])
            at_i = (at_i[0] + direction[0], at_i[1] + direction[1])
            at_j = (at_j[0] + direction[0], at_j[1] + direction[1])
            i, j = i + 1, j - 1
            positions[i], positions[j] = at_i, at_j
        outward[i] = _unit(at_i[0] - at_j[0], at_i[1] - at_j[1])
        outward[j] = _unit(at_j[0] - at_i[0], at_j[1] - at_i[1])

        # The loop the last pair closes: its bases in order, branches as two bases.
        nodes = [i]
        branches = []
        m = i + 1
        while m < j:
            other = partner[m]
            if other is None:
                nodes.append(m)
                m += 1
            else:
                nodes.extend((m, other))
                branches.append((m, other))
                m = other + 1
        nodes.append(j)

        count = len(nodes)
        step = 2 * math.pi / count
        radius = 1 / (2 * math.sin(math.pi / count))
        apothem = math.sqrt(max(radius * radius - 0.25, 0.0))
        middle = ((at_i[0] + at_j[0]) / 2, (at_i[1] + at_j[1]) / 2)
        centre = (middle[0] + direction[0] * apothem, middle[1] + direction[1] * apothem)
        start = math.atan2(at_i[1] - centre[1], at_i[0] - centre[0])
        end = math.atan2(at_j[1] - centre[1], at_j[0] - centre[0])
        short_way = math.remainder(end - start, 2 * math.pi)
        turn = -1.0 if short_way > 0 else 1.0  # the long way round, away from j
        for index, base in enumerate(nodes[1:-1], start=1):
            angle = start + turn * index * step
            positions[base] = (
                centre[0] + radius * math.cos(angle),
                centre[1] + radius * math.sin(angle),
            )
            if partner[base] is None:
                outward[base] = _unit(
                    positions[base][0] - centre[0], positions[base][1] - centre[1]
                )

        for a, b in branches:
            at_a, at_b = positions[a], positions[b]
            branch_middle = ((at_a[0] + at_b[0]) / 2, (at_a[1] + at_b[1]) / 2)
            away = _unit(branch_middle[0] - centre[0], branch_middle[1] - centre[1])
            stack.append((a, b, at_a, at_b, away))


def transformed(layout: StructureLayout, quarter_turns: int, *, mirrored: bool) -> StructureLayout:
    """The drawing mirrored left to right (first, if asked) and turned counter-clockwise by
    ``quarter_turns`` times 90 degrees. Letters stay upright: only positions move."""
    if quarter_turns % 4 == 0 and not mirrored:
        return layout

    def move(point: Point) -> Point:
        x, y = point
        if mirrored:
            x = -x
        for _ in range(quarter_turns % 4):
            x, y = -y, x
        return (x, y)

    return StructureLayout(
        tuple(move(p) for p in layout.positions),
        tuple(move(o) for o in layout.outward),
        layout.pairs,
    )
