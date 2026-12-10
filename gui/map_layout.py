"""Layout arithmetic for the maps. Plain numbers, no Qt, so it can be tested directly."""

from __future__ import annotations

import math
from collections.abc import Sequence

from core.model import Location, Segment

# How the labels beside a circular map compete for the few lines there are. A label
# ranks by what it tells the reader; the lowest number is placed first. Cut sites and
# primer sites keep the ranks they had, so that the order between the three stays
# visible in one place.
LABEL_NAMED = 0.0  # a feature with a name of its own
LABEL_PRIMER = 0.5  # a primer binding site
LABEL_CUT = 1.0  # a cut site, the rarest cutter first
LABEL_UNNAMED = 2.0  # no name, but a type that says something: rep_origin, CDS, promoter
LABEL_NAMED_AGAIN = 2.5  # the same name once more
LABEL_UNNAMED_AGAIN = 3.0  # that telling type without a name once more
LABEL_PLAIN = 3.5  # neither a name nor a telling type: misc_binding, old_sequence

#: INSDC feature keys that say only that something is there, not what. A feature of one
#: of these without a name of its own has nothing to write beside the circle. pBR322
#: alone carries fifteen ``misc_binding``, six ``old_sequence`` and three
#: ``misc_difference`` features, none of them named.
VAGUE_TYPES = frozenset(
    {
        "misc_feature",
        "misc_binding",
        "misc_difference",
        "misc_signal",
        "misc_structure",
        "old_sequence",
        "conflict",
        "variation",
        "unsure",
        "modified_base",
    }
)


def nice_step(length: int, target_ticks: int = 10) -> int:
    """A round tick distance (1, 2 or 5 times a power of ten) giving about ``target_ticks``."""
    if length <= 0 or target_ticks <= 0:
        return 1
    raw = length / target_ticks
    if raw <= 1:
        return 1
    magnitude = 10 ** math.floor(math.log10(raw))
    for factor in (1, 2, 5, 10):
        if raw <= factor * magnitude:
            return int(factor * magnitude)
    return int(10 * magnitude)


def tick_values(length: int, step: int, *, circular: bool) -> list[int]:
    """The 1-based positions that get a tick: 1, then every multiple of ``step``.

    On a circular map a tick close to the end of the sequence would collide with the
    one at position 1 and is left out.
    """
    if length <= 0:
        return []
    values = [1]
    for value in range(step, length + 1, step):
        if value == 1:
            continue
        if circular and length - value < step * 0.4:
            continue
        values.append(value)
    return values


def angle_at_base(position: float, length: int) -> float:
    """The angle of a position on the circular map, in degrees clockwise from twelve
    o'clock: the origin at 0, the whole length at 360."""
    return 360.0 * position / max(length, 1)


def base_at_angle(angle: float, length: int) -> int:
    """The position between two bases nearest to an angle of the circular map, the
    reverse of :func:`angle_at_base`; any angle comes round to ``0 <= base < length``."""
    if length <= 0:
        return 0
    return round((angle % 360.0) * length / 360.0) % length


def span_location(anchor: int, extent: int, length: int, *, circular: bool) -> Location:
    """The bases from ``anchor`` to ``anchor + extent``, a position between bases and
    a signed number of bases. On a circle a negative extent runs anticlockwise and a
    range across the origin becomes two segments, the one ending at the origin first;
    on a line the range is cut to the sequence."""
    if not circular:
        start, end = sorted((anchor, anchor + extent))
        start, end = max(0, start), min(length, end)
        return Location.simple(start, max(start, end))
    extent = max(-length, min(length, extent))
    start = (anchor if extent >= 0 else anchor + extent) % max(length, 1)
    end = start + abs(extent)
    if end <= length:
        return Location.simple(start, end)
    return Location((Segment(start, length), Segment(0, end - length)))


def top_strand_extent(location: Location, length: int) -> tuple[int, int]:
    """Where a location starts and ends when following the top strand.

    Returns ``(start, end)`` with ``0 <= start < length`` (for non-empty sequences) and
    ``end >= start``. For a location that runs across the origin ``end`` exceeds
    ``length``. Gaps between the parts of a join are included.
    """
    segments = location.on_top_strand().segments
    start = segments[0].start
    end = segments[0].end
    previous_start = start
    offset = 0
    for segment in segments[1:]:
        if segment.start < previous_start:
            offset += length  # passed the origin
        previous_start = segment.start
        end = max(end, segment.end + offset)
    return start, end


def assign_lanes(
    extents: Sequence[tuple[float, float]],
    *,
    period: float | None = None,
    gap: float = 0.0,
    max_lanes: int = 6,
) -> list[int]:
    """Put items on lanes so that items sharing a lane do not overlap.

    Args:
        extents: ``(start, end)`` per item. With ``period``, ``start`` lies in
            ``[0, period)`` and an ``end`` beyond ``period`` means the item wraps around.
        period: length of the circle for circular layouts, ``None`` for linear ones.
        gap: free space required between two items on a lane.
        max_lanes: items that fit on none of the lanes share the last one.

    Returns:
        The lane of each item, in input order. Lane 0 is filled first.
    """
    order = sorted(
        range(len(extents)), key=lambda i: (extents[i][0], extents[i][0] - extents[i][1], i)
    )
    lanes = [0] * len(extents)
    lane_end: list[float] = []
    lane_first_start: list[float] = []
    for index in order:
        start, end = extents[index]
        for lane in range(len(lane_end)):
            follows = start >= lane_end[lane] + gap
            clears_wrap = period is None or end + gap <= lane_first_start[lane] + period
            if follows and clears_wrap:
                lane_end[lane] = end
                lanes[index] = lane
                break
        else:
            if len(lane_end) < max_lanes:
                lane_end.append(end)
                lane_first_start.append(start)
                lanes[index] = len(lane_end) - 1
            else:
                lanes[index] = max_lanes - 1
                lane_end[-1] = max(lane_end[-1], end)
    return lanes


def spread(desired: Sequence[float], spacing: float, lower: float, upper: float) -> list[float]:
    """Move positions apart until neighbours are at least ``spacing`` apart.

    ``desired`` must be sorted ascending; the order is kept. Positions stay within
    ``[lower, upper]`` as long as there is room for all of them.
    """
    positions: list[float] = []
    floor = lower
    for value in desired:
        position = max(value, floor)
        positions.append(position)
        floor = position + spacing
    ceiling = upper
    for index in range(len(positions) - 1, -1, -1):
        positions[index] = min(positions[index], ceiling)
        ceiling = positions[index] - spacing
    return positions


def label_priorities(
    labels: Sequence[str], types: Sequence[str], extents: Sequence[tuple[float, float]]
) -> list[tuple[float, float, int] | None]:
    """How much each feature label deserves one of the lines beside a circular map.

    A map that labels everything labels nothing. pBR322 (J01749.1) carries fifteen
    unnamed ``misc_binding`` features of four bases, seven features called ``tet`` and
    four called ``bla``; written out they fill both sides of the circle and push the
    genes, the origin and the cut sites off it. So a label ranks by what it adds:

    * a feature with a name of its own first, the longest first;
    * a feature without a name but of a type that says something — the ``rep_origin``
      of pBR322 is one base long and carries no name at all — after the cut sites;
    * the same name again somewhere else after those: two ``loxP`` sites are two
      places and both are worth saying, but the first one has already named the place
      it is in;
    * last the features that have neither, which can only write ``misc_binding`` or
      ``old_sequence`` beside the circle.

    A name is never written twice over the same stretch: a gene, its CDS and its
    peptides are one thing seen four ways, and only the longest of them is labelled.
    Which one counts as the first of a name does not depend on the order in the file.
    A feature whose label is dropped is still drawn and still answers a click, it just
    goes without its name.

    Args:
        labels: the text each feature would show, which is its name where it has one
            and otherwise its type, as :attr:`Feature.label` falls back.
        types: the feature type, to tell a name from that fallback and to find the
            types that say nothing on their own (:data:`VAGUE_TYPES`).
        extents: ``(start, end)`` of each feature along the top strand, as
            :func:`top_strand_extent` gives them.

    Returns:
        A priority per feature, in input order, to be sorted ascending, or ``None``
        for a feature that should not be labelled at all. The tuples compare with
        those of cut sites (``LABEL_CUT``) and primer sites (``LABEL_PRIMER``).
    """
    priorities: list[tuple[float, float, int] | None] = [None] * len(labels)
    taken: dict[str, list[tuple[float, float]]] = {}
    # The longest first, so that the longest feature of a name is the one that keeps it.
    lengths = [end - start for start, end in extents]
    for index in sorted(range(len(labels)), key=lambda i: (-lengths[i], i)):
        label = labels[index]
        start, end = extents[index]
        places = taken.setdefault(label, [])
        if any(start < other_end and other_start < end for other_start, other_end in places):
            continue  # the same name already stands over this stretch
        again = bool(places)
        places.append((start, end))
        if label != types[index]:
            tier = LABEL_NAMED_AGAIN if again else LABEL_NAMED
        elif types[index] in VAGUE_TYPES:
            tier = LABEL_PLAIN
        else:
            tier = LABEL_UNNAMED_AGAIN if again else LABEL_UNNAMED
        priorities[index] = (tier, -float(lengths[index]), index)
    return priorities


def caption_width(radius: float, line_height: float, *, clearance: float | None = None) -> float:
    """How wide the two lines of name and length may be inside a circular map.

    The caption lies across the middle of the circle, two lines tall, so it may use the
    width of the circle at that height — unless a position number is written beside it,
    in which case ``clearance`` is how far from the middle the nearest of them stands
    and the caption stops short of it. Text that does not fit is left out rather than
    cut short: the header above the map says the same.
    """
    half = math.sqrt(max(radius * radius - (2 * line_height) ** 2, 0.0)) * 0.95
    if clearance is not None:
        half = min(half, clearance - 4)
    return max(0.0, 2 * half)


def place_in_rows(
    extents: Sequence[tuple[float, float]],
    priorities: Sequence[tuple],
    *,
    rows: int,
    gap: float = 0.0,
) -> list[int | None]:
    """Put items on a fixed number of rows so that items sharing a row do not overlap.

    Items are placed in order of ``priority`` (lowest first), each on the lowest row that
    has room. An item for which no row has room gets ``None`` and is left out.

    Returns:
        The row of each item, in input order.
    """
    placed: list[list[tuple[float, float]]] = [[] for _ in range(rows)]
    result: list[int | None] = [None] * len(extents)
    for index in sorted(range(len(extents)), key=lambda i: (priorities[i], i)):
        start, end = extents[index]
        for row, taken in enumerate(placed):
            if all(end + gap <= left or start >= right + gap for left, right in taken):
                taken.append((start, end))
                result[index] = row
                break
    return result


def has_direction(feature_type: str, strand: int | None) -> bool:
    """Whether an arrow head on a feature says something.

    The feature table of a sequence file has no way to leave the strand out: what has no
    direction is written on the forward strand like everything else. A type that says
    nothing on its own (:data:`VAGUE_TYPES`), such as the ``misc_feature`` of a multiple
    cloning site, is therefore drawn without a head there. On the reverse strand somebody
    wrote the direction down.
    """
    if strand is None:  # parts on both strands
        return False
    return strand < 0 or feature_type not in VAGUE_TYPES


def pack_lanes(
    extents: Sequence[tuple[float, float]],
    *,
    period: float | None = None,
    gap: float = 0.0,
    max_lanes: int = 6,
) -> list[int]:
    """Like :func:`assign_lanes`, but the longest items get the first lanes.

    What fills a lane is what there is most of, so the large features of a plasmid stay
    together on the circle and only the small ones that lie within them move aside.
    """
    order = sorted(
        range(len(extents)), key=lambda i: (extents[i][0] - extents[i][1], extents[i][0], i)
    )
    shifts = (0.0,) if period is None else (-period, 0.0, period)
    taken: list[list[tuple[float, float]]] = []
    lanes = [0] * len(extents)
    for index in order:
        start, end = extents[index]
        lane = next(
            (
                lane
                for lane, placed in enumerate(taken)
                if not any(
                    start + shift < other_end + gap and other_start < end + shift + gap
                    for other_start, other_end in placed
                    for shift in shifts
                )
            ),
            min(len(taken), max_lanes - 1),
        )
        if lane == len(taken):
            taken.append([])
        taken[lane].append((start, end))
        lanes[index] = lane
    return lanes


def spread_around(
    desired: Sequence[float], spacing: float, lower: float, upper: float
) -> list[float]:
    """Like :func:`spread`, but a crowd moves apart both ways from where it wants to be.

    The positions are those with the smallest sum of squared moves, found by pooling
    neighbours that would come too close (isotonic regression).
    """
    # How far each block of touching labels begins from the start, as a sum and a count.
    blocks: list[tuple[float, int]] = []
    for index, value in enumerate(desired):
        total, count = value - index * spacing, 1
        while blocks and blocks[-1][0] / blocks[-1][1] >= total / count:
            before, size = blocks.pop()
            total, count = total + before, count + size
        blocks.append((total, count))
    ceiling = max(lower, upper - (len(desired) - 1) * spacing)
    positions: list[float] = []
    for total, count in blocks:
        start = min(max(total / count, lower), ceiling)
        positions += [start + (len(positions) + i) * spacing for i in range(count)]
    return positions


def fill_gaps(
    placed: Sequence[float], extra: Sequence[float], spacing: float
) -> list[float | None]:
    """Where the labels that must not move anybody go: each of ``extra`` at its own
    position if that is free, otherwise nowhere (``None``)."""
    taken = list(placed)
    result: list[float | None] = []
    for position in extra:
        free = all(abs(position - other) >= spacing for other in taken)
        result.append(position if free else None)
        if free:
            taken.append(position)
    return result


def flag_rows(
    flags: Sequence[tuple[float, float, tuple]],
    *,
    rows: int,
    right: float,
    pole: float = 4.0,
    gap: float = 8.0,
    tries: int = 150,
) -> list[tuple[int, int] | None]:
    """Place labels like flags on poles above a line, so that no pole crosses a label.

    Every flag flies to the right of its pole, so of two flags that would overlap the left
    one has to fly higher. A flag that would run over ``right`` flies to the left instead.

    Args:
        flags: ``(x of the pole, width of the label, priority)``, the lowest priority
            first to be placed. A flag that finds no room is left out; after ``tries``
            flags the rest is not looked at, because a map has no room for more.
        rows: how many rows there are. Row 0 is the lowest.
        pole: the distance between a pole and its label.
        gap: free space required between two labels.

    Returns:
        ``(row, side)`` per flag, the side 1 for right and -1 for left, or ``None``.
    """
    sides = [-1 if x + pole + width > right else 1 for x, width, _ in flags]
    extents = [
        (x - 2, x + pole + width + gap) if side > 0 else (x - pole - width - gap, x + 2)
        for (x, width, _), side in zip(flags, sides, strict=True)
    ]

    def assign(chosen: list[int]) -> dict[int, int] | None:
        placed: dict[int, int] = {}
        left_side: list[int] = []
        # Of the flags that fly to the left, the right one of two has to fly higher.
        for i in sorted((i for i in chosen if sides[i] < 0), key=lambda i: flags[i][0]):
            row = 1 + max((placed[j] for j in left_side if flags[j][0] > extents[i][0]), default=-1)
            if row >= rows:
                return None
            placed[i] = row
            left_side.append(i)
        right_side: list[int] = []  # from right to left
        for i in sorted((i for i in chosen if sides[i] > 0), key=lambda i: -flags[i][0]):
            x, (start, end) = flags[i][0], extents[i]
            row = 0
            for j in reversed(right_side):
                if flags[j][0] >= end:
                    break
                row = max(row, placed[j] + 1)
            while row < rows and any(
                (placed[j] == row and start < extents[j][1] and extents[j][0] < end)
                or (placed[j] > row and start < flags[j][0] < end)
                or (placed[j] < row and extents[j][0] < x < extents[j][1])
                for j in left_side
            ):
                row += 1
            if row >= rows:
                return None
            placed[i] = row
            right_side.append(i)
        return placed

    chosen: list[int] = []
    best: dict[int, int] = {}
    if rows > 0:
        for index in sorted(range(len(flags)), key=lambda i: (flags[i][2], i))[:tries]:
            placed = assign([*chosen, index])
            if placed is not None:
                chosen.append(index)
                best = placed
    return [(best[i], sides[i]) if i in best else None for i in range(len(flags))]
