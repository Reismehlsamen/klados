"""Layout arithmetic of the map and the sequence view. No Qt involved."""

from __future__ import annotations

import math
import random
from itertools import pairwise, permutations, product
from pathlib import Path

import pytest

from core.io import read_file
from core.model import Location, Segment, Strand
from gui.map_layout import (
    LABEL_CUT,
    LABEL_NAMED,
    LABEL_NAMED_AGAIN,
    LABEL_PLAIN,
    LABEL_UNNAMED,
    LABEL_UNNAMED_AGAIN,
    assign_lanes,
    caption_width,
    fill_gaps,
    flag_rows,
    has_direction,
    label_priorities,
    nice_step,
    pack_lanes,
    place_in_rows,
    spread,
    spread_around,
    tick_values,
    top_strand_extent,
)
from gui.sequence_layout import (
    Bar,
    CutMark,
    Metrics,
    SequenceLayout,
    _place_names,
    bases_per_row,
    paginate,
)

# --------------------------------------------------------------------------- map


@pytest.mark.parametrize(
    ("length", "target", "expected"),
    [
        (0, 10, 1),
        (3, 10, 1),
        (120, 11, 20),
        (1000, 10, 100),
        (5400, 10, 1000),
        (5400, 12, 500),
        (200_000, 10, 20_000),
    ],
)
def test_nice_step(length: int, target: int, expected: int) -> None:
    assert nice_step(length, target) == expected


def test_tick_values() -> None:
    assert tick_values(120, 20, circular=False) == [1, 20, 40, 60, 80, 100, 120]
    # on a circle the last tick would sit on top of position 1
    assert tick_values(120, 20, circular=True) == [1, 20, 40, 60, 80, 100]
    assert tick_values(5400, 1000, circular=True) == [1, 1000, 2000, 3000, 4000, 5000]
    assert tick_values(5, 1, circular=False) == [1, 2, 3, 4, 5]
    assert tick_values(0, 10, circular=True) == []


@pytest.mark.parametrize(
    ("location", "expected"),
    [
        (Location.simple(10, 40), (10, 40)),
        (Location.simple(50, 80, Strand.REVERSE), (50, 80)),
        (Location.simple(60, 60), (60, 60)),
        (Location((Segment(110, 120), Segment(0, 10))), (110, 130)),
        (
            Location((Segment(0, 6, Strand.REVERSE), Segment(114, 120, Strand.REVERSE))),
            (114, 126),
        ),
        (Location((Segment(0, 3), Segment(6, 9))), (0, 9)),
    ],
)
def test_top_strand_extent(location: Location, expected: tuple[int, int]) -> None:
    assert top_strand_extent(location, 120) == expected


def test_assign_lanes_keeps_overlapping_items_apart() -> None:
    assert assign_lanes([(0, 10), (20, 30), (40, 50)]) == [0, 0, 0]
    assert assign_lanes([(0, 10), (5, 15)]) == [0, 1]
    assert assign_lanes([(0, 10), (0, 10), (0, 10)]) == [0, 1, 2]
    # the result is in input order, whatever order the items come in
    assert assign_lanes([(40, 50), (5, 15), (0, 10)]) == [0, 1, 0]
    # touching items share a lane unless a gap is asked for
    assert assign_lanes([(0, 10), (10, 20)]) == [0, 0]
    assert assign_lanes([(0, 10), (10, 20)], gap=2) == [0, 1]
    assert assign_lanes([]) == []


def test_assign_lanes_longer_item_first_on_equal_start() -> None:
    assert assign_lanes([(0, 5), (0, 50)]) == [1, 0]


def test_assign_lanes_on_a_circle() -> None:
    # (110, 130) wraps around a circle of 120 and collides with the item at its start
    assert assign_lanes([(0, 10), (110, 130)], period=120) == [0, 1]
    assert assign_lanes([(15, 25), (110, 130)], period=120) == [0, 0]
    # the gap also applies across the origin
    assert assign_lanes([(0, 10), (100, 119)], period=120, gap=2) == [0, 1]
    # an item going all the way round shares its lane with nothing
    assert assign_lanes([(0, 120), (30, 40), (50, 60)], period=120) == [0, 1, 1]


def test_assign_lanes_overflow_goes_to_the_last_lane() -> None:
    assert assign_lanes([(0, 10)] * 4, max_lanes=2) == [0, 1, 1, 1]


def test_spread() -> None:
    assert spread([10, 11, 12], 5, 0, 100) == [10, 15, 20]
    assert spread([95, 96, 97], 5, 0, 100) == [90, 95, 100]
    assert spread([-5, 0], 5, 0, 100) == [0, 5]
    assert spread([10, 50, 90], 5, 0, 100) == [10, 50, 90]
    assert spread([], 5, 0, 100) == []


def test_spread_around_moves_a_crowd_both_ways() -> None:
    assert spread_around([10, 10, 10], 5, 0, 100) == [5, 10, 15]
    assert spread_around([10, 50, 90], 5, 0, 100) == [10, 50, 90]
    # the crowd at 20 does not move the label at 60
    assert spread_around([20, 20, 60], 10, 0, 100) == [15, 25, 60]
    # two crowds that meet become one
    assert spread_around([20, 20, 28, 28], 10, 0, 100) == [9, 19, 29, 39]
    assert spread_around([1, 2], 5, 0, 100) == [0, 5]
    assert spread_around([99, 100], 5, 0, 100) == [95, 100]
    assert spread_around([], 5, 0, 100) == []


def test_spread_around_moves_as_little_as_possible() -> None:
    """Against a search over all positions on a grid."""
    generator = random.Random(4)
    for _ in range(40):
        desired = sorted(generator.randrange(0, 13) for _ in range(3))
        found = spread_around(desired, 3, 0, 12)
        assert all(b - a >= 3 - 1e-9 for a, b in pairwise(found))
        assert found[0] >= -1e-9 and found[-1] <= 12 + 1e-9
        cost = sum((a - b) ** 2 for a, b in zip(found, desired, strict=True))
        grid = [step / 4 for step in range(49)]
        best = min(
            sum((a - b) ** 2 for a, b in zip(at, desired, strict=True))
            for at in product(grid, repeat=3)
            if at[1] - at[0] >= 3 and at[2] - at[1] >= 3
        )
        assert cost <= best + 1e-9


def test_fill_gaps_moves_nobody() -> None:
    assert fill_gaps([10, 30], [15, 20, 21, 50], 10) == [None, 20, None, 50]
    assert fill_gaps([], [5], 10) == [5]


def test_pack_lanes_puts_the_longest_on_the_first_lane() -> None:
    assert pack_lanes([(0, 10), (10, 20)]) == [0, 0]  # neighbours share a lane
    assert pack_lanes([(0, 10), (10, 20)], gap=2) == [0, 1]
    assert pack_lanes([(0, 10), (5, 100)]) == [1, 0]
    assert pack_lanes([(0, 30), (10, 20), (12, 14)]) == [0, 1, 2]
    assert pack_lanes([]) == []
    assert pack_lanes([(0, 10)] * 4, max_lanes=2) == [0, 1, 1, 1]


def test_pack_lanes_on_a_circle() -> None:
    assert pack_lanes([(0, 10), (110, 130)], period=120) == [1, 0]
    assert pack_lanes([(15, 25), (110, 130)], period=120) == [0, 0]
    assert pack_lanes([(0, 10), (100, 119)], period=120, gap=2) == [1, 0]
    assert pack_lanes([(0, 120), (30, 40), (50, 60)], period=120) == [0, 1, 1]


def test_arrow_heads_only_where_the_direction_means_something() -> None:
    assert has_direction("CDS", 1) and has_direction("CDS", -1)
    assert not has_direction("misc_feature", 1)
    assert has_direction("misc_feature", -1)
    assert not has_direction("CDS", None)


def test_flag_rows() -> None:
    # far apart: all on the lowest row, flying to the right
    assert flag_rows([(0, 20, (0,)), (100, 20, (0,))], rows=3, right=200) == [(0, 1), (0, 1)]
    # close together: the left one flies higher, whatever its priority
    assert flag_rows([(0, 20, (1,)), (10, 20, (0,))], rows=3, right=200) == [(1, 1), (0, 1)]
    # no room for a second row: the one with the lower priority goes
    assert flag_rows([(0, 20, (1,)), (10, 20, (0,))], rows=1, right=200) == [None, (0, 1)]
    # at the right edge flags fly to the left, and the right one flies higher
    assert flag_rows([(90, 20, (0,)), (95, 20, (0,))], rows=3, right=100) == [(0, -1), (1, -1)]
    assert flag_rows([(0, 20, (0,))], rows=0, right=200) == [None]
    assert flag_rows([], rows=3, right=200) == []


def test_no_pole_runs_through_a_flag() -> None:
    generator = random.Random(11)
    for _ in range(60):
        flags = [
            (generator.uniform(0, 400), generator.uniform(20, 90), (generator.random(),))
            for _ in range(generator.randrange(1, 40))
        ]
        rows = flag_rows(flags, rows=6, right=400)
        assert any(rows)
        boxes = []
        for (x, width, _), place in zip(flags, rows, strict=True):
            if place is not None:
                row, side = place
                assert 0 <= row < 6
                left = x + 4 if side > 0 else x - 4 - width
                assert left + width <= 400
                boxes.append((row, left, left + width, x))
        for (row, left, right, x), (other_row, other_left, other_right, other_x) in permutations(
            boxes, 2
        ):
            if row == other_row:
                assert right < other_left or other_right < left
            if other_row >= row:
                assert not left < other_x < right
            assert x != other_x or row != other_row


def test_label_priorities_rank_names_before_bare_types() -> None:
    priorities = label_priorities(
        ["bla", "misc_binding", "ori"],
        ["CDS", "misc_binding", "rep_origin"],
        [(100, 961), (1500, 1504), (2000, 2589)],
    )
    assert priorities[0][0] == LABEL_NAMED
    assert priorities[2][0] == LABEL_NAMED
    assert priorities[1][0] == LABEL_PLAIN
    # Among names the longest feature comes first, and every name beats a cut site.
    assert priorities[0] < priorities[2] < (LABEL_CUT, 1, 0) < priorities[1]


def test_label_priorities_keep_an_unnamed_feature_whose_type_says_something() -> None:
    # The rep_origin of pBR322 is one base long and carries no name of its own.
    priorities = label_priorities(["rep_origin"], ["rep_origin"], [(2534, 2535)])
    assert priorities[0][0] == LABEL_UNNAMED
    assert (LABEL_CUT, 1, 0) < priorities[0] < (LABEL_PLAIN, 0.0, 0)


def test_label_priorities_write_a_name_once_over_one_stretch() -> None:
    # pBR322 carries the gene, its CDS and two peptides, all called bla over the same
    # stretch; the file lists the shortest first. Only the longest is labelled.
    types = ["sig_peptide", "CDS", "mat_peptide"]
    priorities = label_priorities(["bla"] * 3, types, [(100, 169), (100, 961), (169, 958)])
    assert priorities == [None, (LABEL_NAMED, -861.0, 1), None]


def test_label_priorities_keep_the_same_name_in_another_place() -> None:
    # Two loxP sites are two places, and the map has to show both.
    priorities = label_priorities(["loxP"] * 2, ["protein_bind"] * 2, [(100, 134), (3000, 3034)])
    assert priorities[0][0] == LABEL_NAMED
    assert priorities[1][0] == LABEL_NAMED_AGAIN


def test_label_priorities_push_repeated_types_back() -> None:
    telling = label_priorities(["promoter"] * 3, ["promoter"] * 3, [(0, 4), (50, 54), (90, 99)])
    assert [p[0] for p in telling] == [LABEL_UNNAMED_AGAIN, LABEL_UNNAMED_AGAIN, LABEL_UNNAMED]
    # Features with neither a name nor a telling type all share the last rank.
    plain = label_priorities(
        ["misc_binding"] * 3, ["misc_binding"] * 3, [(0, 4), (50, 54), (90, 99)]
    )
    assert [p[0] for p in plain] == [LABEL_PLAIN] * 3


def test_label_priorities_of_pbr322_leave_room_for_what_matters(reference_dir: Path) -> None:
    """The real entry: the fifteen unnamed binding sites must not crowd out the genes."""
    record = read_file(reference_dir / "pBR322_J01749.1.gb").records[0]
    features = [f for f in record.features if f.type != "source"]
    priorities = label_priorities(
        [f.label for f in features],
        [f.type for f in features],
        [top_strand_extent(f.location, len(record)) for f in features],
    )
    labelled = [i for i, p in enumerate(priorities) if p is not None]
    order = sorted(labelled, key=lambda i: priorities[i])
    first = [features[i].label for i in order if priorities[i][0] == LABEL_NAMED]
    # What the map labels first: every name once, the longest feature of it, no bare
    # types. The genes and the ROP protein are in.
    assert first[:3] == ["tet", "bla", "ROP protein"]
    assert len(first) == len(set(first))
    assert "Shine-Dalgarno sequence" in first
    assert all(features[i].label != features[i].type for i in order if priorities[i][0] == 0)
    # tet and bla are each named once, although the file carries seven and four of them.
    written = [features[i].label for i in order]
    assert written.count("tet") == 1 and written.count("bla") == 1
    # The origin has no name but keeps its label ahead of the nameless rest.
    origin = next(priorities[i] for i, f in enumerate(features) if f.type == "rep_origin")
    assert origin[0] == LABEL_UNNAMED
    # The unnamed binding sites that are left rank behind every cut site, however rare.
    binding = [priorities[i] for i, f in enumerate(features) if f.type == "misc_binding"]
    kept = [p for p in binding if p is not None]
    assert kept and min(kept) > (LABEL_CUT, 1000.0, 0) and min(kept) > origin


def test_caption_width_stays_clear_of_the_position_numbers() -> None:
    # With nothing beside it the caption may use the chord of the circle at its height.
    chord = 2 * math.sqrt(100**2 - 32**2) * 0.95
    assert caption_width(100, 16) == pytest.approx(chord)
    # A number 40 from the middle leaves the caption 2 * (40 - 4).
    assert caption_width(100, 16, clearance=40) == pytest.approx(72)
    # A number further out than the circle itself does not make the caption wider.
    assert caption_width(100, 16, clearance=200) == pytest.approx(chord)
    # A circle too small for two lines of text gets no caption at all.
    assert caption_width(30, 16) == 0.0
    assert caption_width(100, 16, clearance=3) == 0.0


# --------------------------------------------------------------------------- sequence

METRICS = Metrics(char_width=10, line_height=20, bar_height=16, gutter_width=50)


def test_bases_per_row_uses_whole_blocks() -> None:
    # 600 wide: 540 left after gutter and margin, a block of ten takes 110
    assert bases_per_row(600, METRICS) == 40
    assert bases_per_row(609, METRICS) == 40
    assert bases_per_row(610, METRICS) == 50
    assert bases_per_row(100, METRICS) == 10
    assert bases_per_row(0, METRICS) == 10


@pytest.fixture
def layout() -> SequenceLayout:
    features = [
        (0, Location.simple(10, 40)),
        (1, Location((Segment(0, 6, Strand.REVERSE), Segment(109, 115, Strand.REVERSE)))),
        (2, Location.simple(55, 65)),
        (3, Location.simple(60, 60)),
    ]
    return SequenceLayout(115, features, 60, METRICS)


def test_rows(layout: SequenceLayout) -> None:
    assert layout.row_count == 2
    assert (layout.row_start(0), layout.row_length(0)) == (0, 60)
    assert (layout.row_start(1), layout.row_length(1)) == (60, 55)
    assert [layout.row_of(p) for p in (0, 59, 60, 114, 115)] == [0, 0, 1, 1, 1]


def test_features_are_cut_into_bars_per_row(layout: SequenceLayout) -> None:
    assert layout.bars(0) == (
        Bar(0, 10, 40, lane=0, tip=1),  # forward: 3' end on the right
        Bar(1, 0, 6, lane=0, tip=0),  # reverse feature across the origin: its 5' part
        Bar(2, 55, 60, lane=0, tip=0),  # continues in the next row
    )
    assert layout.bars(1) == (
        # A reverse feature is read from high to low coordinates, so its 3' end is the
        # left end of the part before the origin.
        Bar(1, 109, 115, lane=0, tip=-1),
        Bar(2, 60, 65, lane=1, tip=1),
        Bar(3, 60, 60, lane=0, tip=0),  # site between bases 60 and 61
    )


def test_reverse_feature_points_left_at_its_lowest_coordinate() -> None:
    reverse = SequenceLayout(120, [(0, Location.simple(50, 80, Strand.REVERSE))], 60, METRICS)
    assert reverse.bars(0) == (Bar(0, 50, 60, lane=0, tip=-1),)
    assert reverse.bars(1) == (Bar(0, 60, 80, lane=0, tip=0),)


def test_row_heights_depend_on_the_number_of_lanes(layout: SequenceLayout) -> None:
    # padding 8 + two strands 40 + bars (4 + lanes * 19) + padding 10
    assert layout.row_height(0) == 81
    assert layout.row_height(1) == 100
    assert layout.row_top(1) == 81
    assert layout.total_height == 181
    assert [layout.row_at(y) for y in (-5, 0, 80.9, 81, 1000)] == [0, 0, 0, 1, 1]

    empty = SequenceLayout(60, [], 60, METRICS)
    assert empty.row_height(0) == 58
    single = SequenceLayout(60, [], 60, Metrics(10, 20, 16, 50, strands=1))
    assert single.row_height(0) == 38


def test_horizontal_positions_leave_a_gap_between_blocks(layout: SequenceLayout) -> None:
    assert [layout.x_of(offset) for offset in (0, 9, 10, 59)] == [50, 140, 160, 690]


def test_bar_geometry(layout: SequenceLayout) -> None:
    assert layout.bar_rect(0, layout.bars(0)[0]) == (160, 52, 480, 68)
    # second lane of the second row
    assert layout.bar_rect(1, layout.bars(1)[1]) == (50, 81 + 52 + 19, 100, 81 + 68 + 19)
    # a site is a thin marker on the boundary before its base
    assert layout.bar_rect(1, layout.bars(1)[2]) == (48.5, 81 + 52, 51.5, 81 + 68)


def test_hit_testing(layout: SequenceLayout) -> None:
    assert layout.bar_at(300, 60) == layout.bars(0)[0]
    assert layout.bar_at(300, 20) is None
    assert layout.bar_at(520, 60) is None

    strands_row_0, strands_row_1 = 20, 81 + 20
    assert layout.base_at(55, strands_row_0) == 0
    assert layout.base_at(165, strands_row_0) == 10
    assert layout.base_at(155, strands_row_0) == 9  # in the gap after the first block
    assert layout.base_at(55, strands_row_1) == 60
    assert layout.base_at(645, strands_row_1) == 114
    assert layout.base_at(55, 2) is None  # above the strands
    assert layout.base_at(55, 60) is None  # on the feature bars
    assert layout.base_at(20, strands_row_0) is None  # in the gutter
    assert layout.base_at(660, strands_row_1) is None  # past the end of the last row

    # while dragging, the nearest base counts
    assert layout.nearest_base(660, strands_row_1) == 114
    assert layout.nearest_base(20, strands_row_0) == 0
    # column 25 of the last row: third block starts at column 22, so offset 23
    assert layout.nearest_base(300, 5000) == 60 + 23


def test_empty_sequence() -> None:
    empty = SequenceLayout(0, [], 60, METRICS)
    assert empty.row_count == 1
    assert empty.row_length(0) == 0
    assert empty.base_at(55, 20) is None
    assert empty.nearest_base(55, 20) == 0


# --------------------------------------------------------------------------- pages


def test_pages_hold_whole_rows() -> None:
    # Ten rows without features, 58 high each (see above).
    rows = SequenceLayout(600, [], 60, METRICS)
    assert paginate(rows, 200) == [range(0, 3), range(3, 6), range(6, 9), range(9, 10)]
    # Three rows fill 174 exactly; a little less and only two fit.
    assert paginate(rows, 174) == [range(0, 3), range(3, 6), range(6, 9), range(9, 10)]
    assert paginate(rows, 173.9)[0] == range(0, 2)
    assert paginate(rows, 10_000) == [range(0, 10)]


def test_a_row_taller_than_a_page_gets_a_page_of_its_own() -> None:
    # Eight overlapping features in the second row: 58 + 4 + 8 * 19 = 214 high.
    features = [(index, Location.simple(60 + index, 120)) for index in range(8)]
    rows = SequenceLayout(240, features, 60, METRICS)
    assert [rows.row_height(row) for row in range(4)] == [58, 214, 58, 58]
    assert paginate(rows, 150) == [range(0, 1), range(1, 2), range(2, 4)]


def test_an_empty_sequence_still_prints_one_page() -> None:
    assert paginate(SequenceLayout(0, [], 60, METRICS), 100) == [range(0, 1)]


# ------------------------------------------------------------------ cut names, kept after edits

CUT_METRICS = Metrics(10, 20, 16, 50, cut_label_height=14)


def _random_marks(rng: random.Random, length: int, count: int) -> list[CutMark]:
    marks = []
    for top in sorted(rng.randrange(length + 1) for _ in range(count)):
        overhang = rng.choice((0, 4, -4))
        bottom = min(max(top + overhang, 0), length)
        width = rng.choice((22.0, 38.5, 61.0))
        marks.append(CutMark(len(marks), top, bottom, abs(bottom - top), width))
    return marks


def _rows(layout: SequenceLayout) -> list[tuple]:
    return [
        (
            layout.row_top(row),
            layout.bars(row),
            layout.cut_marks(row),
            layout.cut_labels(row),
            layout.strands_top(row),
        )
        for row in range(layout.row_count)
    ]


def test_enzyme_names_go_where_place_in_rows_puts_them() -> None:
    rng = random.Random(5)
    for _ in range(300):
        lefts = [rng.choice((0.0, 6.0, 10.5, 20.0)) + rng.randrange(40) * 10 for _ in range(12)]
        widths = [rng.choice((0.5, 22.0, 38.5, 61.0)) for _ in lefts]
        extents = [(left, left + width) for left, width in zip(lefts, widths, strict=True)]
        expected = place_in_rows(extents, [(left,) for left in lefts], rows=6, gap=6.0)
        assert list(_place_names(lefts, widths)) == expected


def test_a_layout_after_an_edit_is_the_same_as_one_made_afresh() -> None:
    rng = random.Random(9)
    for _ in range(40):
        length = rng.randrange(300, 3000)
        before = _random_marks(rng, length, rng.randrange(20, 300))
        old = SequenceLayout(length, [], 60, CUT_METRICS, before)
        for row in range(old.row_count):
            old.cut_labels(row)  # some made, as by painting
        # An edit keeps the marks in front of it and moves those behind.
        kept = rng.randrange(len(before) + 1)
        delta = rng.randrange(-5, 6)
        moved = [
            CutMark(m.cut_index, m.top + delta, m.bottom + delta, m.overhang, m.label_width)
            for m in before[kept:]
            if m.top + delta >= 0 and m.bottom + delta >= 0
        ]
        new_length = max(length + delta, 1)
        after = [*before[:kept], *(m for m in moved if max(m.top, m.bottom) <= new_length)]
        reused = SequenceLayout(new_length, [], 60, CUT_METRICS, after, previous=old)
        fresh = SequenceLayout(new_length, [], 60, CUT_METRICS, after)
        assert reused.total_height == fresh.total_height
        assert _rows(reused) == _rows(fresh)


def test_rows_in_front_of_an_edit_keep_their_names() -> None:
    rng = random.Random(2)
    marks = _random_marks(rng, 1200, 120)
    old = SequenceLayout(1200, [], 60, CUT_METRICS, marks)
    first = old.cut_labels(0)
    changed = [*marks[:-1], CutMark(119, 1190, 1190, 0, 22.0)]
    new = SequenceLayout(1200, [], 60, CUT_METRICS, changed, previous=old)
    assert new.cut_labels(0) is first
    # Other metrics: nothing is taken over.
    other = SequenceLayout(1200, [], 60, Metrics(11, 20, 16, 50, cut_label_height=14), changed)
    assert SequenceLayout(1200, [], 60, other.metrics, changed, previous=old).cut_labels(
        0
    ) == other.cut_labels(0)
