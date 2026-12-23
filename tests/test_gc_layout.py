"""The geometry of the GC curve, straight from gui/gc_layout.py (no Qt)."""

from __future__ import annotations

import pytest

from core.analysis.gc import gc_profile
from gui.gc_layout import axis_range, layout_curve


def _profile(fractions, *, length=1000, window=100, step=10, circular=False):
    """A profile with the fractions given, bypassing the sequence."""
    from core.analysis.gc import GcProfile

    return GcProfile(
        length=length,
        circular=circular,
        window=window,
        step=step,
        fractions=tuple(fractions),
        overall=0.5,
        ignored=0,
    )


# --- the axis ---------------------------------------------------------------------------


def test_axis_is_rounded_out_to_tenths() -> None:
    assert axis_range((0.42, 0.58)) == (0.4, 0.6)
    assert axis_range((0.31, 0.77)) == (0.3, 0.8)


def test_the_axis_holds_the_whole_curve() -> None:
    # 0.45 - 0.35 is a hair under 0.1 in binary: rounded down it would cut the top off.
    assert axis_range((0.16, 0.71)) == (0.1, 0.8)
    for low, high in ((0.16, 0.71), (0.0, 1.0), (0.33, 0.34), (0.49, 0.51)):
        bottom, top = axis_range((low, high))
        assert bottom <= low and high <= top


def test_a_flat_curve_keeps_a_span_of_twenty_points() -> None:
    low, high = axis_range((0.5, 0.5, 0.5))
    assert (low, high) == (0.4, 0.6)


def test_the_axis_stays_inside_zero_and_one() -> None:
    assert axis_range((0.0, 0.05)) == (0.0, 0.2)
    assert axis_range((0.98, 1.0)) == (0.8, 1.0)


def test_an_axis_without_any_value() -> None:
    assert axis_range(()) == (0.4, 0.6)
    assert axis_range((None, None)) == (0.4, 0.6)


# --- the curve --------------------------------------------------------------------------


def test_one_column_per_point_while_there_is_room() -> None:
    layout = layout_curve(_profile([0.4, 0.5, 0.6]), width=300, height=100)
    (run,) = layout.runs
    assert len(run) == 3
    assert all(column.low == column.high for column in run)
    assert [column.high for column in run] == [0.4, 0.5, 0.6]


def test_columns_keep_the_extremes_when_points_outnumber_pixels() -> None:
    fractions = [0.5 + (0.3 if index == 500 else 0.0) for index in range(1000)]
    profile = _profile(fractions, length=10_000, window=100, step=10)
    layout = layout_curve(profile, width=100, height=100)
    (run,) = layout.runs
    assert len(run) <= 100
    assert max(column.high for column in run) == pytest.approx(0.8)
    assert min(column.low for column in run) == pytest.approx(0.5)


def test_a_gap_breaks_the_curve_in_two() -> None:
    layout = layout_curve(_profile([0.4, 0.5, None, 0.6, 0.7]), width=500, height=100)
    assert [[column.high for column in run] for run in layout.runs] == [[0.4, 0.5], [0.6, 0.7]]


def test_a_column_is_a_gap_only_when_it_holds_no_value_at_all() -> None:
    fractions = [None if index % 2 else 0.5 for index in range(40)]
    layout = layout_curve(_profile(fractions, length=400, window=20, step=10), width=20, height=50)
    assert len(layout.runs) == 1


def test_nothing_to_draw() -> None:
    layout = layout_curve(_profile([]), width=200, height=100)
    assert layout.runs == ()


# --- reading a position off the curve ---------------------------------------------------


def test_position_and_x_are_each_other() -> None:
    profile = _profile([0.5] * 100, length=1000)
    layout = layout_curve(profile, width=500, height=100)
    assert layout.x_at_position(0) == 0.0
    assert layout.x_at_position(500) == pytest.approx(layout.width * 0.5)
    for position in (0, 1, 250, 999):
        assert layout.position_at_x(layout.x_at_position(position)) == position


def test_a_position_outside_the_molecule_is_pulled_back_in() -> None:
    layout = layout_curve(_profile([0.5] * 10, length=1000), width=100, height=50)
    assert layout.position_at_x(-20.0) == 0
    assert layout.position_at_x(1000.0) == 999


def test_the_point_under_the_pointer_is_the_nearest_one() -> None:
    record_length = 1000
    profile = gc_profile("ACGT" * (record_length // 4), circular=True, window=100, step=100)
    layout = layout_curve(profile, width=1000, height=100)
    for index in range(len(profile.fractions)):
        x = layout.x_at_position(profile.center(index))
        assert layout.point_at_x(x) == index


def test_the_y_of_a_fraction_runs_from_the_bottom_up() -> None:
    layout = layout_curve(_profile([0.4, 0.6]), width=100, height=200)
    assert layout.y_of(0.6) == 0.0
    assert layout.y_of(0.4) == 200.0
    assert layout.y_of(0.5) == pytest.approx(100.0)


# --- the scales -------------------------------------------------------------------------


def test_the_grid_runs_in_tenths_over_the_axis() -> None:
    layout = layout_curve(_profile([0.31, 0.77]), width=100, height=100)
    assert layout.grid == (0.3, 0.4, 0.5, 0.6, 0.7, 0.8)


def test_the_ticks_are_those_of_the_maps() -> None:
    from gui.map_layout import nice_step, tick_values

    profile = _profile([0.5] * 10, length=4361, circular=True)
    layout = layout_curve(profile, width=800, height=100)
    assert layout.ticks == tuple(tick_values(4361, nice_step(4361, 8), circular=True))
