"""Angles of the circular map and the bases they stand for (gui/map_layout.py, no Qt)."""

from __future__ import annotations

import pytest

from gui.map_layout import angle_at_base, base_at_angle, span_location


def test_angle_at_base_runs_clockwise_from_twelve() -> None:
    assert angle_at_base(0, 4361) == 0
    assert angle_at_base(1000, 4000) == pytest.approx(90)
    assert angle_at_base(4000, 4000) == pytest.approx(360)


@pytest.mark.parametrize("length", [1, 7, 120, 4361, 200_000])
def test_base_at_angle_round_trips(length: int) -> None:
    for base in {0, 1, length // 3, length // 2, length - 1}:
        if 0 <= base < length:
            assert base_at_angle(angle_at_base(base, length), length) == base


def test_base_at_angle_wraps_and_rounds() -> None:
    # A full turn is the origin again; angles outside 0..360 come round.
    assert base_at_angle(360, 4361) == 0
    assert base_at_angle(-90, 4000) == 3000
    assert base_at_angle(450, 4000) == 1000
    # Between two bases, the nearer boundary.
    assert base_at_angle(angle_at_base(10, 100) + 0.4 * 3.6, 100) == 10
    assert base_at_angle(angle_at_base(10, 100) + 0.6 * 3.6, 100) == 11


def test_span_location_across_the_origin() -> None:
    from core.model import Location, Segment

    two = Location((Segment(4300, 4361), Segment(0, 100)))
    assert span_location(4300, 161, 4361, circular=True) == two
    assert span_location(100, -121, 4361, circular=True) == Location(
        (Segment(4340, 4361), Segment(0, 100))
    )
    assert span_location(10, 20, 4361, circular=True) == Location.simple(10, 30)
    # Never more than once round.
    assert span_location(10, 9000, 100, circular=True).length == 100
    # On a line, cut to the sequence.
    assert span_location(90, 30, 100, circular=False) == Location.simple(90, 100)
    assert span_location(10, -30, 100, circular=False) == Location.simple(0, 10)
