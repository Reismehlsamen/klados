"""Selecting a range of bases on the map: by dragging and with the keyboard."""

from __future__ import annotations

import random

import pytest
from PySide6.QtCore import QEvent, QPointF, Qt
from PySide6.QtGui import QKeyEvent, QMouseEvent
from PySide6.QtWidgets import QApplication

from core.model import Location, SequenceRecord, Topology
from gui.map_view import MapMode, MapWidget
from gui.selection import Selection

LEFT = Qt.MouseButton.LeftButton


def _record(length: int, topology: Topology = Topology.CIRCULAR) -> SequenceRecord:
    bases = random.Random(length).choices("ACGT", k=length)
    return SequenceRecord("plain", "".join(bases), topology)


@pytest.fixture
def map_widget(qapp):
    selection = Selection()
    widget = MapWidget(selection)
    widget.resize(600, 600)
    widget.set_record(_record(4361))
    yield widget
    widget.deleteLater()


def _mouse(widget, kind, point: QPointF, buttons, modifiers=Qt.KeyboardModifier.NoModifier):
    event = QMouseEvent(kind, point, widget.mapToGlobal(point), LEFT, buttons, modifiers)
    QApplication.sendEvent(widget, event)


def _drag(widget, bases: list[int], modifiers=Qt.KeyboardModifier.NoModifier) -> None:
    points = [widget.point_at_base(base) for base in bases]
    _mouse(widget, QEvent.Type.MouseButtonPress, points[0], LEFT, modifiers)
    for point in points[1:]:
        _mouse(widget, QEvent.Type.MouseMove, point, LEFT, modifiers)
    _mouse(widget, QEvent.Type.MouseButtonRelease, points[-1], Qt.MouseButton.NoButton)


def _segments(selection: Selection) -> list[tuple[int, int]]:
    location = selection.location
    assert location is not None
    return [(s.start, s.end) for s in location.on_top_strand().segments]


def _key(widget, key: Qt.Key, modifiers=Qt.KeyboardModifier.NoModifier) -> None:
    QApplication.sendEvent(widget, QKeyEvent(QEvent.Type.KeyPress, key, modifiers))


def test_base_at_finds_the_base_under_the_pointer(map_widget) -> None:
    for base in (0, 100, 2000, 4300):
        assert map_widget.base_at(map_widget.point_at_base(base)) == base
    map_widget.set_mode(MapMode.LINEAR)
    for base in (0, 100, 2000, 4300, 4361):
        assert map_widget.base_at(map_widget.point_at_base(base)) == base


def test_drag_across_origin_gives_two_segments(map_widget) -> None:
    _drag(map_widget, [4300, 4330, 4360, 30, 100])
    assert _segments(map_widget._selection) == [(4300, 4361), (0, 100)]
    assert map_widget._selection.feature_index is None
    # Dragged back the other way, the range runs anticlockwise from where it began.
    _drag(map_widget, [100, 60, 10, 4340])
    assert _segments(map_widget._selection) == [(4340, 4361), (0, 100)]


def test_linear_drag_selects_range(map_widget) -> None:
    map_widget.set_mode(MapMode.LINEAR)
    _drag(map_widget, [2000, 2500, 3000])
    assert map_widget._selection.location == Location.simple(2000, 3000)
    _drag(map_widget, [900, 400, 100])
    assert map_widget._selection.location == Location.simple(100, 900)


def test_drag_from_a_feature_needs_shift(qapp, reference_dir) -> None:
    from core.io import read_file

    record = read_file(reference_dir / "synthetic_circular.gb").records[0]
    selection = Selection()
    widget = MapWidget(selection)
    widget.resize(600, 600)
    widget.set_record(record)
    rev_a = 3  # gene 51..80
    start = widget.feature_anchor(rev_a)
    end = widget.point_at_base(100)
    shift = Qt.KeyboardModifier.ShiftModifier
    for modifiers in (Qt.KeyboardModifier.NoModifier, shift):
        _mouse(widget, QEvent.Type.MouseButtonPress, start, LEFT, modifiers)
        _mouse(widget, QEvent.Type.MouseMove, end, LEFT, modifiers)
        _mouse(widget, QEvent.Type.MouseButtonRelease, end, Qt.MouseButton.NoButton)
        if modifiers == shift:
            assert selection.feature_index is None
            assert selection.location == Location.simple(widget.base_at(start), 100)
        else:
            # A press on a feature selects it; moving on does not make it a range.
            assert selection.feature_index == rev_a
    widget.deleteLater()


def test_shift_arrow_extends_selection(map_widget) -> None:
    selection = map_widget._selection
    selection.select_range(1000, 1100)
    step = map_widget.bases_per_pixel_step()
    assert step >= 1
    _key(map_widget, Qt.Key.Key_Right, Qt.KeyboardModifier.ShiftModifier)
    assert selection.location == Location.simple(1000, 1100 + step)
    _key(map_widget, Qt.Key.Key_Left, Qt.KeyboardModifier.ShiftModifier)
    _key(
        map_widget,
        Qt.Key.Key_Left,
        Qt.KeyboardModifier.ShiftModifier | Qt.KeyboardModifier.ControlModifier,
    )
    assert selection.location == Location.simple(1000, 1100 - 10 * step)
    _key(map_widget, Qt.Key.Key_Escape)
    assert selection.location is None
