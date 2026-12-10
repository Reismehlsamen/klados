"""Right-click: select what is under the pointer first, then a menu of what fits it."""

from __future__ import annotations

from PySide6.QtCore import QPoint, QPointF
from PySide6.QtGui import QContextMenuEvent
from PySide6.QtWidgets import QApplication, QMenu, QWidget

from core.model import Location
from gui.context_menu import context_menu, target_of_selection
from gui.main_window import MainWindow

FORWARD_BLOCK = 2  # misc_feature 11..40
REV_A = 3  # gene 51..80, reverse


def _right_click(widget: QWidget, point: QPointF | QPoint) -> None:
    point = QPoint(round(point.x()), round(point.y()))
    event = QContextMenuEvent(QContextMenuEvent.Reason.Mouse, point, widget.mapToGlobal(point))
    QApplication.sendEvent(widget, event)


def _sections(menu: QMenu) -> list[str]:
    return [action.text() for action in menu.actions() if action.isSeparator() and action.text()]


def _shown(window: MainWindow) -> QMenu:
    menu = window.context_menu_shown
    assert menu is not None
    menu.close()
    return menu


def _sequence_point(window: MainWindow, position: int) -> QPointF:
    """A point on the top strand at the base ``position``, in viewport coordinates."""
    view = window.sequence_view
    layout = view.layout_
    row = layout.row_of(position)
    x = layout.x_of_position(row, position) + layout.metrics.char_width / 2
    y = layout.strands_top(row) + 2 - view.verticalScrollBar().value()
    return QPointF(x, y)


def _bar_point(window: MainWindow, feature_index: int) -> QPointF:
    """The middle of the first bar drawn for a feature in the sequence view."""
    view = window.sequence_view
    layout = view.layout_
    for row in range(layout.row_count):
        for bar in layout.bars(row):
            if bar.feature_index == feature_index:
                left, top, right, bottom = layout.bar_rect(row, bar)
                scroll = view.verticalScrollBar().value()
                return QPointF((left + right) / 2, (top + bottom) / 2 - scroll)
    raise AssertionError("feature not drawn")


def test_right_click_selects_the_feature_first(loaded: MainWindow, qapp) -> None:
    loaded.selection.select_range(90, 100)
    _right_click(loaded.map_view, loaded.map_view.feature_anchor(REV_A))
    assert loaded.selection.feature_index == REV_A
    menu = _shown(loaded)
    assert "Feature" in _sections(menu)
    assert loaded.edit_feature_action in menu.actions()

    loaded.selection.select_range(90, 100)
    _right_click(loaded.sequence_view.viewport(), _bar_point(loaded, FORWARD_BLOCK))
    assert loaded.selection.feature_index == FORWARD_BLOCK
    assert "Feature" in _sections(_shown(loaded))


def test_right_click_inside_range_keeps_it(loaded: MainWindow, qapp) -> None:
    loaded.selection.select_range(20, 40)
    qapp.processEvents()
    _right_click(loaded.sequence_view.viewport(), _sequence_point(loaded, 30))
    assert loaded.selection.location == Location.simple(20, 40)
    assert loaded.selection.feature_index is None
    menu = _shown(loaded)
    assert _sections(menu)[0] == "Selection"
    assert "Feature" not in _sections(menu)

    # Outside the range, a right-click on a base puts the cursor there.
    _right_click(loaded.sequence_view.viewport(), _sequence_point(loaded, 95))
    location = loaded.selection.location
    assert location is not None and location.length == 0
    assert target_of_selection(loaded) == "none"
    _shown(loaded)


def test_menu_shows_only_fitting_sections(loaded: MainWindow, qapp) -> None:
    expected = {
        "feature": ["Selection", "Feature", "View"],
        "range": ["Selection", "View"],
        "cut": ["Selection", "View"],
        "primer": ["Selection", "Primer", "View"],
        "orf": ["Selection", "ORF", "View"],
        "none": ["Sequence", "View"],
    }
    for target, sections in expected.items():
        menu = context_menu(loaded, target)
        assert _sections(menu) == sections, target
        actions = menu.actions()
        assert (loaded.edit_feature_action in actions) == (target == "feature")
        assert (loaded.add_primer_site_action in actions) == (target == "primer")
        assert (loaded.add_orf_action in actions) == (target == "orf")
        assert (loaded.copy_action in actions) == (target != "none")
        menu.deleteLater()


def test_target_follows_the_selection(loaded: MainWindow, qapp) -> None:
    record = loaded.current_record
    loaded.selection.select_feature(REV_A, record.features[REV_A].location)
    assert target_of_selection(loaded) == "feature"
    loaded.selection.select_range(5, 15)
    assert target_of_selection(loaded) == "range"
    cut = loaded.map_view.cut_sites[0]
    loaded.selection.select_location(cut.site)
    assert target_of_selection(loaded) == "cut"
    loaded.selection.clear()
    assert target_of_selection(loaded) == "none"


def test_range_menu_puts_the_clipboard_first(loaded: MainWindow) -> None:
    loaded.selection.select_range(90, 100)
    actions = [a for a in context_menu(loaded, "range").actions() if not a.isSeparator()]
    w = loaded
    assert actions[:5] == [
        w.cut_action,
        w.copy_action,
        w.copy_reverse_action,
        w.paste_action,
        w.delete_action,
    ]
    # Switches show a check mark in menus, not their button icon.
    assert not w.show_cuts_action.isIconVisibleInMenu()
