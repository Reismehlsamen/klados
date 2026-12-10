"""The work area: map A and sequence B, tools C beside them or, on a laptop, over them."""

from __future__ import annotations

import pytest
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QWidget

from gui.main_window import MainWindow
from gui.panel import Panel
from gui.shell_layout import arrangement
from gui.tool_panel import ToolPanel
from gui.work_area import TOOLS_WIDTH, WorkArea


def _resize(window: MainWindow, qapp, width: int, height: int) -> None:
    window.resize(width, height)
    qapp.processEvents()


def test_resizing_keeps_tab_and_selection(loaded: MainWindow, qapp) -> None:
    window = loaded
    area = window.work_area
    _resize(window, qapp, 1600, 1000)
    area.open_tools()
    assert area.arrangement == arrangement(1600)
    assert window.tool_panel.isVisible()
    assert not window.tool_panel.strip.isVisible()
    window.tool_panel.set_current("enzymes")
    window.selection.select_range(10, 20)
    selected = window.selection.location

    _resize(window, qapp, 1280, 800)
    assert area.arrangement == arrangement(1280)
    assert not window.tool_panel.isVisible()  # folded to the strip at the right edge
    assert window.tool_panel.strip.isVisible()
    assert window.tool_panel.current_key() == "enzymes"
    assert window.selection.location == selected

    _resize(window, qapp, 1600, 1000)
    assert window.tool_panel.isVisible()
    assert window.tool_panel.current_key() == "enzymes"
    assert window.selection.location == selected

    # Opened over the views, C stays open when the window widens, and closed, closed.
    _resize(window, qapp, 1280, 800)
    area.open_tools()
    _resize(window, qapp, 1600, 1000)
    assert window.tool_panel.isVisible()
    _resize(window, qapp, 1280, 800)
    area.open_tools()
    area.close_tools()
    _resize(window, qapp, 1600, 1000)
    assert not window.tool_panel.isVisible()


def _click_strip(window: MainWindow, key: str) -> None:
    strip = window.tool_panel.strip
    rect = strip.tabRect(window.tool_panel.keys().index(key))
    QTest.mouseClick(strip, Qt.MouseButton.LeftButton, pos=rect.center())


def test_strip_opens_tools_over_the_views(loaded: MainWindow, qapp) -> None:
    window = loaded
    tools = window.tool_panel
    _resize(window, qapp, 1280, 800)
    _click_strip(window, "primers")
    qapp.processEvents()
    assert tools.isVisible()
    assert tools.current_key() == "primers"
    assert tools.parentWidget() is window.work_area  # over A and B, not beside them
    # In the strip's place, which hides and keeps its room: the views stay as they were.
    assert not tools.strip.isVisible()
    assert tools.geometry().right() == window.work_area.width() - 1
    assert window.work_area.split.width() < tools.strip.geometry().left()
    QTest.keyClick(tools, Qt.Key.Key_Escape)
    assert not tools.isVisible() and tools.strip.isVisible()
    _click_strip(window, "features")
    assert tools.isVisible()
    bar = tools.tab_bar  # the strip hides under C; C's own tab shown closes it again
    QTest.mouseClick(bar, Qt.MouseButton.LeftButton, pos=bar.tabRect(bar.currentIndex()).center())
    assert not tools.isVisible()


def test_tools_beside_the_views_open_at_their_width(qapp) -> None:
    """C starts folded; opened, it gets its width whatever the splitter held before
    (under Windows C came up ~650 px wide)."""
    area = WorkArea(Panel("A", QWidget()), Panel("B", QWidget()), ToolPanel())
    area.resize(1600, 900)
    area.show()
    qapp.processEvents()
    assert area.tools.isHidden() and area.tools.strip.isVisible()
    area.split.setSizes([300, 900])
    area.open_tools()
    qapp.processEvents()
    assert area.tools.width() == TOOLS_WIDTH
    area.close()


def test_escape_in_the_views_closes_the_tools_over_them(loaded: MainWindow, qapp) -> None:
    window = loaded
    tools = window.tool_panel
    _resize(window, qapp, 1280, 800)
    window.selection.select_range(10, 20)
    for view in (window.map_view, window.sequence_view):
        _click_strip(window, "features")
        assert window.work_area.shadow.isVisible()  # over the views C casts a shadow
        assert window.work_area.shadow.geometry().contains(tools.geometry())
        view.setFocus()
        QTest.keyClick(view, Qt.Key.Key_Escape)
        assert not tools.isVisible() and not window.work_area.shadow.isVisible()
        assert window.selection.location is not None  # this Esc was for C
    window.map_view.setFocus()
    QTest.keyClick(window.map_view, Qt.Key.Key_Escape)  # C is closed: the map's own Esc
    assert window.selection.location is None
    _resize(window, qapp, 1600, 1000)
    area_shadow = window.work_area.shadow
    window.work_area.open_tools()
    assert tools.isVisible() and not area_shadow.isVisible()  # beside them, a panel like A and B


def test_tools_fold_beside_the_views_too(loaded: MainWindow, qapp) -> None:
    """A click on the tab shown folds C to the strip, beside the views as over them; the
    views take the room. A tab of the strip or "Show Tables" in the View menu brings it back."""
    window = loaded
    tools = window.tool_panel
    _resize(window, qapp, 1600, 1000)
    assert not tools.isVisible() and tools.strip.isVisible()  # folded at first
    window.tools_action.trigger()
    assert tools.isVisible()
    sequence_width = window.sequence_panel.width()
    rect = tools.tab_bar.tabRect(tools.tab_bar.currentIndex())
    QTest.mouseClick(tools.tab_bar, Qt.MouseButton.LeftButton, pos=rect.center())
    qapp.processEvents()
    assert not tools.isVisible() and tools.strip.isVisible()
    assert window.sequence_panel.width() > sequence_width
    assert not window.tools_action.isChecked()
    _resize(window, qapp, 1280, 800)
    _resize(window, qapp, 1600, 1000)
    assert not tools.isVisible()  # folded stays folded
    _click_strip(window, "enzymes")
    qapp.processEvents()
    assert tools.isVisible() and not tools.strip.isVisible()
    assert tools.parentWidget() is window.work_area.split  # beside the views, not over them
    assert tools.current_key() == "enzymes"
    assert window.tools_action.isChecked()
    current = tools.tab_bar.tabRect(tools.tab_bar.currentIndex()).center()
    for button in (Qt.MouseButton.RightButton, Qt.MouseButton.MiddleButton):
        QTest.mouseClick(tools.tab_bar, button, pos=current)
        assert tools.isVisible()  # only a left click folds C
    window.tools_action.trigger()  # from the keyboard: menu or command palette
    assert not tools.isVisible()
    window.tools_action.trigger()
    assert tools.isVisible()


def _click_grip(window: MainWindow, qapp) -> None:
    window.work_area.grip.click()
    for _ in range(3):  # the splitter lays out in a later pass
        qapp.processEvents()


def _grip_sits_left_of(window: MainWindow, widget) -> bool:
    area = window.work_area
    left = widget.mapTo(area, widget.rect().topLeft()).x()
    return abs(area.grip.geometry().center().x() - left) <= 8


@pytest.mark.parametrize("size", [(1600, 1000), (1280, 800)])  # beside and over the views
def test_the_grip_opens_and_folds_the_tools(loaded: MainWindow, qapp, size) -> None:
    window = loaded
    tools = window.tool_panel
    area = window.work_area
    _resize(window, qapp, *size)
    assert area.grip.isVisible() and _grip_sits_left_of(window, tools.strip)  # folded
    _click_grip(window, qapp)
    assert tools.isVisible() and _grip_sits_left_of(window, tools)
    assert abs(area.grip.geometry().center().y() - area.height() // 2) <= 1  # in the middle
    assert window.tools_action.isChecked()
    # On top of C, the views and the shadow, so that it can be clicked.
    assert area.childAt(area.grip.geometry().center()) is area.grip
    _click_grip(window, qapp)
    assert not tools.isVisible() and _grip_sits_left_of(window, tools.strip)
    assert not window.tools_action.isChecked()


def test_view_switch_hides_map_or_sequence(loaded: MainWindow, qapp) -> None:
    window = loaded
    _resize(window, qapp, 1280, 800)
    assert window.work_area.views.orientation() == Qt.Orientation.Vertical  # A over B
    buttons = window.header.view_buttons
    buttons["map"].click()
    assert window.map_panel.isVisible() and not window.sequence_panel.isVisible()
    buttons["sequence"].click()
    assert window.sequence_panel.isVisible() and not window.map_panel.isVisible()
    buttons["both"].click()
    assert window.map_panel.isVisible() and window.sequence_panel.isVisible()
    _resize(window, qapp, 1600, 1000)
    assert window.work_area.views.orientation() == Qt.Orientation.Horizontal


def test_the_file_tree_sends_c_over_the_views_when_room_runs_out(loaded: MainWindow, qapp) -> None:
    window = loaded
    _resize(window, qapp, 1440, 900)
    assert not window.work_area.arrangement.tools_overlay
    window.file_tree.setFixedWidth(400)  # wider than it is, so that the room runs out
    window.files_action.trigger()
    qapp.processEvents()
    assert window.work_area.arrangement.tools_overlay  # A, B and C no longer fit beside it
    window.files_action.trigger()
    for _ in range(3):  # the tree goes in one pass, the work area widens in the next
        qapp.processEvents()
    assert not window.work_area.arrangement.tools_overlay
