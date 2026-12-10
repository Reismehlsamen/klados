"""The selection bar: a row of buttons over the selection in the map or the sequence."""

from __future__ import annotations

from PySide6.QtCore import QEvent, QPointF, QRectF, Qt
from PySide6.QtGui import QFocusEvent, QMouseEvent
from PySide6.QtWidgets import QApplication

from gui.main_window import MainWindow


def _focus(view) -> None:
    QApplication.sendEvent(view, QFocusEvent(QEvent.Type.FocusIn))


def _anchor_in_host(window: MainWindow) -> QRectF:
    """The selection's anchor in the coordinates of the widget the bar lies on."""
    bar = window.selection_bar
    # The bases themselves; the bar may stand on cut labels when the row has no room.
    anchor = bar.view.selection_anchor(labels=False)
    assert anchor is not None
    corner = bar.view.mapTo(bar.parentWidget(), anchor.topLeft())
    return QRectF(corner, anchor.size())


def test_bar_appears_for_a_range(loaded: MainWindow, qapp) -> None:
    bar = loaded.selection_bar
    assert not bar.isVisible()
    loaded.selection.select_range(20, 30)
    qapp.processEvents()
    assert bar.isVisible()
    assert bar.view is loaded.sequence_view


def test_bar_hides_when_selection_clears(loaded: MainWindow, qapp) -> None:
    bar = loaded.selection_bar
    loaded.selection.select_range(20, 30)
    qapp.processEvents()
    assert bar.isVisible()
    loaded.selection.clear()
    qapp.processEvents()
    assert not bar.isVisible()
    # A cursor between two bases is no range: nothing to act on.
    loaded.selection.select_range(25, 25)
    qapp.processEvents()
    assert not bar.isVisible()


def test_bar_buttons_are_the_menu_actions(loaded: MainWindow, qapp) -> None:
    bar = loaded.selection_bar
    assert bar.actions_ == [
        loaded.design_primers_action,
        loaded.new_feature_action,
        loaded.feature_translation_action,
        loaded.copy_action,
    ]
    in_menus = {entry.action for entry in loaded.commands.entries()}
    assert all(action in in_menus for action in bar.actions_)
    # A free range can be translated as well as a feature.
    loaded.selection.select_range(0, 30)
    qapp.processEvents()
    assert loaded.feature_translation_action.isEnabled()
    assert loaded.feature_translation().protein == "MTMITPSLHA"
    assert bar.more_button.isEnabled()


def test_bar_never_covers_the_selection(loaded: MainWindow, qapp) -> None:
    bar = loaded.selection_bar
    # In the sequence: a range in the first row has no room above, the bar goes below.
    for start, end in ((2, 8), (45, 52)):
        loaded.selection.select_range(start, end)
        qapp.processEvents()
        assert bar.isVisible()
        assert not QRectF(bar.geometry()).intersects(_anchor_in_host(loaded))

    # In the map, once it has the focus.
    _focus(loaded.map_view)
    loaded.selection.select_range(30, 60)
    qapp.processEvents()
    assert bar.view is loaded.map_view
    assert bar.isVisible()
    assert not QRectF(bar.geometry()).intersects(_anchor_in_host(loaded))


def test_bar_hides_while_dragging(loaded: MainWindow, qapp) -> None:
    bar = loaded.selection_bar
    loaded.selection.select_range(20, 30)
    qapp.processEvents()
    viewport = loaded.sequence_view.viewport()
    point = QPointF(5, 5)
    for kind in (QEvent.Type.MouseButtonPress, QEvent.Type.MouseButtonRelease):
        event = QMouseEvent(
            kind,
            point,
            viewport.mapToGlobal(point),
            Qt.MouseButton.LeftButton,
            Qt.MouseButton.LeftButton
            if kind == QEvent.Type.MouseButtonPress
            else Qt.MouseButton.NoButton,
            Qt.KeyboardModifier.NoModifier,
        )
        bar.eventFilter(viewport, event)
        if kind == QEvent.Type.MouseButtonPress:
            assert not bar.isVisible()
    qapp.processEvents()
    assert bar.isVisible()


def test_bar_leaves_the_cut_labels_of_the_selection_readable(loaded: MainWindow, qapp) -> None:
    """Which enzymes cut in the selection is what one looks for there."""
    view = loaded.sequence_view
    layout = view.layout_
    row = next(r for r in range(1, layout.row_count) if layout.cut_labels(r))
    label = layout.cut_labels(row)[0]
    # A few bases under the name, so that the bar is centred over it.
    loaded.selection.select_range(label.position, label.position + 4)
    view.reveal(label.position)
    qapp.processEvents()
    bar = loaded.selection_bar
    assert bar.isVisible()
    left, top, right, bottom = layout.cut_label_rect(row, label)
    corner = view.viewport().pos()
    scroll = view.verticalScrollBar().value()
    name = QRectF(left + corner.x(), top - scroll + corner.y(), right - left, bottom - top)
    assert not QRectF(bar.geometry()).intersects(name)


def test_bar_in_the_top_row_stays_above_the_strands(loaded: MainWindow, qapp) -> None:
    """With no room over the cut labels of the first row, the bar stands on the labels
    rather than below the strands, on the features of the selection."""
    view = loaded.sequence_view
    layout = view.layout_
    assert layout.cut_labels(0), "the reference construct has cut labels in row 0"
    label = layout.cut_labels(0)[0]
    loaded.selection.select_range(label.position, label.position + 4)
    view.verticalScrollBar().setValue(0)
    qapp.processEvents()
    bar = loaded.selection_bar
    assert bar.isVisible()
    strands = view.selection_anchor(labels=False)
    assert strands is not None
    assert bar.geometry().bottom() <= strands.top()
