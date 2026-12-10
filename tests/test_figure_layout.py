"""Placing the panels of a figure: columns as on screen, letters in reading order."""

from __future__ import annotations

import pytest

from gui.figure_layout import (
    GAP,
    LETTER_ROW,
    MARGIN,
    SPACE_AFTER_LETTER,
    Tile,
    lay_out_figure,
    whole_rows,
)
from gui.spacing import SPACE_S


def test_panels_side_by_side_stand_in_columns_from_left_to_right() -> None:
    layout = lay_out_figure([Tile(0, 300, 200, 20), Tile(310, 400, 100, 0), Tile(720, 200, 50, 0)])
    a, b, c = layout.panels
    assert [p.letter for p in layout.panels] == ["A", "B", "C"]
    assert a.content.x == MARGIN
    assert b.content.x == MARGIN + 300 + GAP
    assert c.content.x == MARGIN + 300 + GAP + 400 + GAP
    assert a.content.y == b.content.y == c.content.y == MARGIN + LETTER_ROW + SPACE_AFTER_LETTER
    assert layout.width == 2 * MARGIN + 300 + 400 + 200 + 2 * GAP


def test_letter_stands_above_the_top_left_of_its_content() -> None:
    (panel,) = lay_out_figure([Tile(0, 300, 200, 0)]).panels
    assert panel.letter_box.x == panel.content.x
    assert panel.letter_box.y + panel.letter_box.height <= panel.content.y


def test_legend_stands_under_the_content_as_wide_as_it() -> None:
    (panel,) = lay_out_figure([Tile(0, 300, 200, 30)]).panels
    assert panel.legend is not None
    assert panel.legend.y == panel.content.y + 200 + SPACE_S
    assert (panel.legend.x, panel.legend.width, panel.legend.height) == (panel.content.x, 300, 30)


def test_without_legend_nothing_is_added_under_the_content() -> None:
    layout = lay_out_figure([Tile(0, 300, 200, 0)])
    (panel,) = layout.panels
    assert panel.legend is None
    assert layout.height == panel.content.y + 200 + MARGIN


def test_panels_at_the_same_x_are_stacked_under_each_others_legend() -> None:
    # A narrow window: map over sequence, the tables beside them.
    layout = lay_out_figure([Tile(0, 500, 300, 40), Tile(0, 450, 200, 20), Tile(520, 200, 400, 0)])
    a, b, c = layout.panels
    assert a.legend is not None
    assert b.letter_box.y == a.legend.y + 40 + GAP
    assert b.content.x == a.content.x
    assert c.content.x == MARGIN + 500 + GAP  # the column is as wide as its widest panel
    assert c.content.y == a.content.y
    assert [p.letter for p in layout.panels] == ["A", "B", "C"]
    column = 2 * (LETTER_ROW + SPACE_AFTER_LETTER) + 300 + SPACE_S + 40 + GAP + 200 + SPACE_S + 20
    assert layout.height == 2 * MARGIN + column


def test_letters_follow_the_reading_order_not_the_order_given() -> None:
    layout = lay_out_figure([Tile(600, 200, 100, 0), Tile(0, 500, 300, 0), Tile(0, 500, 100, 0)])
    assert [p.letter for p in layout.panels] == ["C", "A", "B"]


def test_a_figure_needs_a_panel() -> None:
    with pytest.raises(ValueError):
        lay_out_figure([])


def test_whole_rows_fill_the_room_without_cutting_one() -> None:
    assert whole_rows([100, 100, 100], 250) == 2
    assert whole_rows([100, 100, 100], 200) == 2
    assert whole_rows([100, 100, 100], 1000) == 3


def test_a_row_taller_than_the_room_still_comes_alone() -> None:
    assert whole_rows([243, 100], 214) == 1
    assert whole_rows(iter([243]), 0) == 1
