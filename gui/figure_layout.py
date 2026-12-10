"""Where the panels of a figure go: map, sequence and table as the window arranges them,
each with a letter above and its legend below.

Panels that stand at the same x on screen form a column (map over sequence in a narrow
window); the columns stand side by side, as on screen. The letters run in reading order:
column by column, from top to bottom. Kept without Qt so that the rule is tested on its own.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from string import ascii_uppercase

from gui.spacing import SPACE_S, SPACE_XL, SPACE_XS

MARGIN = SPACE_XL  # around the figure
GAP = SPACE_XL  # between columns, and between panels of a column
LETTER_PIXELS = 18
LETTER_ROW = SPACE_XL  # the height of the line that carries a letter
SPACE_AFTER_LETTER = SPACE_XS


@dataclass(frozen=True)
class Tile:
    """A panel to place: its left edge on screen, the size of what it shows, and the
    height of its legend at that width (0 without a legend)."""

    x: float
    width: float
    height: float
    legend_height: float


@dataclass(frozen=True)
class Box:
    x: float
    y: float
    width: float
    height: float


@dataclass(frozen=True)
class Placed:
    letter: str
    letter_box: Box
    content: Box
    legend: Box | None


@dataclass(frozen=True)
class FigureLayout:
    width: float
    height: float
    panels: tuple[Placed, ...]  # in the order of the tiles given


def whole_rows(heights: Iterable[float], room: float) -> int:
    """How many of the rows of ``heights``, from the first, fit into ``room`` uncut;
    at least one, even if it is taller (a row of the sequence with many cut sites)."""
    count, used = 0, 0.0
    for height in heights:
        if count and used + height > room:
            break
        count, used = count + 1, used + height
    return count


def _block_height(tile: Tile) -> float:
    legend = SPACE_S + tile.legend_height if tile.legend_height else 0
    return LETTER_ROW + SPACE_AFTER_LETTER + tile.height + legend


def lay_out_figure(tiles: Sequence[Tile]) -> FigureLayout:
    """Place ``tiles`` in columns by their x on screen.

    Raises:
        ValueError: without tiles.
    """
    if not tiles:
        raise ValueError("a figure needs at least one panel")
    lefts = sorted({round(tile.x) for tile in tiles})
    # Within a column the panels keep the order given, which is top to bottom on screen.
    columns = [[i for i, tile in enumerate(tiles) if round(tile.x) == left] for left in lefts]
    placed: dict[int, Placed] = {}
    letters = iter(ascii_uppercase)
    x, height = float(MARGIN), 0.0
    for column in columns:
        y = MARGIN
        for index in column:
            tile = tiles[index]
            top = y + LETTER_ROW + SPACE_AFTER_LETTER
            legend = (
                Box(x, top + tile.height + SPACE_S, tile.width, tile.legend_height)
                if tile.legend_height
                else None
            )
            placed[index] = Placed(
                next(letters),
                Box(x, y, tile.width, LETTER_ROW),
                Box(x, top, tile.width, tile.height),
                legend,
            )
            y += _block_height(tile) + GAP
        height = max(height, y - GAP)
        x += max(tiles[index].width for index in column) + GAP
    return FigureLayout(
        x - GAP + MARGIN, height + MARGIN, tuple(placed[i] for i in range(len(tiles)))
    )
