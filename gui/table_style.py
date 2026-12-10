"""How the columns of the tables are sized.

One rule for the tables of the main window and of the digest, so that they all read the
same way. Each column is as wide as what it holds, and no wider: the name of a feature
stands next to its position, not an inch away from it. Qt's ``Stretch`` was the wrong
tool here — it gives one column every spare pixel, so a table of short names ends up
with a column of empty space in the middle and the numbers pushed against the right
edge, where a scrollbar can sit on top of them.

What is left over stays to the right of the last column, which is where a reader's eye
is not. A column that would otherwise run away — the name of a feature from GenBank can
be a whole sentence, such as the ``corresponds to one of the 38bp repeats found in Tn3``
of pBR322 — stops at :data:`MAX_CHARACTERS` and is written short with an ellipsis; the
whole text stays in the tooltip and in the dialogs.

One exception: the feature table in panel C, which has a fixed width. There Name takes
what the other columns leave (``MainWindow``), so no empty strip stands right of Length,
and a long name is written short instead of pushing the other columns out of C.
"""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtGui import QFont, QFontMetricsF
from PySide6.QtWidgets import QAbstractItemView, QHeaderView, QTableView

from gui.spacing import SPACE_M
from gui.theme import CELL_PADDING

#: No column grows past this many characters of the table's own font. A name longer
#: than this is a sentence out of a GenBank entry, not a name.
MAX_CHARACTERS = 48

#: For a table whose long column is a list or a sequence rather than a name: the cut
#: positions of an enzyme, the bases of a primer. Those are worth the room they need.
MAX_CHARACTERS_WIDE = 90

#: How many rows Qt measures to find a column's width. The whole table would be slow
#: with the hundreds of rows an enzyme list has, and the first hundred say enough.
MEASURED_ROWS = 100


#: Room above and below the text of a row, in pixels: enough that a row reads as a line
#: of its own, little enough that a list of enzymes still fits on a screen.
ROW_PADDING = 12

#: Room left and right of the text of a cell: half the gap between two columns, so that
#: a number right in its column does not run into the left-aligned text of the next
#: ("1 1.972" read as one number), yet the feature table still fits in panel C.
CELL_PADDING_X = SPACE_M // 2


def style_table(view: QTableView, *, characters: int = MAX_CHARACTERS) -> None:
    """The look every list table shares: whole rows chosen one at a time, no grid, a
    quiet stripe, a header in a heavier weight, columns sized by :func:`size_columns`,
    :data:`CELL_PADDING_X` either side of each cell's text (``gui/theme.py`` lays it out).
    A header stands over its column the way the column's cells are aligned (the model's
    ``headerData`` gives the alignment), so a header of numbers sits right."""
    for widget in (view, view.horizontalHeader()):
        widget.setProperty(CELL_PADDING, CELL_PADDING_X)
    view.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
    view.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
    view.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
    view.setAlternatingRowColors(True)
    view.setShowGrid(False)
    view.setWordWrap(False)
    rows = view.verticalHeader()
    rows.setVisible(False)
    rows.setSectionResizeMode(QHeaderView.ResizeMode.Fixed)
    rows.setDefaultSectionSize(view.fontMetrics().height() + ROW_PADDING)
    header = view.horizontalHeader()
    header.setDefaultAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter)
    header.setHighlightSections(False)
    font = QFont(header.font())
    font.setWeight(QFont.Weight.DemiBold)
    header.setFont(font)
    size_columns(view, characters=characters)


def size_columns(view: QTableView, *, characters: int = MAX_CHARACTERS) -> None:
    """Give every column the width of its contents, capped; see the module docstring."""
    header = view.horizontalHeader()
    header.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
    header.setStretchLastSection(False)
    header.setResizeContentsPrecision(MEASURED_ROWS)
    header.setMaximumSectionSize(column_cap(view, characters))


def column_cap(view: QTableView, characters: int = MAX_CHARACTERS) -> int:
    """The widest a column may get, in pixels of the view's font."""
    return round(QFontMetricsF(view.font()).horizontalAdvance("n" * characters))
