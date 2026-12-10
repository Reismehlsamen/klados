"""Colours of the chromatogram curves and of the marks for differences.

The four curves take steps of the feature palette (``gui/feature_style.py``): A green,
C violet, G in the text colour, T amber, with separate steps for light and dark
backgrounds. They are chosen so that they stay apart under simulated protanopia,
deuteranopia and tritanopia (``tests/test_gui_sequencing.py`` checks it). Colour is
never the only cue: every base is written as a letter under its peak, the panel names
the colours, and differences are framed.
"""

from __future__ import annotations

from PySide6.QtGui import QColor

from core.align import DifferenceKind
from gui.feature_style import Theme

# (light background, dark background); G takes the text colour of the theme.
_CURVE = {
    "A": ("#1baf7a", "#1baf7a"),
    "C": ("#6250d6", "#9085e9"),
    "T": ("#eda100", "#c98500"),
}
_DIFFERENCE = ("#eb6834", "#d95926")

# Differences drawn with a solid frame; an unsure call gets a dashed one, because it does
# not say the clone is wrong. Low quality alone is not framed: the quality bars and the
# paler letters show it.
SOLID_FRAME = frozenset(
    {DifferenceKind.SUBSTITUTION, DifferenceKind.INSERTION, DifferenceKind.DELETION}
)


def curve_colour(theme: Theme, base: str) -> QColor:
    if base == "G":
        return QColor(theme.ink)
    light, dark = _CURVE[base]
    return QColor(dark if theme.dark else light)


def difference_colour(theme: Theme, alpha: float = 1.0) -> QColor:
    colour = QColor(_DIFFERENCE[1] if theme.dark else _DIFFERENCE[0])
    colour.setAlphaF(alpha)
    return colour
