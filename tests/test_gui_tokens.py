"""The colour tokens of the window: the approved light values, and contrast in both themes."""

from __future__ import annotations

import pytest
from PySide6.QtGui import QColor

from gui.feature_style import contrast_ratio
from gui.tokens import DARK, LIGHT


def contrast(first: str, second: str) -> float:
    return contrast_ratio(QColor(first), QColor(second))


def test_light_tokens_are_the_approved_ones():
    assert (LIGHT.shell, LIGHT.ground, LIGHT.panel, LIGHT.text, LIGHT.accent) == (
        "#22262B",
        "#E7E9EC",
        "#FFFFFF",
        "#1B1E22",
        "#0072B2",
    )
    assert (LIGHT.warn_text, LIGHT.warn_bg) == ("#8A5600", "#FFF4DC")


@pytest.mark.parametrize("t", [LIGHT, DARK], ids=["light", "dark"])
def test_text_reads_on_every_surface(t):
    for ink in (t.text, t.text_2, t.text_3):
        for surface in (t.panel, t.ground, t.hover):
            assert contrast(ink, surface) >= 4.5, (ink, surface)
    for ink in (t.shell_text, t.shell_text_2):
        assert contrast(ink, t.shell) >= 4.5
    assert contrast(t.warn_text, t.warn_bg) >= 4.5
    assert contrast(t.accent, t.panel) >= 3.0
    for surface in (t.panel, t.ground, t.hover):
        assert contrast(t.control_line, surface) >= 3.0, surface
    assert contrast("#FFFFFF", t.accent) >= 4.5  # text on the primary button
