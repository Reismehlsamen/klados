"""How the work area arranges panels A, B and C for the width of the window."""

from __future__ import annotations

from gui.shell_layout import WIDE_FROM, Arrangement, arrangement


def test_arrangement_switches_at_1400() -> None:
    assert WIDE_FROM == 1400
    assert arrangement(1399) == Arrangement(side_by_side=False, tools_overlay=True)
    assert arrangement(1400) == Arrangement(side_by_side=True, tools_overlay=False)
