"""Panels of the main window are figures: a letter, a title and a live legend."""

from __future__ import annotations

from pathlib import Path

from gui.fonts import FIGURE_FAMILY
from gui.main_window import MainWindow


def test_methylation_change_updates_the_legend_at_once(
    window: MainWindow, reference_dir: Path
) -> None:
    window.load_file(reference_dir / "synthetic_circular.gb")
    window.set_methylation(frozenset({"Dam", "Dcm"}))
    legend = window.map_panel.legend_label
    assert "Dam and Dcm methylation" in legend.text()
    window.set_methylation(frozenset())
    assert "Methylation not taken into account" in legend.text()
    assert window.map_panel.change_action.menu() is not None  # "Change" offers the choices


def test_panels_use_the_figure_font(window: MainWindow) -> None:
    for panel in (window.map_panel, window.sequence_panel):
        assert panel.title_label.font().family() == FIGURE_FAMILY
        assert panel.legend_label.font().family() == FIGURE_FAMILY
