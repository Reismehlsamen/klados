"""The figure: the panels shown, drawn anew in the light theme, with letters and legends."""

from __future__ import annotations

from pathlib import Path

import pytest
from PySide6.QtCore import QSizeF
from PySide6.QtGui import QImage

from gui.commands import SEPARATOR
from gui.figure_export import (
    export_figure,
    lay_out_parts,
    map_part,
    sequence_part,
    table_part,
)
from gui.main_window import MainWindow


def _map(window: MainWindow, legend: str = "") -> object:
    return map_part(window.map_view, window.map_scroll.viewport().size(), 0, legend)


def test_map_part_has_the_size_of_the_map_on_screen(loaded: MainWindow) -> None:
    assert _map(loaded).size == QSizeF(loaded.map_scroll.viewport().size())


def test_sequence_part_holds_the_whole_rows_in_view(loaded: MainWindow, qapp) -> None:
    # The sequence alone, so that the view is taller than a row on every platform.
    loaded.header.view_buttons["sequence"].click()
    qapp.processEvents()
    viewport = loaded.sequence_view.viewport().size()
    part = sequence_part(loaded.sequence_view, 0, "", single_strand=False)
    assert part.size.width() == viewport.width()
    assert 0 < part.size.height() <= viewport.height()


def test_sequence_part_keeps_a_row_taller_than_the_view(loaded: MainWindow, qapp) -> None:
    loaded.sequence_view.setFixedHeight(60)
    qapp.processEvents()
    part = sequence_part(loaded.sequence_view, 0, "", single_strand=False)
    assert part.size.height() > loaded.sequence_view.viewport().height()


def test_table_part_leaves_hidden_rows_out(loaded: MainWindow, qapp) -> None:
    loaded.work_area.open_tools()
    qapp.processEvents()
    view = loaded.feature_view
    full = table_part(view, 0, "")
    view.setRowHidden(0, True)
    assert table_part(view, 0, "").size.height() < full.size.height()


def test_long_legend_makes_the_figure_taller(loaded: MainWindow) -> None:
    short = lay_out_parts([_map(loaded, "Short.")])
    long = lay_out_parts([_map(loaded, "A legend that goes on and on. " * 40)])
    assert long.height > short.height
    assert long.width == short.width


def test_panel_keeps_its_legend_as_plain_text(loaded: MainWindow) -> None:
    assert loaded.map_panel.legend.startswith(loaded.current_record.name)
    assert "<" not in loaded.map_panel.legend


@pytest.mark.parametrize("suffix", [".png", ".svg", ".pdf"])
def test_figure_is_written_in_each_format(loaded: MainWindow, tmp_path: Path, suffix) -> None:
    parts = [
        _map(loaded, "Map."),
        sequence_part(loaded.sequence_view, 900, "Seq.", single_strand=False),
    ]
    path = tmp_path / f"figure{suffix}"
    export_figure(path, "pTest", parts)
    assert path.stat().st_size > 0
    if suffix == ".png":
        layout = lay_out_parts(parts)
        image = QImage(str(path))
        assert (image.width(), image.height()) == (int(layout.width * 2), int(layout.height * 2))


def test_unknown_suffix_is_refused(loaded: MainWindow, tmp_path: Path) -> None:
    with pytest.raises(ValueError):
        export_figure(tmp_path / "figure.jpg", "pTest", [_map(loaded)])


def _figure_entry(window: MainWindow):
    (entry,) = [e for e in window.commands.entries() if e.action is window.export_figure_action]
    return entry


def test_without_a_file_the_palette_says_why(window: MainWindow) -> None:
    entry = _figure_entry(window)
    assert entry.path == f"File{SEPARATOR}Export Figure"
    assert entry.reason == "Open a file first."


def test_folded_tables_stay_out_of_the_figure(loaded: MainWindow, qapp) -> None:
    assert loaded.work_area.tools_folded
    assert len(loaded.figure_parts()) == 2
    loaded.work_area.open_tools()
    qapp.processEvents()
    assert len(loaded.figure_parts()) == 3


def test_map_alone_leaves_the_sequence_out(loaded: MainWindow, qapp) -> None:
    loaded.header.view_buttons["map"].click()
    qapp.processEvents()
    (part,) = loaded.figure_parts()
    assert part.legend == loaded.map_panel.legend


def test_export_figure_to_writes_the_file(loaded: MainWindow, tmp_path: Path) -> None:
    path = tmp_path / "figure.svg"
    loaded.export_figure_to(path)
    assert "<svg" in path.read_text(encoding="utf-8")
    assert _figure_entry(loaded).reason is None
