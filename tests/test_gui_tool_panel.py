"""Panel C: the tables of the file shown, one at a time under a row of tabs."""

from __future__ import annotations

from PySide6.QtWidgets import QLabel

from core.analysis import RecordKind
from gui.main_window import MainWindow
from gui.panel import Panel
from gui.tool_panel import ToolPanel


def _tool_panel() -> tuple[ToolPanel, Panel, Panel]:
    tools = ToolPanel()
    first = Panel("First", QLabel("one"))
    second = Panel("Second", QLabel("two"))
    tools.add_panel("first", first)
    tools.add_panel("second", second)
    return tools, first, second


def test_tabs_carry_title_and_count(qapp) -> None:
    tools, first, _ = _tool_panel()
    first.set_info("12")
    assert tools.tab_bar.tabText(0) == "First  12"
    assert tools.strip.tabText(0) == "First  12"
    assert tools.tab_bar.tabText(1) == "Second"
    # The panel's own title row gives way to the tabs, its buttons move into panel C.
    assert first.header.isHidden()
    assert first.tools.parentWidget() is tools.panel_tools
    tools.set_current("second")
    assert tools.strip.currentIndex() == 1
    tools.deleteLater()


def test_a_table_that_does_not_apply_loses_its_tab(qapp) -> None:
    tools, first, second = _tool_panel()
    tools.set_current("second")
    tools.set_available(second, False)
    assert not tools.tab_bar.isTabVisible(1)
    assert not tools.strip.isTabVisible(1)
    assert tools.current_panel() is first
    tools.set_current("second")  # not offered while it does not apply
    assert tools.current_panel() is first
    tools.set_available(second, True)
    assert tools.tab_bar.isTabVisible(1)
    tools.deleteLater()


def test_main_window_has_the_tool_tabs(window: MainWindow) -> None:
    assert window.tool_panel.keys() == [
        "features",
        "enzymes",
        "primers",
        "orfs",
        "frames",
        "alignments",
        "history",
    ]


def test_primers_have_no_enzyme_tab(loaded: MainWindow) -> None:
    window = loaded
    window.tool_panel.set_current("enzymes")
    window.set_record_kind(window.current_index, RecordKind.PRIMER)
    assert not window.tool_panel.is_available(window.enzymes_panel)
    assert window.tool_panel.current_key() == "features"
    window.set_record_kind(window.current_index, RecordKind.SEQUENCE)
    assert window.tool_panel.is_available(window.enzymes_panel)


def test_the_frames_tab_lists_a_cds_that_lost_its_reading_frame(
    window: MainWindow, reference_dir
) -> None:
    window.load_file(reference_dir / "pBR322_J01749.1.gb")
    assert window.tool_panel.is_available(window.frames_panel)
    assert window.frame_model.rowCount() == 0
    record = window.current_record
    assert record is not None
    tet = next(f for f in record.features if f.label == "tet")
    inside = tet.location.segments[0].start + 3  # one base out of tet shifts its frame
    window.selection.select_range(inside, inside + 1)
    window.delete_selection()
    assert window.frame_model.rowCount() == 2  # the length and a stop codon that follows
    assert window.frame_model.data(window.frame_model.index(0, 0)) == "tet"
    assert "multiple of three" in window.frame_model.data(window.frame_model.index(0, 2))
    window.frame_view.clicked.emit(window.frame_model.index(0, 0))
    assert window.selection.location == window.frame_model.problem(0).location


def test_tool_tab_is_kept_per_file(window: MainWindow, reference_dir) -> None:
    window.load_file(reference_dir / "synthetic_circular.gb")
    first = window.open_files.current
    window.tool_panel.set_current("primers")
    window.load_file(reference_dir / "pUC19_L09137.2.gb")
    window.tool_panel.set_current("orfs")
    window.show_file(first)
    assert window.tool_panel.current_key() == "primers"


def test_tool_legend_follows_the_tab(loaded: MainWindow) -> None:
    tools = loaded.tool_panel
    tools.set_current("orfs")
    assert tools.legend_label.isHidden()
    tools.set_current("primers")
    assert "Tm: SantaLucia" in tools.legend_label.text()
    tools.set_current("enzymes")
    assert "methylation taken into account" in tools.legend_label.text()
    assert tools.change_action is loaded.conditions_action
    tools.set_current("features")
    assert tools.legend_label.isHidden()


def test_enzyme_tab_comes_back_after_a_primer(window: MainWindow, reference_dir) -> None:
    window.load_file(reference_dir / "synthetic_circular.gb")
    plasmid = window.open_files.current
    window.tool_panel.set_current("enzymes")
    window.load_file(reference_dir / "pUC19_L09137.2.gb")
    window.set_record_kind(window.current_index, RecordKind.PRIMER)
    window.show_file(plasmid)
    assert window.tool_panel.current_key() == "enzymes"
