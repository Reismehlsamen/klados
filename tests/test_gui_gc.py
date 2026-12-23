"""The GC curve in the main window: the command, the tab, reading and selecting."""

from __future__ import annotations

from pathlib import Path

import pytest
from PySide6.QtCore import QPointF, Qt
from PySide6.QtGui import QMouseEvent
from PySide6.QtPrintSupport import QPrinter
from PySide6.QtTest import QTest

from core.analysis.composition import gc_content
from core.analysis.gc import MIN_WINDOW, default_step, default_window
from gui.commands import SEPARATOR
from gui.gc_layout import layout_curve
from gui.tabs.gc import GcTab
from tests.conftest import keys_taken_twice

REFERENCE = Path(__file__).parent / "reference"


def _tab(window, qapp) -> GcTab:
    tab = window.show_gc_content()
    qapp.processEvents()
    assert isinstance(tab, GcTab)
    return tab


def _entry(window, action):
    return next(entry for entry in window.commands.entries() if entry.action is action)


def _back_to_the_file(window, qapp) -> None:
    window.show_file(window.open_files.files[0])
    qapp.processEvents()


def _click(tab, x: float, y: float) -> None:
    point = QPointF(x, y)
    event = QMouseEvent(
        QMouseEvent.Type.MouseButtonPress,
        point,
        tab.view.mapToGlobal(point),
        Qt.MouseButton.LeftButton,
        Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.NoModifier,
    )
    tab.view.mousePressEvent(event)


# --- the command ------------------------------------------------------------------------


def test_the_command_needs_a_file(window) -> None:
    assert not window.gc_action.isEnabled()
    assert _entry(window, window.gc_action).reason == "Open a file first."


def test_the_command_is_in_the_palette(loaded) -> None:
    entry = _entry(loaded, loaded.gc_action)
    assert entry.path == f"Sequence{SEPARATOR}GC Curve"
    assert entry.reason is None


def test_a_record_too_short_for_a_curve_says_so(window, qapp, tmp_path) -> None:
    path = tmp_path / "tiny.fasta"
    path.write_text(">tiny\nACGTACGTAC\n", encoding="utf-8")
    window.load_file(path)
    qapp.processEvents()
    assert not window.gc_action.isEnabled()
    assert str(MIN_WINDOW) in window.why_no_gc_curve()
    assert window.show_gc_content() is None


def test_the_keys_of_the_tab_do_not_clash(loaded, qapp) -> None:
    tab = _tab(loaded, qapp)
    assert keys_taken_twice(loaded, tab) == set()


# --- the tab ---------------------------------------------------------------------------


def test_the_tab_shows_the_curve_of_the_record(loaded, qapp) -> None:
    tab = _tab(loaded, qapp)
    record = tab.source_record()
    assert tab.profile is not None
    assert tab.profile.length == len(record)
    assert tab.profile.window == default_window(len(record))
    assert tab.profile.step == default_step(tab.profile.window)
    assert tab.window_box.value() == tab.profile.window
    assert tab.step_box.value() == tab.profile.step
    assert tab.profile.overall == pytest.approx(gc_content(record.sequence).fraction)


def test_the_same_file_gets_one_curve(loaded, qapp) -> None:
    first = _tab(loaded, qapp)
    _back_to_the_file(loaded, qapp)
    assert loaded.show_gc_content() is first


def test_a_longer_window_is_computed_again(loaded, qapp) -> None:
    tab = _tab(loaded, qapp)
    tab.window_box.setValue(60)
    qapp.processEvents()
    assert tab.profile.window == 60
    assert tab.step_box.maximum() == 60


def test_typing_a_window_leaves_the_step_alone(window, qapp) -> None:
    # Typed digit by digit, "200" passes through 20; that must not clamp the step to it.
    window.load_file(REFERENCE / "pUC19_L09137.2.gb")
    qapp.processEvents()
    tab = _tab(window, qapp)
    tab.step_box.setValue(40)
    tab.window_box.setFocus()
    tab.window_box.selectAll()
    QTest.keyClicks(tab.window_box, "200")
    QTest.keyClick(tab.window_box, Qt.Key.Key_Return)  # the value is taken when editing ends
    qapp.processEvents()
    assert tab.window_box.value() == 200
    assert tab.step_box.value() == 40


def test_a_record_too_short_for_the_tab_says_so(loaded, qapp) -> None:
    tab = _tab(loaded, qapp)
    _back_to_the_file(loaded, qapp)
    loaded.selection.select_range(0, len(tab.source_record()) - 10)
    loaded.delete_selection()
    qapp.processEvents()
    assert tab.profile is None
    assert tab.view.profile is None
    assert str(MIN_WINDOW) in tab.status_label.text() and tab.status_label.isVisibleTo(tab)


def test_the_window_never_grows_past_the_molecule(loaded, qapp) -> None:
    tab = _tab(loaded, qapp)
    assert tab.window_box.maximum() == len(tab.source_record())


def test_an_edit_of_the_source_is_followed(loaded, qapp) -> None:
    tab = _tab(loaded, qapp)
    before = tab.profile.length
    _back_to_the_file(loaded, qapp)
    loaded.selection.select_range(0, 30)
    loaded.delete_selection()
    qapp.processEvents()
    assert tab.profile.length == before - 30


def test_the_curve_keeps_standing_when_the_source_closes(loaded, qapp) -> None:
    tab = _tab(loaded, qapp)
    loaded.close_file(loaded.open_files.files[0])
    qapp.processEvents()
    assert tab.profile is not None
    assert tab.notice.isVisible()


# --- reading and selecting -----------------------------------------------------------------


def test_a_window_is_named_with_its_own_bases(loaded, qapp) -> None:
    tab = _tab(loaded, qapp)
    tab._show_window(3)
    bases = tab.window_bases(3)
    assert len(bases) == tab.profile.window
    assert tab.profile.fractions[3] == pytest.approx(gc_content(bases).fraction)
    assert tab.window_location(3).to_insdc() in tab.readout.text()


def test_a_window_over_the_origin_is_two_segments(loaded, qapp) -> None:
    tab = _tab(loaded, qapp)
    record = tab.source_record()
    assert record.is_circular
    location = tab.window_location(0)  # centred on base 0, so it begins before it
    assert len(location.segments) == 2
    assert location.length == tab.profile.window
    assert tab.window_bases(0) == record.extract(location)


def test_clicking_the_curve_selects_the_window(loaded, qapp) -> None:
    tab = _tab(loaded, qapp)
    index = len(tab.profile.fractions) // 2
    middle = tab.view.height() / 2
    x = next(
        float(x)
        for x in range(tab.view.width())
        if tab.view.window_at(QPointF(x, middle)) == index
    )
    _click(tab, x, middle)
    assert tab.selection.location == tab.window_location(index)
    # The source keeps it, so map and sequence view show it when the file comes back.
    assert tab.source.selected == tab.window_location(index)


def test_the_selection_of_the_source_shows_as_a_band(loaded, qapp) -> None:
    tab = _tab(loaded, qapp)
    tab.selection.select_range(100, 200)
    qapp.processEvents()
    assert tab.view.selected == (100, 200)


# --- drawing and printing ------------------------------------------------------------------


def test_the_curve_draws_no_more_columns_than_it_has_pixels(window, qapp) -> None:
    window.load_file(REFERENCE / "pUC19_L09137.2.gb")
    qapp.processEvents()
    tab = _tab(window, qapp)
    tab.step_box.setValue(1)
    qapp.processEvents()
    layout = layout_curve(tab.profile, width=300, height=120)
    assert len(tab.profile.fractions) > 300
    assert sum(len(run) for run in layout.runs) <= 300


def test_the_layout_is_computed_once_per_profile_and_size(loaded, qapp) -> None:
    tab = _tab(loaded, qapp)
    first = tab.view.layout_now()
    assert first is not None and tab.view.layout_now() is first
    tab.view.resize(tab.view.width() - 40, tab.view.height())
    qapp.processEvents()
    assert tab.view.layout_now() is not first
    before = tab.view.layout_now()
    tab.window_box.setValue(tab.profile.window + 10)
    qapp.processEvents()
    assert tab.view.layout_now() is not before


def test_the_tab_prints(loaded, qapp, tmp_path) -> None:
    tab = _tab(loaded, qapp)
    assert loaded.print_action.isEnabled()  # Ctrl+P prints the curve while it is shown
    target = tmp_path / "curve.pdf"
    printer = QPrinter(QPrinter.PrinterMode.HighResolution)
    printer.setOutputFormat(QPrinter.OutputFormat.PdfFormat)
    printer.setOutputFileName(str(target))
    tab.view.print_to(printer, tab.print_caption())
    assert target.read_bytes().startswith(b"%PDF")
    assert target.stat().st_size > 1000


def test_the_printed_page_says_what_it_shows(loaded, qapp) -> None:
    tab = _tab(loaded, qapp)
    caption = tab.print_caption()
    assert tab.source.path.stem in caption
    assert str(tab.profile.window) in caption and str(tab.profile.step) in caption
