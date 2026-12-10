"""A tab for each open file: switching, undo per file, closing and quitting."""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest
from PySide6.QtCore import QPoint, Qt
from PySide6.QtGui import QAction, QColor, QPalette
from PySide6.QtTest import QTest
from PySide6.QtWidgets import (
    QApplication,
    QFileDialog,
    QMessageBox,
    QStyle,
    QTabBar,
    QToolBar,
)

import gui.tabs
from core.analysis import RecordKind
from core.io import FileFormat, SequenceFileError, write_file
from core.model import SequenceRecord, Topology
from gui.command_palette import CommandPalette
from gui.file_tabs import HOME_TAB
from gui.main_window import MainWindow
from gui.map_view import MapMode
from gui.tabs.base import TaskTab, TaskTabKind
from gui.theme import apply_theme
from gui.tokens import DARK, LIGHT


@pytest.fixture
def two_files(window: MainWindow, reference_dir: Path, tmp_path: Path) -> tuple[Path, Path]:
    """The window with a plasmid and a file of two linear fragments open, the second
    one shown."""
    plasmid = tmp_path / "construct.gb"
    shutil.copy(reference_dir / "synthetic_circular.gb", plasmid)
    fragments = tmp_path / "fragments.fasta"
    shutil.copy(reference_dir / "two_fragments.fasta", fragments)
    window.load_file(plasmid)
    window.load_file(fragments)
    return plasmid, fragments


def _answer(monkeypatch, *answers: QMessageBox.StandardButton) -> list[str]:
    """Answer the questions about unsaved changes in turn; returns what was asked."""
    pending = list(answers)
    asked: list[str] = []

    def question(*args, **kwargs):
        asked.append(args[2])
        return pending.pop(0)

    monkeypatch.setattr(QMessageBox, "question", question)
    return asked


def test_each_file_gets_a_tab(window: MainWindow, two_files) -> None:
    plasmid, fragments = two_files
    tabs = window.file_tabs
    assert tabs.count() == 3  # the start page and two files
    assert [tabs.tabText(i) for i in (1, 2)] == ["construct.gb", "fragments.fasta"]
    assert tabs.tabToolTip(1) == str(plasmid)
    assert window.document.path == fragments
    assert tabs.currentIndex() == 2

    tabs.setCurrentIndex(1)  # as a click on the tab does
    assert window.document.path == plasmid
    assert window.current_record.name == "SYNTH_CIRC"
    assert window.windowTitle() == "construct.gb[*] - Klados"


def test_opening_an_open_file_shows_its_tab(window: MainWindow, two_files) -> None:
    plasmid, _ = two_files
    document = window.open_files.files[0].document
    window.selection.select_range(0, 0)
    window.insert_bases("A")  # in fragments.fasta
    result = window.load_file(plasmid)
    assert result.path == plasmid
    assert len(window.open_files) == 2
    assert window.document is document  # not read again
    assert window.file_tabs.currentIndex() == 1


def test_a_tab_shows_its_file_as_it_was_left(window: MainWindow, two_files) -> None:
    window.header.record_combo.setCurrentIndex(1)
    window.selection.select_range(3, 9)
    second = window.current_record
    window.file_tabs.setCurrentIndex(1)
    window.set_map_mode(MapMode.LINEAR)
    window.selection.select_feature(0, window.current_record.features[0].location)

    window.file_tabs.setCurrentIndex(2)
    assert window.current_record is second
    assert window.header.record_combo.currentIndex() == 1
    assert window.selection.location.to_insdc() == "4..9"
    assert window.selection.feature_index is None

    window.file_tabs.setCurrentIndex(1)
    assert window.map_view.mode is MapMode.LINEAR
    assert window.selection.feature_index == 0
    assert window.feature_view.currentIndex().row() == 0


def test_the_scroll_position_is_kept_per_tab(window: MainWindow, qapp, tmp_path: Path) -> None:
    long_file = tmp_path / "long.gb"
    write_file([SequenceRecord("long", "ACGT" * 5000, Topology.CIRCULAR)], long_file)
    window.load_file(long_file)
    qapp.processEvents()
    view = window.sequence_view
    view.scroll_to_base(12_000)
    top = view.top_base()
    assert top > 10_000
    other = tmp_path / "other.gb"
    write_file([SequenceRecord("other", "ACGT" * 5000, Topology.CIRCULAR)], other)
    window.load_file(other)
    assert view.top_base() == 0
    window.file_tabs.setCurrentIndex(1)
    assert view.top_base() == top


def test_undo_belongs_to_the_tab(window: MainWindow, two_files) -> None:
    window.file_tabs.setCurrentIndex(1)
    length = len(window.current_record)
    window.selection.select_range(0, 0)
    window.insert_bases("GG")
    assert window.undo_action.isEnabled()
    assert window.file_tabs.tabText(1) == "construct.gb*"
    assert window.isWindowModified()

    window.file_tabs.setCurrentIndex(2)
    assert not window.undo_action.isEnabled()
    assert not window.isWindowModified()
    assert window.undo_action.text() == "&Undo"

    window.file_tabs.setCurrentIndex(1)
    assert window.undo_action.isEnabled()
    assert window.undo_action.text() == "&Undo Insert 2 bp"
    window.undo_action.trigger()
    assert len(window.current_record) == length
    assert window.file_tabs.tabText(1) == "construct.gb"


def test_record_types_are_set_per_file(window: MainWindow, two_files) -> None:
    window.set_record_kind(0, RecordKind.PRIMER)
    assert window.record_kind(0).kind is RecordKind.PRIMER
    window.file_tabs.setCurrentIndex(1)
    assert window.record_kind(0).kind is RecordKind.SEQUENCE
    window.file_tabs.setCurrentIndex(2)
    assert window.record_kind(0).kind is RecordKind.PRIMER


def test_switching_back_reuses_the_analysis(window: MainWindow, two_files) -> None:
    window.file_tabs.setCurrentIndex(1)
    search = window.analysis.result.search
    assert search is not None
    window.file_tabs.setCurrentIndex(2)
    assert window.analysis.record is window.current_record
    window.file_tabs.setCurrentIndex(1)
    assert window.analysis.result.search is search
    # The digest follows the tab.
    assert window.analysis.record is window.current_record


def test_closing_asks_about_unsaved_changes(window: MainWindow, two_files, monkeypatch) -> None:
    buttons = QMessageBox.StandardButton
    plasmid, fragments = two_files
    window.file_tabs.setCurrentIndex(1)
    window.selection.select_range(0, 0)
    window.insert_bases("A")
    window.file_tabs.setCurrentIndex(2)

    asked = _answer(monkeypatch, buttons.Cancel, buttons.Discard)
    # The close button of a tab that is not shown: the tab is shown, then asked about.
    window.file_tabs.tabCloseRequested.emit(1)
    assert asked == ["construct.gb has unsaved changes. Save them?"]
    assert len(window.open_files) == 2
    assert window.document.path == plasmid

    window.file_tabs.tabCloseRequested.emit(1)
    assert len(window.open_files) == 1
    assert window.document.path == fragments  # the neighbour is shown
    assert window.file_tabs.count() == 2

    assert window.close_file()  # unchanged: no question
    assert len(asked) == 2
    assert window.document is None
    assert window.pages.currentWidget() is window.placeholder
    assert window.file_tabs.currentIndex() == 0  # the start page
    assert window.current_record is None
    assert window.analysis.record is None


def test_closing_the_shown_tab_shows_the_next(window: MainWindow, two_files, tmp_path) -> None:
    third = tmp_path / "third.gb"
    write_file([SequenceRecord("third", "ACGT" * 30, Topology.CIRCULAR)], third)
    window.load_file(third)
    window.file_tabs.setCurrentIndex(2)
    assert window.close_file()
    assert window.document.path == third
    assert window.close_file()
    assert window.document.path.name == "construct.gb"


def test_quitting_asks_for_every_unsaved_file(window: MainWindow, two_files, monkeypatch) -> None:
    buttons = QMessageBox.StandardButton
    for tab in (1, 2):
        window.file_tabs.setCurrentIndex(tab)
        window.selection.select_range(0, 0)
        window.insert_bases("A")
    asked = _answer(monkeypatch, buttons.Discard, buttons.Cancel)
    assert not window.close()
    assert asked == [
        "construct.gb has unsaved changes. Save them?",
        "fragments.fasta has unsaved changes. Save them?",
    ]
    assert window.isVisible()


def test_save_as_onto_a_file_open_in_another_tab(window: MainWindow, two_files) -> None:
    plasmid, _ = two_files
    with pytest.raises(SequenceFileError, match="open in another tab"):
        window.save_as(plasmid, FileFormat.GENBANK)


def test_save_as_renames_the_tab(window: MainWindow, two_files, tmp_path: Path) -> None:
    window.save_as(tmp_path / "renamed.gb", FileFormat.GENBANK)
    assert window.file_tabs.tabText(2) == "renamed.gb"


def test_files_of_the_same_name_name_their_folder(
    window: MainWindow, reference_dir: Path, tmp_path: Path
) -> None:
    for folder in ("first", "second"):
        (tmp_path / folder).mkdir()
        shutil.copy(reference_dir / "synthetic_circular.gb", tmp_path / folder / "a.gb")
        window.load_file(tmp_path / folder / "a.gb")
    texts = [window.file_tabs.tabText(i) for i in (1, 2)]
    assert texts == ["a.gb (first)", "a.gb (second)"]


def test_the_start_page_is_a_tab(window: MainWindow, two_files, qapp) -> None:
    tabs = window.file_tabs
    assert tabs.currentIndex() == 2
    assert tabs.tabText(0) == ""
    assert not tabs.tabIcon(0).isNull()
    assert tabs.tabToolTip(0).startswith("Start page (")
    side = tabs.style().styleHint(QStyle.StyleHint.SH_TabBar_CloseButtonPosition, None, tabs)
    position = QTabBar.ButtonPosition(side)
    assert tabs.tabButton(0, position) is None  # it cannot be closed
    assert tabs.tabButton(1, position) is not None
    view_menu = next(a.menu() for a in window.menuBar().actions() if a.text() == "&View")
    assert window.home_action in view_menu.actions()

    window.selection.select_range(2, 5)
    tabs.setCurrentIndex(0)
    assert window.pages.currentWidget() is window.placeholder
    assert window.document is None
    assert window.current_record is None
    assert window.analysis.record is None
    assert len(window.open_files) == 2  # nothing closed
    assert not window.save_action.isEnabled()
    assert window.windowTitle() == "Klados"

    window.show_next_tab(-1)  # round to the last tab
    assert window.document.path.name == "fragments.fasta"
    assert window.selection.location.to_insdc() == "3..5"
    window.home_action.trigger()
    assert tabs.currentIndex() == 0
    window.next_tab_action.trigger()
    assert window.document.path.name == "construct.gb"


def _press(qapp, window: MainWindow, action: QAction, key, modifier) -> None:
    """Press a shortcut of the window, or trigger its action where the window does not
    get the keys.

    Whether a window really becomes the active one depends on the platform and on what
    else is in front: the offscreen platform hands it the keys, a real window manager
    may not. The shortcut itself is checked by the caller, so falling back keeps the
    rest of the test meaningful instead of skipping it. The event loop is not spun
    waiting for the window: that would also run deferred deletions from earlier tests.
    """
    window.activateWindow()
    if QApplication.activeWindow() is window:
        QTest.keyClick(window, key, modifier)
    else:
        action.trigger()
    qapp.processEvents()


def test_start_page_keeps_the_menu_bar(
    window: MainWindow, qapp, reference_dir: Path, monkeypatch
) -> None:
    assert window.pages.currentWidget() is window.placeholder
    assert not window.menuBar().isHidden()
    assert not window.findChildren(QToolBar)  # the tab row and the header took its place
    path = reference_dir / "synthetic_circular.gb"
    monkeypatch.setattr(QFileDialog, "getOpenFileNames", lambda *args: ([str(path)], ""))
    _press(qapp, window, window.open_action, Qt.Key.Key_O, Qt.KeyboardModifier.ControlModifier)
    assert window.document is not None and window.document.path == path
    _press(qapp, window, window.home_action, Qt.Key.Key_Home, Qt.KeyboardModifier.AltModifier)
    assert window.pages.currentWidget() is window.placeholder
    assert not window.menuBar().isHidden()
    for action in (window.open_action, window.quit_action, window.home_action):
        assert action in window.actions()


def test_file_actions_say_why_on_the_start_page(window: MainWindow, qapp, monkeypatch) -> None:
    shown = []
    monkeypatch.setattr(CommandPalette, "exec", lambda palette: shown.append(palette) or 0)
    _press(
        qapp,
        window,
        window.command_palette_action,
        Qt.Key.Key_K,
        Qt.KeyboardModifier.ControlModifier,
    )
    assert shown
    entry = next(e for e in window.commands.entries() if e.action is window.save_action)
    assert not window.save_action.isEnabled()
    assert entry.reason == "Open a file first."


def _drag(qapp, tabs: QTabBar, index: int, distance: int) -> None:
    """Drag a tab sideways in small steps, as a hand would."""
    qapp.processEvents()  # the row is laid out for the tabs it has, before a hand comes
    start = tabs.tabRect(index).center()
    QTest.mousePress(tabs, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, start)
    for step in range(1, 21):
        QTest.mouseMove(tabs, start + QPoint(distance * step // 20, 0))
    end = start + QPoint(distance, 0)
    QTest.mouseRelease(tabs, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, end)
    qapp.processEvents()


def test_file_tabs_can_be_dragged_but_not_before_the_start_page(
    window: MainWindow, two_files, qapp, tmp_path: Path
) -> None:
    third = tmp_path / "third.gb"
    write_file([SequenceRecord("third", "ACGT" * 30, Topology.CIRCULAR)], third)
    window.load_file(third)
    tabs = window.file_tabs
    moves = []
    tabs.tabMoved.connect(lambda source, target: moves.append((source, target)))

    def names() -> list[str]:
        return [tabs.tabText(i) for i in range(tabs.count())]

    _drag(qapp, tabs, 3, -2000)  # far beyond the start page
    assert names() == ["", "third.gb", "construct.gb", "fragments.fasta"]
    assert all(HOME_TAB not in move for move in moves)  # held back, not put back
    assert [file.path.name for file in window.open_files.files] == names()[1:]
    assert window.document.path == third  # the dragged tab stays the one shown

    # The start page does not move; pressing it only shows it.
    _drag(qapp, tabs, HOME_TAB, 600)
    assert names() == ["", "third.gb", "construct.gb", "fragments.fasta"]
    assert window.document is None

    # The new order counts: closing shows the tab now to the right.
    tabs.setCurrentIndex(1)
    assert window.close_file()
    assert window.document.path.name == "construct.gb"


def test_the_message_window_is_kept_per_tab(
    window: MainWindow, reference_dir: Path, tmp_path: Path
) -> None:
    plasmid = tmp_path / "export.fasta"
    plasmid.write_text(">pUC19 cloning vector\n" + "ACGTTGCA" * 400 + "\n", encoding="utf-8")
    window.load_file(plasmid)  # with a message: taken to be circular
    dock = window.messages_dock
    assert dock.isHidden()  # opening a file does not open it
    dock.show()
    window.load_file(reference_dir / "pBR322_J01749.1.gb")  # without messages
    assert dock.isHidden()

    window.file_tabs.setCurrentIndex(1)
    assert not dock.isHidden()
    assert "taken to be circular" in window.message_list.item(0).text()

    dock.hide()  # closed by the user: it stays closed for that file
    window.file_tabs.setCurrentIndex(2)
    window.file_tabs.setCurrentIndex(1)
    assert dock.isHidden()
    assert window.message_list.count() == 1  # still there to open from the View menu
    dock.show()
    window.show_start_page()
    assert dock.isHidden()
    window.file_tabs.setCurrentIndex(1)
    assert not dock.isHidden()


def test_task_tabs_sit_beside_file_tabs(
    window: MainWindow, two_files, qapp, tmp_path: Path, monkeypatch
) -> None:
    kind = TaskTabKind("test", lambda: "Test", "gel", lambda w, s: TaskTab(w, s, lambda: "Test"))
    monkeypatch.setattr(gui.tabs, "KINDS", (kind,))
    tabs = window.file_tabs
    task = window.open_task("test", window.open_files.files[0])
    _drag(qapp, tabs, tabs.count() - 1, -2000)  # held back behind the start page
    assert tabs.tabData(HOME_TAB) is None and tabs.tabData(1) is task
    assert window.pages.currentWidget() is task

    third = tmp_path / "third.gb"
    write_file([SequenceRecord("third", "ACGT" * 30, Topology.CIRCULAR)], third)
    window.load_file(third)  # after the last file, the task stays where it was put
    assert [tabs.tabData(i) for i in range(1, tabs.count())] == [task, *window.open_files.files]


def test_search_field_opens_the_palette(window: MainWindow, monkeypatch) -> None:
    shown = []
    monkeypatch.setattr(CommandPalette, "exec", lambda palette: shown.append(palette))
    search = window.tabs_row.search
    assert search.text().startswith("Search or command")
    search.click()
    assert len(shown) == 1


def test_plus_shows_only_with_an_open_file(window: MainWindow, tmp_path) -> None:
    plus = window.tabs_row.plus
    assert plus.isHidden()
    path = tmp_path / "one.gb"
    write_file([SequenceRecord("one", "ACGT" * 30, Topology.CIRCULAR)], path)
    window.load_file(path)
    assert not plus.isHidden()
    window.show_start_page()  # the file stays open
    assert not plus.isHidden()
    window.show_file(window.open_files.files[0])
    assert window.close_file()
    assert plus.isHidden()


def test_plus_opens_a_file(window: MainWindow, monkeypatch) -> None:
    asked = []
    monkeypatch.setattr(
        QFileDialog, "getOpenFileNames", lambda *args: asked.append(True) or ([], "")
    )
    window.tabs_row.plus.click()
    assert asked == [True]


def test_tab_row_follows_dark_mode(window: MainWindow, qapp) -> None:
    row = window.tabs_row
    assert row.palette().color(QPalette.ColorRole.Window) == QColor(LIGHT.shell)
    apply_theme(qapp, dark=True)
    try:
        qapp.processEvents()
        assert row.palette().color(QPalette.ColorRole.Window) == QColor(DARK.shell)
        assert row.palette().color(QPalette.ColorRole.WindowText) == QColor(DARK.shell_text)
    finally:
        apply_theme(qapp, dark=False)


@pytest.mark.parametrize("dark", [False, True], ids=["light", "dark"])
def test_the_chosen_tab_lies_on_the_document_ground(window: MainWindow, qapp, dark) -> None:
    from PySide6.QtGui import QIcon

    t = DARK if dark else LIGHT
    apply_theme(qapp, dark=dark)
    try:
        qapp.processEvents()
        tabs = window.tabs_row.tabs
        rect = tabs.tabRect(HOME_TAB)
        fill = QColor(tabs.grab().toImage().pixel(rect.left() + 4, rect.center().y()))
        assert fill.name() == t.ground.lower()  # graphite and ground are close in the dark

        def inks(state: QIcon.State) -> set[str]:
            image = tabs.tabIcon(HOME_TAB).pixmap(24, QIcon.Mode.Normal, state).toImage()
            pixels = (image.pixelColor(x, y) for x in range(24) for y in range(24))
            return {colour.name() for colour in pixels if colour.alpha() == 255}

        assert inks(QIcon.State.On) == {t.text.lower()}  # on the ground of the document
        assert inks(QIcon.State.Off) == {t.shell_text.lower()}  # on graphite
    finally:
        apply_theme(qapp, dark=False)


@pytest.mark.parametrize("dark", [False, True], ids=["light", "dark"])
def test_the_close_button_follows_its_tab(loaded: MainWindow, qapp, dark) -> None:
    from PySide6.QtWidgets import QApplication

    t = DARK if dark else LIGHT
    apply_theme(qapp, dark=dark)
    try:
        tabs = loaded.tabs_row.tabs
        index = tabs.currentIndex()
        button = tabs.tabButton(index, tabs._close_side())
        window = QPalette.ColorRole.Window
        assert button.palette().color(window) == QApplication.palette().color(window)
        tabs.setCurrentIndex(HOME_TAB)
        assert button.palette().color(window).name() == t.shell.lower()  # graphite again
    finally:
        apply_theme(qapp, dark=False)


def test_a_shortened_chosen_tab_fits_in_semibold(
    window: MainWindow, qapp, reference_dir: Path, tmp_path: Path
) -> None:
    from PySide6.QtWidgets import QStyle, QStyleOptionTab

    tabs = window.tabs_row.tabs
    for number in range(8):
        path = tmp_path / f"a_long_construct_name_with_insert_number_{number}.gb"
        shutil.copy(reference_dir / "synthetic_circular.gb", path)
        window.load_file(path)
    for width in range(900, 1600, 20):  # the slack the shortening leaves varies
        window.resize(width, 1000)
        qapp.processEvents()
        option = QStyleOptionTab()
        tabs.initStyleOption(option, tabs.currentIndex())
        room = tabs.style().subElementRect(QStyle.SubElement.SE_TabBarTabText, option, tabs)
        assert "\u2026" in option.text  # shortened at all
        assert tabs._bold_metrics().horizontalAdvance(option.text) <= room.width(), width


def test_the_chosen_tab_with_room_is_not_shortened(loaded: MainWindow, qapp) -> None:
    from PySide6.QtWidgets import QStyleOptionTab

    tabs = loaded.tabs_row.tabs
    index = tabs.currentIndex()
    # Letter by letter: a width that ends in a fraction must not be a pixel short.
    for length in range(1, 33):
        name = "Sekundärstruktur, Alignment, a-z"[:length]
        tabs.setTabText(index, name)
        qapp.processEvents()
        option = QStyleOptionTab()
        tabs.initStyleOption(option, index)
        assert option.text == name
