"""One registry of commands behind the menus and the command palette."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtGui import QAction, QKeySequence
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QMenuBar

from gui.command_palette import CommandPalette
from gui.commands import SEPARATOR as S
from gui.commands import CommandRegistry


def test_palette_lists_disabled_commands_with_reason(window):
    palette = CommandPalette(window.commands, window)
    palette.search_edit.setText("save")
    texts = palette.shown_texts()
    assert any(t.startswith(f"File{S}Save") and "Open a file first." in t for t in texts)


def test_disabled_command_does_not_run(window):
    ran = []
    window.save_action.triggered.connect(lambda: ran.append(True))
    palette = CommandPalette(window.commands, window)
    palette.search_edit.setText(f"File{S}Save")
    QTest.keyClick(palette.search_edit, Qt.Key.Key_Return)
    assert ran == []


def test_toggles_show_their_state(loaded):
    # Cut sites start shown, so an item without a check state would fail here.
    assert loaded.show_cuts_action.isChecked()
    palette = CommandPalette(loaded.commands, loaded)
    palette.search_edit.setText("Show Cut Sites")
    item = palette.list.currentItem()
    assert item.checkState() == Qt.CheckState.Checked
    assert not item.flags() & Qt.ItemFlag.ItemIsUserCheckable


def test_search_looks_at_the_path_only(window):
    """Neither the reason a command cannot run nor its shortcut makes it a match."""
    palette = CommandPalette(window.commands, window)
    palette.search_edit.setText("open a file first")
    assert palette.shown_texts() == []


def test_shortcuts_do_not_clash(window):
    assert window.commands.shortcut_clashes() == {}


def test_menu_actions_are_registered_once(window):
    paths = [e.path for e in window.commands.entries()]
    assert len(paths) == len(set(paths)) and f"Edit{S}Undo" in paths
    assert f"View{S}Find a Command" in paths  # no mnemonic, no trailing dots


def test_registry_walks_submenus_and_finds_clashes(qapp):
    bar = QMenuBar()
    top = bar.addMenu("&Tools")
    one = top.addAction("&One...")
    sub = top.addMenu("&More")
    two = sub.addAction("Two")
    one.setShortcut(QKeySequence("Ctrl+T"))
    two.setShortcut(QKeySequence("Ctrl+T"))
    registry = CommandRegistry()
    registry.add_menus(bar)
    registry.add_menus(bar)
    two.setEnabled(False)
    registry.register(QAction("Three", bar), f"Panel{S}Three", lambda: "Not here.")
    entries = {e.path: e for e in registry.entries()}
    assert list(entries) == [f"Tools{S}One", f"Tools{S}More{S}Two", f"Panel{S}Three"]
    assert entries[f"Tools{S}More{S}Two"].reason is None
    entries[f"Panel{S}Three"].action.setEnabled(False)
    assert registry.entries()[-1].reason == "Not here."
    assert registry.shortcut_clashes() == {"Ctrl+T": [f"Tools{S}One", f"Tools{S}More{S}Two"]}


def test_only_runnable_commands_are_chosen(window):
    palette = CommandPalette(window.commands, window)
    palette.search_edit.setText("s")  # the first match, File, Save, cannot run
    assert palette.list.currentItem().data(Qt.ItemDataRole.UserRole).isEnabled()
    QTest.keyClick(palette.search_edit, Qt.Key.Key_Down)
    assert palette.list.currentItem().data(Qt.ItemDataRole.UserRole).isEnabled()


def test_actions_deleted_by_qt_drop_out(qapp):
    bar = QMenuBar()
    menu = bar.addMenu("Recent")
    menu.addAction("old.gb")
    registry = CommandRegistry()
    registry.add_menus(bar)
    menu.clear()  # deletes the actions the menu owns
    menu.addAction("new.gb")
    registry.add_menus(bar)
    assert [e.path for e in registry.entries()] == [f"Recent{S}new.gb"]
    assert registry.shortcut_clashes() == {}


def test_palette_finds_recent_files(window, reference_dir, monkeypatch):
    from core.io import read_file
    from gui.recent_files import remember, summarise

    path = reference_dir / "synthetic_circular.gb"
    remember(summarise(path, read_file(path).records))
    shown = []
    monkeypatch.setattr(CommandPalette, "exec", lambda self: shown.extend(self.shown_texts()))
    window.show_command_palette()
    window.show_command_palette()  # the menu is made anew; the old entries must not linger
    assert shown.count(f"File{S}Open Recent{S}synthetic_circular.gb") == 2


def _choose_in_palette(monkeypatch, query: str) -> None:
    """Let the next palette find ``query`` and run what it chose."""

    def choose(self):
        self.search_edit.setText(query)
        QTest.keyClick(self.search_edit, Qt.Key.Key_Return)

    monkeypatch.setattr(CommandPalette, "exec", choose)


def test_palette_finds_a_feature(loaded, monkeypatch):
    rev_a = 3
    loaded.selection.clear()
    _choose_in_palette(monkeypatch, f"Feature{S}revA")
    loaded.show_command_palette()
    assert loaded.selection.feature_index == rev_a
    assert loaded.selection.location == loaded.current_record.features[rev_a].location


def test_palette_finds_an_enzyme(loaded, monkeypatch):
    cuts = loaded.analysis.cut_sites
    assert cuts
    name = sorted(cut.enzyme.name for cut in cuts)[0]
    first = min((cut for cut in cuts if cut.enzyme.name == name), key=lambda cut: cut.top)
    loaded.selection.clear()
    _choose_in_palette(monkeypatch, f"Enzyme{S}{name}")
    loaded.show_command_palette()
    assert loaded.selection.location == first.site


def test_palette_finds_nothing_without_a_file(window):
    assert window.palette_finds() == []


def test_print_follows_the_tab(window, reference_dir, monkeypatch):
    import gui.tabs
    from gui.tabs.base import TaskTab, TaskTabKind

    printed = []

    class _Printing(TaskTab):
        def __init__(self, main_window, source):
            super().__init__(main_window, source, lambda: "Test")

        def print_contents(self):
            printed.append("task")

    monkeypatch.setattr(gui.tabs, "KINDS", (TaskTabKind("test", lambda: "Test", "gel", _Printing),))
    monkeypatch.setattr(window, "_ask_and_print", lambda _parent, print_on: printed.append("map"))
    window.load_file(reference_dir / "synthetic_circular.gb")
    file = window.open_files.current
    window.print_action.trigger()
    assert printed == ["map"]

    window.open_task("test", file)
    assert window.print_action.isEnabled()
    window.print_action.trigger()
    assert printed == ["map", "task"]

    window.show_file(file)
    window.print_action.trigger()
    assert printed == ["map", "task", "map"]
    # The key is the same on both kinds of tab: Ctrl+P.
    assert window.print_action.shortcut() == QKeySequence(QKeySequence.StandardKey.Print)


def test_print_is_off_on_a_tab_that_cannot_print(window, reference_dir, monkeypatch):
    import gui.tabs
    from gui.tabs.base import TaskTab, TaskTabKind

    class _Silent(TaskTab):
        def __init__(self, main_window, source):
            super().__init__(main_window, source, lambda: "Test")

    monkeypatch.setattr(gui.tabs, "KINDS", (TaskTabKind("test", lambda: "Test", "gel", _Silent),))
    window.load_file(reference_dir / "synthetic_circular.gb")
    file = window.open_files.current
    window.open_task("test", file)
    assert not window.print_action.isEnabled()
    window.show_file(file)
    assert window.print_action.isEnabled()
