"""The command palette finds menu commands by name and runs them."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtTest import QTest

from gui.command_palette import CommandPalette, matches
from gui.commands import SEPARATOR as S
from gui.main_window import MainWindow


def test_matches_every_word_in_any_order_and_case() -> None:
    assert matches("dig enz", f"Enzymes{S}Digest")
    assert matches("", "anything")
    assert not matches("digest primer", f"Enzymes{S}Digest")


def test_return_runs_the_first_match(window: MainWindow) -> None:
    ran = []
    window.home_action.triggered.connect(lambda: ran.append(True))
    palette = CommandPalette(window.commands, window)
    QTest.keyClicks(palette.search_edit, "start page")
    assert palette.shown_texts()[0].startswith(f"View{S}Start Page")
    QTest.keyClick(palette.search_edit, Qt.Key.Key_Return)
    assert ran == [True]
