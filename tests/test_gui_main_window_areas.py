"""The main window is split into one module per area; each area fills its own main menu."""

from __future__ import annotations

import pytest

from gui.commands import SEPARATOR
from gui.digest_commands import DigestCommands
from gui.figure_commands import FigureCommands
from gui.library_commands import LibraryCommands
from gui.main_window import MainWindow
from gui.map_editor_commands import MapEditorCommands
from gui.multiple_commands import MultipleCommands
from gui.pairwise_commands import PairwiseCommands
from gui.primer_commands import PrimerCommands
from gui.sequencing_commands import SequencingCommands
from gui.structure_commands import StructureCommands

AREAS = (
    PrimerCommands,
    DigestCommands,
    SequencingCommands,
    PairwiseCommands,
    MultipleCommands,
    StructureCommands,
    MapEditorCommands,
    FigureCommands,
    LibraryCommands,
)
TITLES = {
    "file": "File",
    "edit": "Edit",
    "view": "View",
    "sequence": "Sequence",
    "primers": "Primers",
    "cloning": "Cloning",
    "alignment": "Alignment",
    "help": "Help",
}


def _own(area: type) -> set[str]:
    return {name for name in vars(area) if not name.startswith("__")}


@pytest.mark.parametrize("area", AREAS, ids=lambda area: area.__name__)
def test_every_area_fills_its_menu(window: MainWindow, area: type) -> None:
    (builder,) = [n for n in _own(area) if n.startswith("_build_") and n.endswith("_actions")]
    (items,) = [n for n in _own(area) if n.endswith("_menu_items")]
    paths = {entry.action: entry.path for entry in window.commands.entries()}
    entries = [(key, action) for key, action in getattr(window, items)() if action is not None]
    assert entries, builder
    for key, action in entries:
        for each in [action] if action.menu() is None else action.menu().actions():
            if not each.isVisible():  # secondary structures, without ViennaRNA
                continue
            assert paths[each].startswith(TITLES[key] + SEPARATOR), paths[each]


def test_main_window_keeps_no_area_methods() -> None:
    for area in AREAS:
        assert not _own(MainWindow) & _own(area), area.__name__


def test_menu_bar_has_the_eight_menus(window: MainWindow) -> None:
    titles = [action.text().replace("&", "") for action in window.menuBar().actions()]
    assert titles == list(TITLES.values())
