"""The kinds of task tabs (digest, alignment, ...): one line each, in menu order.

A task tab works on one open file, its source, and opens beside the file tabs
(:meth:`gui.main_window.MainWindow.open_task`); see :mod:`gui.tabs.base`. Management and
settings work on no file and are open at most once.
"""

from __future__ import annotations

from gui.tabs import (
    folder,
    gc,
    manage,
    map_editor,
    multiple,
    pairwise,
    sequencing,
    settings,
    structure,
)
from gui.tabs.base import TaskTabKind
from gui.tabs.digest import DigestTab, digest_title

KINDS: tuple[TaskTabKind, ...] = (
    TaskTabKind("digest", digest_title, "gel", DigestTab),
    TaskTabKind("sequencing", sequencing.title, "reads", sequencing.SequencingTab),
    TaskTabKind("pairwise", pairwise.title, "pairwise", pairwise.PairwiseTab),
    TaskTabKind("multiple", multiple.title, "multiple", multiple.MultipleTab),
    TaskTabKind("structure", structure.title, "structure", structure.StructureTab),
    TaskTabKind("gc", gc.title, "curve", gc.GcTab),
    TaskTabKind("map_editor", map_editor.kind_title, "edit", map_editor.MapEditorTab),
    TaskTabKind("folder", folder.title, "find", folder.FolderTab),
    TaskTabKind("manage", manage.title, "library", manage.ManageTab),
    TaskTabKind("settings", settings.title, "settings", settings.SettingsTab),
)
