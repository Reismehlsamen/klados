"""The right-click menu of the map, the sequence and the feature table.

A right-click first selects what lies under the pointer (the views do that); the menu
then offers what fits the selection, in sections with a heading: the selection itself,
the feature, primer or ORF it is, and the view. The entries are the window's menu
actions, so they are named, enabled and explained the way the menus are.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Literal

from PySide6.QtCore import QCoreApplication
from PySide6.QtGui import QAction
from PySide6.QtWidgets import QMenu

if TYPE_CHECKING:
    from gui.main_window import MainWindow

Target = Literal["feature", "cut", "primer", "orf", "range", "none"]


def _tr(text: str) -> str:
    return QCoreApplication.translate("ContextMenu", text)


def target_of_selection(window: MainWindow) -> Target:
    """What the selection of the window is: a feature, a cut site, a primer site, an
    ORF, a free range of bases, or nothing (no bases, at most a cursor)."""
    selection = window.selection
    location = selection.location
    if selection.feature_index is not None:
        return "feature"
    if location is None or location.length == 0:
        return "none"
    if window.selected_primer_site() is not None:
        return "primer"
    if window.selected_orf() is not None:
        return "orf"
    if any(cut.site == location for cut in window.map_view.cut_sites):
        return "cut"
    return "range"


def context_menu(window: MainWindow, target: Target) -> QMenu:
    """A menu of the actions that fit ``target``, in sections with headings."""
    w = window
    menu = QMenu(window)
    # ``None`` is a plain line between groups of one section.
    sections: list[tuple[str, list[QAction | None]]] = []
    if target == "none":
        sections.append((_tr("Sequence"), [w.paste_action, w.insert_action, w.select_all_action]))
    else:
        # The clipboard first, in the order of every editor: cut, copy, paste, delete.
        if target == "range":
            selection: list[QAction | None] = [
                w.cut_action,
                w.copy_action,
                w.copy_reverse_action,
                w.paste_action,
                w.delete_action,
            ]
        else:
            selection = [w.copy_action, w.copy_reverse_action]
        selection += [None, w.design_primers_action, w.new_feature_action]
        selection.append(w.feature_translation_action)
        if target in ("range", "feature"):
            selection.append(w.structure_action)
        sections.append((_tr("Selection"), selection))
    if target == "feature":
        sections.append(
            (
                _tr("Feature"),
                [
                    w.edit_feature_action,
                    w.delete_feature_action,
                    w.copy_translation_action,
                    w.add_to_library_action,
                ],
            )
        )
    elif target == "primer":
        sections.append((_tr("Primer"), [w.add_primer_site_action]))
    elif target == "orf":
        sections.append((_tr("ORF"), [w.add_orf_action]))
    sections.append((_tr("View"), [w.show_cuts_action, w.show_orfs_action, w.show_primers_action]))
    for title, actions in sections:
        menu.addSection(title)
        for action in actions:
            if action is None:
                menu.addSeparator()
            else:
                menu.addAction(action)
    return menu
