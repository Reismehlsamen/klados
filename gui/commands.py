"""Every command of the window in one place: its path, its action, and why it cannot run.

The menus are read once into the registry; actions outside the menus (task tabs, panel
tools) are registered by hand. The command palette lists only what the registry holds.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass

import shiboken6
from PySide6.QtGui import QAction, QKeySequence
from PySide6.QtWidgets import QMenu, QMenuBar

SEPARATOR = " \u203a "  # a single right-pointing angle quotation mark

WhyNot = Callable[[], str | None]


@dataclass(frozen=True)
class Entry:
    path: str
    action: QAction
    #: Why the action cannot run now; ``None`` while it can, or when nobody said why.
    reason: str | None


def _title(text: str) -> str:
    """A menu text without its mnemonic and without the dots that promise a dialog."""
    return text.replace("&&", "\0").replace("&", "").replace("\0", "&").rstrip(".…").strip()


class CommandRegistry:
    def __init__(self) -> None:
        self._commands: dict[QAction, tuple[str, WhyNot | None]] = {}

    def register(self, action: QAction, path: str, why_not: WhyNot | None = None) -> QAction:
        self._commands[action] = (path, why_not)
        return action

    def add_menus(
        self, menu_bar: QMenuBar, why_not: Mapping[QAction, WhyNot] | None = None
    ) -> None:
        """Register every action of every menu and submenu that is not registered yet,
        under the path of menu titles; ``why_not`` gives the reasons of some of them."""
        reasons = why_not or {}
        self._drop_deleted()

        def walk(menu: QMenu, path: str) -> None:
            for action in menu.actions():
                if action.isSeparator():
                    continue
                title = f"{path}{SEPARATOR}{_title(action.text())}"
                if action.menu() is not None:
                    walk(action.menu(), title)
                elif action.text() and action not in self._commands:
                    self.register(action, title, reasons.get(action))

        for top in menu_bar.actions():
            if top.menu() is not None:
                walk(top.menu(), _title(top.text()))

    def entries(self) -> list[Entry]:
        """All visible commands, those that cannot run now included."""
        self._drop_deleted()
        return [
            Entry(path, action, None if action.isEnabled() or why_not is None else why_not())
            for action, (path, why_not) in self._commands.items()
            if action.isVisible()
        ]

    def shortcut_clashes(self) -> dict[str, list[str]]:
        """Keys given to more than one command, with the paths of those commands."""
        self._drop_deleted()
        paths: dict[str, list[str]] = {}
        for action, (path, _why_not) in self._commands.items():
            for key in action.shortcuts():
                paths.setdefault(key.toString(QKeySequence.SequenceFormat.PortableText), []).append(
                    path
                )
        return {key: found for key, found in paths.items() if len(found) > 1}

    def _drop_deleted(self) -> None:
        """Forget actions Qt has deleted, such as those of a menu that is made anew."""
        self._commands = {a: c for a, c in self._commands.items() if shiboken6.isValid(a)}
