"""The command palette: every command, found by typing a few letters of its name.

It lists what the command registry (:mod:`gui.commands`) holds, under the path that leads
there ("Enzymes, Digest"), so the user need not remember where a command lives. A command
that cannot run now is listed greyed, with the reason, and Return does nothing on it; a
toggle shows whether it is on. Every word typed must occur in the path, in any order and
case, so "dig enz" finds the digest. Return runs the chosen command; Escape closes the
palette. The palette only finds and runs actions; what they do is the main window's.

Besides commands it finds things in the record shown, given as :class:`Find` entries
("Feature, lacZ", "Enzyme, EcoRI", as the paths of commands read): choosing one selects it.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass

from PySide6.QtCore import QEvent, QObject, Qt
from PySide6.QtGui import QAction, QKeyEvent, QKeySequence
from PySide6.QtWidgets import (
    QDialog,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QVBoxLayout,
    QWidget,
)

from gui.commands import CommandRegistry
from gui.icons import icon
from gui.spacing import SPACE_S

_ACTION_ROLE = Qt.ItemDataRole.UserRole  # a QAction, or what a Find runs
_PATH_ROLE = Qt.ItemDataRole.UserRole + 1  # what the search looks at


@dataclass(frozen=True)
class Find:
    """Something of the record shown that the palette finds by name."""

    path: str  # the feature or enzyme under its heading; the search looks at this only
    detail: str  # shown beside it: "CDS, 1..120"
    run: Callable[[], None]  # selects it


def matches(query: str, text: str) -> bool:
    """Whether every word of ``query`` occurs in ``text``, ignoring case."""
    haystack = text.casefold()
    return all(word in haystack for word in query.casefold().split())


class CommandPalette(QDialog):
    """A search field over the list of commands; Return runs the one chosen."""

    def __init__(
        self,
        registry: CommandRegistry,
        parent: QWidget | None = None,
        finds: Sequence[Find] = (),
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle(self.tr("Find a Command"))
        self.search_edit = QLineEdit()
        self.search_edit.setPlaceholderText(self.tr("Type a command, for example digest"))
        self.search_edit.addAction(icon("find"), QLineEdit.ActionPosition.LeadingPosition)
        self.search_edit.installEventFilter(self)
        self.list = QListWidget()
        self.list.setUniformItemSizes(True)
        self.list.itemActivated.connect(self._run)
        for entry in registry.entries():
            action = entry.action
            text = entry.path
            shortcut = action.shortcut().toString(QKeySequence.SequenceFormat.NativeText)
            if shortcut:
                text += f"    {shortcut}"
            if entry.reason:
                text += f" \u2014 {entry.reason}"
            item = QListWidgetItem(action.icon(), text)
            item.setData(_ACTION_ROLE, action)
            item.setData(_PATH_ROLE, entry.path)
            item.setToolTip(action.toolTip())
            flags = item.flags() & ~Qt.ItemFlag.ItemIsUserCheckable
            if not action.isEnabled():
                flags &= ~Qt.ItemFlag.ItemIsEnabled  # greyed by the palette's disabled colours
            item.setFlags(flags)
            if action.isCheckable():
                checked = action.isChecked()
                item.setCheckState(Qt.CheckState.Checked if checked else Qt.CheckState.Unchecked)
            self.list.addItem(item)
        for find in finds:
            item = QListWidgetItem(f"{find.path}    {find.detail}" if find.detail else find.path)
            item.setData(_ACTION_ROLE, find.run)
            item.setData(_PATH_ROLE, find.path)
            self.list.addItem(item)
        self.search_edit.textChanged.connect(self._filter)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(SPACE_S, SPACE_S, SPACE_S, SPACE_S)
        layout.setSpacing(SPACE_S)
        layout.addWidget(self.search_edit)
        layout.addWidget(self.list)
        self.resize(560, 420)
        self._filter("")

    def shown_texts(self) -> list[str]:
        return [
            self.list.item(row).text()
            for row in range(self.list.count())
            if not self.list.item(row).isHidden()
        ]

    def _filter(self, query: str) -> None:
        first = None
        for row in range(self.list.count()):
            item = self.list.item(row)
            hidden = not matches(query, item.data(_PATH_ROLE))
            item.setHidden(hidden)
            if not hidden and first is None and item.flags() & Qt.ItemFlag.ItemIsEnabled:
                first = item
        self.list.setCurrentItem(first)

    def eventFilter(self, watched: QObject, event: QEvent) -> bool:
        # Arrows and Return work from the search field, which keeps the focus.
        if (
            watched is self.search_edit
            and isinstance(event, QKeyEvent)
            and event.type() == QEvent.Type.KeyPress
        ):
            if event.key() in (Qt.Key.Key_Up, Qt.Key.Key_Down):
                self._step(-1 if event.key() == Qt.Key.Key_Up else 1)
                return True
            if event.key() in (Qt.Key.Key_Return, Qt.Key.Key_Enter):
                if self.list.currentItem() is not None:
                    self._run(self.list.currentItem())
                return True
        return super().eventFilter(watched, event)

    def _step(self, direction: int) -> None:
        # Commands that cannot run are shown for their reason, not to be chosen.
        rows = [
            r
            for r in range(self.list.count())
            if not self.list.item(r).isHidden()
            and self.list.item(r).flags() & Qt.ItemFlag.ItemIsEnabled
        ]
        if not rows:
            return
        current = self.list.currentRow()
        position = rows.index(current) + direction if current in rows else 0
        self.list.setCurrentRow(rows[max(0, min(position, len(rows) - 1))])

    def _run(self, item: QListWidgetItem) -> None:
        target: QAction | Callable[[], None] = item.data(_ACTION_ROLE)
        if isinstance(target, QAction):
            if not target.isEnabled():
                return
            self.accept()
            # After the palette is closed, so that a dialog the command opens is on top.
            target.trigger()
            return
        self.accept()
        target()
