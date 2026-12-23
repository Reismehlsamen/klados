"""The folder tab: the files of a folder in an index (``core/index.py``), searched.

It works on no file and is open at most once, like Manage and Settings. The index lies
in the per-user application data folder and holds the folder it was last pointed at, so
the tab finds it again after being closed. Reading a folder runs in the window's thread:
a scan reads only files that changed, and sequence files are small.

Choosing the folder and reading it again are actions of the window
(``gui/folder_commands.py``), so the command palette lists them. The search field and its
button are not: a search without a query is no command.

Text or bases is switched by hand, as in the search bar, because many names are valid
sequences.
"""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Any

from PySide6.QtCore import (
    QAbstractTableModel,
    QCoreApplication,
    QLocale,
    QModelIndex,
    QObject,
    QStandardPaths,
    Qt,
)
from PySide6.QtWidgets import QHBoxLayout, QLabel, QLineEdit, QPushButton, QTableView

from core.index import DEFAULT_LIMIT, FolderIndex, IndexHit
from core.model import Topology
from gui.i18n import message_text
from gui.panel import EmptyHint, Segments, secondary
from gui.spacing import SPACE_M, SPACE_S
from gui.table_style import MAX_CHARACTERS_WIDE, style_table
from gui.tabs.base import TaskTab

if TYPE_CHECKING:
    from gui.main_window import MainWindow
    from gui.open_files import OpenFile

MOST_PLACES = 5
"""How many places of a base hit the table names before it says "and more"."""


def title() -> str:
    return QCoreApplication.translate("FolderTab", "Folder")


def index_path() -> Path:
    """Where the index lives: the per-user application data folder.

    On Windows that is ``%APPDATA%\\Klados\\folder-index.sqlite3``.
    """
    base = QStandardPaths.writableLocation(QStandardPaths.StandardLocation.AppDataLocation)
    return Path(base) / "folder-index.sqlite3"


class HitTableModel(QAbstractTableModel):
    """One row per record found: file, record, length, form and what matched."""

    COLUMN_FILE, COLUMN_RECORD, COLUMN_LENGTH, COLUMN_FORM, COLUMN_MATCH = range(5)

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._hits: tuple[IndexHit, ...] = ()
        self._folder = Path()
        self._headers = [
            self.tr("File"),
            self.tr("Record"),
            self.tr("Length (bp)"),
            self.tr("Form"),
            self.tr("Match"),
        ]

    def set_hits(self, hits: tuple[IndexHit, ...], folder: Path) -> None:
        self.beginResetModel()
        self._hits = tuple(hits)
        self._folder = folder
        self.endResetModel()

    def hit(self, row: int) -> IndexHit:
        return self._hits[row]

    def rowCount(self, parent: QModelIndex = QModelIndex()) -> int:  # noqa: B008
        return 0 if parent.isValid() else len(self._hits)

    def columnCount(self, parent: QModelIndex = QModelIndex()) -> int:  # noqa: B008
        return 0 if parent.isValid() else len(self._headers)

    def headerData(self, section: int, orientation: Qt.Orientation, role: int = 0) -> Any:
        if orientation != Qt.Orientation.Horizontal:
            return None
        if role == Qt.ItemDataRole.TextAlignmentRole and section == self.COLUMN_LENGTH:
            return Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter
        if role == Qt.ItemDataRole.DisplayRole:
            return self._headers[section]
        return None

    def data(self, index: QModelIndex, role: int = Qt.ItemDataRole.DisplayRole) -> Any:
        if not index.isValid():
            return None
        hit = self._hits[index.row()]
        column = index.column()
        if role == Qt.ItemDataRole.TextAlignmentRole and column == self.COLUMN_LENGTH:
            return Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter
        if role == Qt.ItemDataRole.ToolTipRole and column == self.COLUMN_FILE:
            return str(hit.path)
        if role != Qt.ItemDataRole.DisplayRole:
            return None
        if column == self.COLUMN_FILE:
            return self._file_text(hit)
        if column == self.COLUMN_RECORD:
            return hit.name
        if column == self.COLUMN_LENGTH:
            return QLocale().toString(hit.length)
        if column == self.COLUMN_FORM:
            return self.tr("circular") if hit.topology is Topology.CIRCULAR else self.tr("linear")
        return _match_text(hit)

    def _file_text(self, hit: IndexHit) -> str:
        try:
            return hit.path.relative_to(self._folder).as_posix()
        except ValueError:  # a hit of a folder the index no longer holds
            return hit.path.name


def _match_text(hit: IndexHit) -> str:
    """What matched: the piece of text, or where the pattern sits, as INSDC positions."""
    if not hit.matches:
        return hit.snippet
    places = [match.location.to_insdc() for match in hit.matches[:MOST_PLACES]]
    if len(hit.matches) > MOST_PLACES:
        places.append("…")
    return ", ".join(places)


class FolderTab(TaskTab):
    def __init__(self, window: MainWindow, source: OpenFile | None) -> None:
        super().__init__(window, source, title)
        self.index = FolderIndex(index_path())
        self._build()
        folder = self.index.folder
        if folder is not None:
            self.folder_label.setText(str(folder))

    def _build(self) -> None:
        self.folder_label = QLabel(self.tr("No folder read yet"))
        self.folder_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        folder_row = QHBoxLayout()
        folder_row.setSpacing(SPACE_S)
        folder_row.addWidget(self.folder_label, stretch=1)
        for action in (
            self.main_window.choose_folder_action,
            self.main_window.read_folder_again_action,
        ):
            button = QPushButton(action.icon(), action.text().replace("&", ""))
            button.clicked.connect(action.trigger)
            folder_row.addWidget(button)

        self.mode = Segments([self.tr("Text"), self.tr("Bases")])
        self.mode.buttons[0].setChecked(True)
        self.query = QLineEdit()
        self.query.setPlaceholderText(self.tr("Name, description, feature or bases"))
        self.query.returnPressed.connect(self.search)
        self.query.setClearButtonEnabled(True)
        search_button = QPushButton(self.tr("Search"))
        search_button.clicked.connect(self.search)
        self.status = secondary(QLabel())
        search_row = QHBoxLayout()
        search_row.setSpacing(SPACE_S)
        search_row.addWidget(self.mode)
        search_row.addWidget(self.query, stretch=1)
        search_row.addWidget(search_button)
        search_row.addWidget(self.status)

        self.problems = secondary(QLabel())
        self.problems.setWordWrap(True)
        self.problems.hide()

        self.hits = QTableView()
        self.model = HitTableModel(self)
        self.hits.setModel(self.model)
        style_table(self.hits, characters=MAX_CHARACTERS_WIDE)
        self.hits.doubleClicked.connect(self._open_hit)
        EmptyHint(
            self.hits,
            self.tr("Read a folder, then search its files by text or by bases."),
            [self.main_window.choose_folder_action],
        )

        self.content_layout.setContentsMargins(SPACE_M, SPACE_M, SPACE_M, SPACE_M)
        self.content_layout.setSpacing(SPACE_S)
        self.content_layout.addLayout(folder_row)
        self.content_layout.addLayout(search_row)
        self.content_layout.addWidget(self.problems)
        self.content_layout.addWidget(self.hits, stretch=1)

    def use_folder(self, folder: Path) -> None:
        """Bring the index up to date with a folder and say what came of it."""
        report = self.index.scan(folder)
        self.folder_label.setText(str(folder))
        files = report.added + report.updated + report.unchanged
        self.status.setText(self.tr("%n file(s) in the index", None, files))
        shown = [message_text(problem) for problem in report.problems[:MOST_PLACES]]
        if len(report.problems) > MOST_PLACES:
            shown.append(self.tr("and %n more file(s)", None, len(report.problems) - MOST_PLACES))
        self.problems.setText("\n".join(shown))
        self.problems.setVisible(bool(report.problems))
        self.model.set_hits((), folder)  # what was found may be out of date now

    def search(self) -> None:
        """Search the index for what the field holds, by text or by bases."""
        folder = self.index.folder
        query = self.query.text().strip()
        if folder is None or not query:
            return
        # One over the limit, to tell "exactly this many" from "at least this many".
        limit = DEFAULT_LIMIT + 1
        try:
            hits = (
                self.index.search_bases(query, limit=limit)
                if self.mode.buttons[1].isChecked()
                else self.index.search_text(query, limit=limit)
            )
        except ValueError:  # the pattern is no nucleotide sequence
            self.model.set_hits((), folder)
            self.status.setText(self.tr("Not a sequence. Search the text instead?"))
            return
        more = len(hits) > DEFAULT_LIMIT
        hits = hits[:DEFAULT_LIMIT]
        self.model.set_hits(tuple(hits), folder)
        if more:
            self.status.setText(self.tr("more than %n record(s) found", None, len(hits)))
        else:
            self.status.setText(
                self.tr("%n record(s) found", None, len(hits)) if hits else self.tr("Not found")
            )

    def close(self) -> bool:
        self.index.close()
        return super().close()

    def _open_hit(self, index: QModelIndex) -> None:
        if index.isValid():
            self.main_window.open_path(self.model.hit(index.row()).path)
