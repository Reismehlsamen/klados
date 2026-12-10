"""The row of tabs at the top of the main window: the start page, then one per open file.

The row (:class:`TabRow`) is graphite in light and dark mode. While a file is open, a "+"
behind the tabs opens another (there is no new empty sequence); on the right a search
field opens the command palette.

The first tab, with a house, is the start page. It is always there, first, and cannot be
closed or dragged; choosing it only shows the start page and leaves the files open.

A file's tab shows the file name, with the folder where two open files have the same
name, and a ``*`` while the file has unsaved changes; its tooltip gives the full path.
The close button on a tab, or a click with the middle button, asks to close the file;
whether it closes is the main window's decision (it asks about unsaved changes first).
There is no limit to the number of tabs: when they do not fit, the row scrolls.

File tabs can be dragged into another order, but not before the start page: while a
tab is dragged, the pointer is held back so that the tab stops at the start page. Qt
moves tabs while they are dragged, keeping the dragged tab at the same distance from the
pointer; so the left edge of the dragged tab is the pointer minus where it was grabbed.

Each file tab carries its :class:`~gui.open_files.OpenFile` (``tabData``), and the open
files follow the order of the tabs. Task tabs (:mod:`gui.tabs`) sit among them and carry
their :class:`~gui.tabs.base.TaskTab`. Choosing a tab only asks the main window to show
that file (:attr:`FileTabs.file_requested`), that task (:attr:`FileTabs.task_requested`)
or the start page (:attr:`FileTabs.home_requested`).
"""

from __future__ import annotations

from PySide6.QtCore import QPointF, QSize, Qt, Signal
from PySide6.QtGui import QFont, QFontMetrics, QMouseEvent, QPalette
from PySide6.QtWidgets import (
    QApplication,
    QHBoxLayout,
    QStyle,
    QStyleOptionTab,
    QTabBar,
    QToolButton,
    QWidget,
)

from gui.icons import icon
from gui.open_files import OpenFile, OpenFiles
from gui.spacing import SPACE_S, SPACE_XS
from gui.tabs.base import TaskTab
from gui.theme import JOINS_DOCUMENT, paint_as_shell, signals

HOME_TAB = 0


class FileTabs(QTabBar):
    home_requested = Signal()
    file_requested = Signal(object)  # the OpenFile whose tab was chosen
    close_requested = Signal(object)  # the OpenFile whose tab is to close
    task_requested = Signal(object)  # the TaskTab whose tab was chosen
    task_close_requested = Signal(object)  # the TaskTab whose tab is to close

    def __init__(self, files: OpenFiles, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._files = files
        # While the tabs are brought in line with the files, a changed current tab is
        # not a choice of the user.
        self._syncing = False
        # Where in its tab a dragged file tab was grabbed, from the tab's left edge.
        self._grab_offset: float | None = None
        self.setDocumentMode(True)
        self.setDrawBase(False)
        self.setExpanding(False)
        self.setUsesScrollButtons(True)
        self.setTabsClosable(True)
        self.setMovable(True)
        self.setElideMode(Qt.TextElideMode.ElideMiddle)
        # The chosen tab lies on the document's ground (gui/theme.py paints it).
        self.setProperty(JOINS_DOCUMENT, True)
        self.addTab(icon("home", tab=True), "")
        self._remove_close_button(HOME_TAB)
        self.currentChanged.connect(self._on_current_changed)
        self.currentChanged.connect(self._mark_chosen)
        signals.changed.connect(self._mark_chosen)
        self.tabCloseRequested.connect(self._on_close_requested)
        self.tabMoved.connect(self._on_tab_moved)
        files.added.connect(self._on_added)
        files.removed.connect(self._on_removed)
        files.current_changed.connect(self._show_current)
        files.changed.connect(self._update_texts)

    def set_home_tooltip(self, text: str) -> None:
        self.setTabToolTip(HOME_TAB, text)

    def file_at(self, index: int) -> OpenFile | None:
        """The file of a tab, ``None`` for the start page and task tabs."""
        data = self.tabData(index) if 0 <= index < self.count() else None
        return data if isinstance(data, OpenFile) else None

    def task_at(self, index: int) -> TaskTab | None:
        data = self.tabData(index) if 0 <= index < self.count() else None
        return data if isinstance(data, TaskTab) else None

    def tab_of(self, item: OpenFile | TaskTab) -> int:
        return next(i for i in range(self.count()) if self.tabData(i) is item)

    def add_task(self, tab: TaskTab, icon_name: str) -> None:
        """A tab for a task, at the end of the row."""
        self._syncing = True
        index = self.addTab(icon(icon_name, tab=True), tab.title())
        self.setTabData(index, tab)
        self._add_close_button(index)
        self._syncing = False
        tab.title_changed.connect(lambda: self.setTabText(self.tab_of(tab), tab.title()))

    def remove_task(self, tab: TaskTab) -> None:
        """Take a task's tab away; if it was shown, the tab Qt shows next is chosen."""
        self.removeTab(self.tab_of(tab))

    def show_task(self, tab: TaskTab) -> None:
        self._syncing = True
        self.setCurrentIndex(self.tab_of(tab))
        self._syncing = False

    def _bold_metrics(self) -> QFontMetrics:
        """The chosen tab's text is drawn semibold (gui/theme.py)."""
        bold = QFont(self.font())
        bold.setWeight(QFont.Weight.DemiBold)
        return QFontMetrics(bold)

    def tabSizeHint(self, index: int) -> QSize:
        # Room for the chosen tab's semibold text on every tab, so choosing one moves none.
        size = super().tabSizeHint(index)
        text = self.tabText(index)

        def width(metrics: QFontMetrics) -> int:
            # As Qt measures it, rounded up; horizontalAdvance may round down.
            return metrics.size(Qt.TextFlag.TextShowMnemonic, text).width()

        extra = width(self._bold_metrics()) - width(self.fontMetrics())
        return QSize(size.width() + max(extra, 0), size.height())

    def initStyleOption(self, option: QStyleOptionTab, index: int) -> None:
        super().initStyleOption(option, index)
        if index == self.currentIndex():
            # Shortened in the weight it is drawn in, or its first and last letters are cut.
            room = self.style().subElementRect(QStyle.SubElement.SE_TabBarTabText, option, self)
            option.text = self._bold_metrics().elidedText(
                self.tabText(index), self.elideMode(), room.width(), Qt.TextFlag.TextShowMnemonic
            )

    def _mark_chosen(self) -> None:
        """The chosen tab's close button lies on the document's ground, like its tab."""
        side = self._close_side()
        for index in range(self.count()):
            if (button := self.tabButton(index, side)) is not None:
                chosen = index == self.currentIndex()
                button.setIcon(icon("close", shell=not chosen))
                # QPalette() hands the button back the graphite of the row.
                button.setPalette(QApplication.palette() if chosen else QPalette())

    # ------------------------------------------------------------------ following the files

    def _close_side(self) -> QTabBar.ButtonPosition:
        return QTabBar.ButtonPosition(
            self.style().styleHint(QStyle.StyleHint.SH_TabBar_CloseButtonPosition, None, self)
        )

    def _remove_close_button(self, index: int) -> None:
        self.setTabButton(index, self._close_side(), None)

    def _add_close_button(self, index: int) -> None:
        """A quiet line cross instead of the style's own button, which some styles paint
        as a red square, the loudest thing in the window."""
        button = QToolButton(self)
        button.setAutoRaise(True)
        button.setIcon(icon("close", shell=True))
        button.setIconSize(QSize(12, 12))
        button.setFixedSize(18, 18)
        button.setCursor(Qt.CursorShape.ArrowCursor)
        button.setToolTip(self.tr("Close"))
        button.clicked.connect(lambda: self._on_close_button(button))
        self.setTabButton(index, self._close_side(), button)

    def _on_close_button(self, button: QToolButton) -> None:
        side = self._close_side()
        for index in range(self.count()):
            if self.tabButton(index, side) is button:
                self.tabCloseRequested.emit(index)
                return

    def _on_added(self, position: int) -> None:
        self._syncing = True
        # Right after the tab of the file before it; task tabs may sit in between.
        files = self._files.files
        index = self.insertTab(self.tab_of(files[position - 1]) + 1 if position else 1, "")
        self.setTabData(index, files[position])
        self._add_close_button(index)
        self._syncing = False
        self._update_texts()

    def _on_removed(self, position: int) -> None:
        # The file is gone from the open files; its tab is the one no longer among them.
        files = self._files.files
        for index in range(1, self.count()):
            if self.file_at(index) and not any(self.tabData(index) is file for file in files):
                self._syncing = True
                self.removeTab(index)
                self._syncing = False
                return

    def _show_current(self) -> None:
        current = self._files.current
        self._syncing = True
        self.setCurrentIndex(HOME_TAB if current is None else self.tab_of(current))
        self._syncing = False

    def _update_texts(self) -> None:
        for file, name in zip(self._files.files, self._files.names(), strict=True):
            index = self.tab_of(file)
            self.setTabText(index, f"{name}*" if file.is_modified else name)
            self.setTabToolTip(index, str(file.path))

    def _on_tab_moved(self, _from: int, _to: int) -> None:
        if self.tabData(HOME_TAB) is not None:
            # Should the start page have moved after all, it goes back to the front.
            home = next(i for i in range(self.count()) if self.tabData(i) is None)
            self.moveTab(home, HOME_TAB)  # comes back here, with the start page first
            return
        self._files.reorder([f for i in range(1, self.count()) if (f := self.file_at(i))])

    # ------------------------------------------------------------------ the user's choices

    def _on_current_changed(self, index: int) -> None:
        if self._syncing:
            return
        file = self.file_at(index)
        if file is not None:
            self.file_requested.emit(file)
        elif (task := self.task_at(index)) is not None:
            self.task_requested.emit(task)
        elif index == HOME_TAB:
            self.home_requested.emit()

    def _on_close_requested(self, index: int) -> None:
        file = self.file_at(index)
        if file is not None:
            self.close_requested.emit(file)
        elif (task := self.task_at(index)) is not None:
            self.task_close_requested.emit(task)

    def mousePressEvent(self, event: QMouseEvent) -> None:
        index = self.tabAt(event.position().toPoint())
        # The start page is not dragged; a file tab is held back behind it.
        self.setMovable(index != HOME_TAB)
        self._grab_offset = None
        if index > HOME_TAB and event.button() is Qt.MouseButton.LeftButton:
            self._grab_offset = event.position().x() - self.tabRect(index).x()
        super().mousePressEvent(event)

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        if self._grab_offset is not None and event.buttons() & Qt.MouseButton.LeftButton:
            lowest = self.tabRect(HOME_TAB).right() + 1 + self._grab_offset
            if event.position().x() < lowest:
                shift = lowest - event.position().x()
                event = QMouseEvent(
                    event.type(),
                    QPointF(lowest, event.position().y()),
                    event.globalPosition() + QPointF(shift, 0),
                    event.button(),
                    event.buttons(),
                    event.modifiers(),
                )
        super().mouseMoveEvent(event)

    def mouseReleaseEvent(self, event: QMouseEvent) -> None:
        if event.button() is Qt.MouseButton.MiddleButton:
            index = self.tabAt(event.position().toPoint())
            if self.file_at(index) is not None or self.task_at(index) is not None:
                self._on_close_requested(index)
                return
        super().mouseReleaseEvent(event)
        if event.button() is Qt.MouseButton.LeftButton:
            self._grab_offset = None
            self.setMovable(True)


class TabRow(QWidget):
    """The folder button of the file tree, the tabs, a "+" that opens a file, and the
    search field of the command palette, on graphite that follows light and dark mode."""

    def __init__(self, files: OpenFiles, shortcut: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        paint_as_shell(self)
        self.tabs = FileTabs(files)
        self.files = QToolButton()
        self.files.setAutoRaise(True)
        self.files.setCheckable(True)
        self.files.setIcon(icon("folder", shell=True))
        self.files.setToolTip(self.tr("Show the sequence files of the folder used last"))
        self.plus = QToolButton()
        self.plus.setAutoRaise(True)
        self.plus.setIcon(icon("add", shell=True))
        self.plus.setToolTip(self.tr("Open a file"))
        # Without a file the start page offers to open one.
        self.plus.hide()
        for changed in (files.added, files.removed):
            changed.connect(lambda _position: self.plus.setVisible(bool(files.files)))
        self.search = QToolButton()
        self.search.setIcon(icon("find", shell=True))
        self.search.setText(self.tr("Search or command…") + f"   {shortcut}")
        self.search.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.search.setMinimumWidth(240)
        layout = QHBoxLayout(self)
        layout.setContentsMargins(SPACE_S, SPACE_XS, SPACE_S, 0)
        layout.setSpacing(SPACE_XS)
        layout.addWidget(self.files)
        layout.addWidget(self.tabs)
        layout.addWidget(self.plus)
        layout.addStretch(1)
        layout.addWidget(self.search, alignment=Qt.AlignmentFlag.AlignVCenter)
