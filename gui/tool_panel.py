"""Panel C: the tables of the file shown (features, enzymes, primers, ORFs, alignments,
history), one at a time under a row of tabs, each tab with its table's count.

Each table is a :class:`Panel` of its own; its title row gives way to the tabs and its
buttons move into a row under them. A table that does not apply, such as the enzymes of
a primer, loses its tab until it applies again. ``strip`` holds the same tabs standing
on end: the work area shows it at its right edge when C opens over the views
(``gui/work_area.py``).
"""

from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import QStackedWidget, QTabBar, QVBoxLayout, QWidget

from gui.figure_panel import FigurePanel
from gui.panel import Panel
from gui.spacing import SPACE_M, SPACE_S


def _tab_bar(shape: QTabBar.Shape) -> QTabBar:
    bar = QTabBar()
    bar.setShape(shape)
    bar.setDocumentMode(True)
    bar.setDrawBase(False)
    bar.setExpanding(False)
    bar.setUsesScrollButtons(True)
    return bar


class ToolPanel(FigurePanel):
    current_changed = Signal(str)  # the key of the table shown
    strip_clicked = Signal(int)

    def __init__(self, parent: QWidget | None = None) -> None:
        self.stack = QStackedWidget()
        self.panel_tools = QStackedWidget()
        body = QWidget()
        layout = QVBoxLayout(body)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        tools_row = QWidget()
        tools_layout = QVBoxLayout(tools_row)
        tools_layout.setContentsMargins(SPACE_M - 3, 0, SPACE_S, SPACE_S)
        tools_layout.addWidget(self.panel_tools, alignment=Qt.AlignmentFlag.AlignLeft)
        layout.addWidget(tools_row)
        layout.addWidget(self.stack, stretch=1)
        super().__init__("", body, parent)
        self.title_label.hide()
        self._keys: list[str] = []
        self._panels: list[Panel] = []
        self._available: list[bool] = []
        self.tab_bar = _tab_bar(QTabBar.Shape.RoundedNorth)
        self.strip = _tab_bar(QTabBar.Shape.RoundedEast)
        header = self.header.layout()
        header.insertWidget(0, self.tab_bar, 1, Qt.AlignmentFlag.AlignBottom)
        for index in range(header.count()):  # the tabs take the room the title would leave
            if header.itemAt(index).spacerItem() is not None:
                header.setStretch(index, 0)
        self.tab_bar.currentChanged.connect(self._on_current_changed)
        self.strip.tabBarClicked.connect(self.strip_clicked)

    def add_panel(self, key: str, panel: Panel) -> None:
        panel.set_framed(False)
        panel.tools.layout().addStretch(1)  # its buttons from the left, not spread out
        self._keys.append(key)
        self._panels.append(panel)
        self._available.append(True)
        self.panel_tools.addWidget(panel.tools)
        self.stack.addWidget(panel)
        self.strip.addTab(self._tab_text(panel))
        self.tab_bar.addTab(self._tab_text(panel))
        panel.info_changed.connect(lambda _text, panel=panel: self._update_tab(panel))

    def keys(self) -> list[str]:
        return list(self._keys)

    def current_key(self) -> str:
        index = self.tab_bar.currentIndex()
        return self._keys[index] if index >= 0 else ""

    def current_panel(self) -> Panel | None:
        index = self.tab_bar.currentIndex()
        return self._panels[index] if index >= 0 else None

    def set_current(self, key: str) -> None:
        """Show the table of ``key``, if it is there and applies; otherwise nothing."""
        if key in self._keys and self._available[self._keys.index(key)]:
            self.tab_bar.setCurrentIndex(self._keys.index(key))

    def set_available(self, panel: Panel, available: bool) -> None:
        """Whether ``panel`` applies to what is shown; one that does not loses its tab."""
        index = self._panels.index(panel)
        if self._available[index] == available:
            return
        self._available[index] = available
        # Move away first: Qt would pick the neighbour, the first table is the better guess.
        if not available and self.tab_bar.currentIndex() == index:
            self.tab_bar.setCurrentIndex(self._available.index(True))
        for bar in (self.tab_bar, self.strip):
            bar.setTabVisible(index, available)

    def is_available(self, panel: Panel) -> bool:
        return self._available[self._panels.index(panel)]

    def _on_current_changed(self, index: int) -> None:
        if index < 0:
            return
        self.stack.setCurrentIndex(index)
        self.panel_tools.setCurrentIndex(index)
        self.strip.setCurrentIndex(index)
        self.current_changed.emit(self._keys[index])

    def _tab_text(self, panel: Panel) -> str:
        info = panel.info_label.text()
        return f"{panel.title()}  {info}" if info else panel.title()

    def _update_tab(self, panel: Panel) -> None:
        index = self._panels.index(panel)
        for bar in (self.tab_bar, self.strip):
            bar.setTabText(index, self._tab_text(panel))
