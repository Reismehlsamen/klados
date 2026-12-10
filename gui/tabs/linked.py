"""Task tabs that show stretches of their source's record: the alignment tabs.

Such a tab works on the record its file showed when it opened, as the digest tab does
(``gui/tabs/digest.py``), even if the file's tab shows another record later. It has a
selection of its own (``gui/selection.py``), since the map and the sequence view are not
in view beside it. While the file's tab shows that same record, the two share their
selection: shown, the tab takes the selection the file was left with, and what is
selected in the tab is kept in the file (``OpenFile.selected``), so that the file's tab
shows it when it comes back.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import TYPE_CHECKING

from PySide6.QtGui import QShowEvent
from PySide6.QtWidgets import QWidget

from core.model import SequenceRecord
from gui.selection import Selection
from gui.tabs.base import TaskTab

if TYPE_CHECKING:
    from gui.main_window import MainWindow
    from gui.open_files import OpenFile


class RecordTab(TaskTab):
    def __init__(
        self,
        window: MainWindow,
        source: OpenFile | None,
        kind_title: Callable[[], str],
        parent: QWidget | None = None,
    ) -> None:
        super().__init__(window, source, kind_title, parent)
        #: The record of the source worked on, fixed when the tab opens.
        shown = source is None or source is window.open_files.current
        self.index = window.current_index if shown else source.record_index
        self.selection = Selection(self)
        self.selection.changed.connect(self._keep_selection)

    def source_record(self) -> SequenceRecord | None:
        """The record of the source worked on, as it is now; ``None`` without a source."""
        if self.source is None or not self.source.document.records:
            return None
        records = self.source.document.records
        return records[min(self.index, len(records) - 1)]

    def _shares_selection(self) -> bool:
        """Whether the file's tab shows the record of this tab when it comes back."""
        return self.source is not None and self.source.record_index == self.index

    def showEvent(self, event: QShowEvent) -> None:
        super().showEvent(event)
        source = self.source
        if not self._shares_selection():
            return
        if source.selected is None:
            self.selection.clear()
        elif source.selected_feature is not None:
            self.selection.select_feature(source.selected_feature, source.selected)
        else:
            self.selection.select_location(source.selected)

    def _keep_selection(self) -> None:
        if self._shares_selection():
            self.source.selected = self.selection.location
            self.source.selected_feature = self.selection.feature_index
