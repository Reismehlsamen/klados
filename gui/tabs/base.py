"""What every task tab shares: its source, its title and following the source live.

A task tab recomputes (:meth:`TaskTab.refresh`) when its source file is edited and when
the enzyme set, the methylation or the ORF settings change, not when another tab is
shown. When the source is closed, the tab stays with what it last showed and says that
it is no longer kept up to date.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import TYPE_CHECKING

from PySide6.QtCore import Signal
from PySide6.QtGui import QColor, QPalette
from PySide6.QtWidgets import QLabel, QMessageBox, QVBoxLayout, QWidget

from gui.appinfo import APP_NAME
from gui.spacing import SPACE_S, SPACE_XS
from gui.theme import current_tokens

if TYPE_CHECKING:
    from gui.main_window import MainWindow
    from gui.open_files import OpenFile


@dataclass(frozen=True)
class TaskTabKind:
    key: str
    title: Callable[[], str]
    icon: str
    create: Callable[[MainWindow, OpenFile | None], TaskTab]


class TaskTab(QWidget):
    title_changed = Signal()

    def __init__(
        self,
        window: MainWindow,
        source: OpenFile | None,
        kind_title: Callable[[], str],
        parent: QWidget | None = None,
    ) -> None:
        super().__init__(parent)
        self.main_window = window
        self.source = source
        self._kind_title = kind_title
        self._detached = False
        self._conditions = self._current_conditions()
        self.notice = QLabel(self.tr("Not updated any more: the source file was closed."))
        self.notice.setWordWrap(True)
        self.notice.setContentsMargins(SPACE_S, SPACE_XS, SPACE_S, SPACE_XS)
        self.notice.setAutoFillBackground(True)
        self.notice.hide()
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.notice)
        # Where a kind puts its own widgets, under the notice.
        self.content_layout = QVBoxLayout()
        layout.addLayout(self.content_layout, stretch=1)
        if source is not None:
            source.document.record_changed.connect(self._on_source_changed)
        window.analysis.changed.connect(self._on_analysis_changed)

    def title(self) -> str:
        """Kind and source, such as "Digest · pDemo"."""
        if self.source is None:
            return self._kind_title()
        return f"{self._kind_title()} · {self.source.path.stem}"

    def refresh(self) -> None:
        """Recompute from the source; each kind does its own."""

    def detach(self) -> None:
        """The source was closed: keep the last result and say so."""
        self._detached = True
        t = current_tokens(self.palette())
        palette = self.notice.palette()
        palette.setColor(QPalette.ColorRole.Window, QColor(t.warn_bg))
        palette.setColor(QPalette.ColorRole.WindowText, QColor(t.warn_text))
        self.notice.setPalette(palette)
        self.notice.show()

    def may_close(self) -> bool:
        """False while the tab holds something unsaved; the window then asks."""
        return True

    def ask_to_close(self) -> bool:
        """Whether the tab may be closed, asking first while it holds something unsaved.
        False if the user keeps it; kinds that can save ask in their own way."""
        if self.may_close():
            return True
        buttons = QMessageBox.StandardButton
        answer = QMessageBox.question(
            self,
            APP_NAME,
            self.tr("{0} has changes that are not saved. Close it anyway?").format(self.title()),
            buttons.Discard | buttons.Cancel,
            buttons.Cancel,
        )
        return answer == buttons.Discard

    def print_contents(self) -> None:
        """Print what the tab shows; kinds that can, do."""

    def _current_conditions(self) -> tuple:
        analysis = self.main_window.analysis
        return analysis.enzyme_choice, analysis.methylation, analysis.orf_settings

    def _on_source_changed(self, _index: int) -> None:
        if not self._detached:
            self.refresh()

    def _on_analysis_changed(self) -> None:
        # The analysis also changes when another tab is shown; only conditions count.
        conditions = self._current_conditions()
        if conditions != self._conditions and not self._detached:
            self._conditions = conditions
            self.refresh()
