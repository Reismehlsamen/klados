"""The layout the management windows share: the list on the left with its buttons under
it, the details of the entry chosen on the right.

Enzyme sets, ladders, polymerase profiles and feature libraries are managed alike: one
page, no primary button, Close instead of Cancel (every change is saved at once), and
Open Folder in the footer where the user's own entries are kept. What is new is chosen
right after it is made. Since 07.12.2026 they are the pages of the management tab
(``gui/tabs/manage.py``), shown there with :func:`embed`.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable
from pathlib import Path

from PySide6.QtCore import QSize, Qt, QUrl
from PySide6.QtGui import QAction, QDesktopServices, QFont, QPalette
from PySide6.QtWidgets import (
    QHBoxLayout,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QMessageBox,
    QPushButton,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from gui.dialog_frame import StepDialog, page
from gui.icons import icon
from gui.panel import ChipLabel, tool_button
from gui.settings import remember_size
from gui.spacing import SPACE_M, SPACE_S, SPACE_XL, SPACE_XS

#: The list keeps this width, whatever the window: the details get the rest.
LIST_WIDTH = 248


class ManageDialog(StepDialog):
    """List left (``self.list``, the data of each item under ``UserRole``) with icon
    buttons under it (:meth:`tool`), details right: a heading with fact chips and
    ``details_layout`` for the rest. Subclasses fill the list with :meth:`fill_list` and
    show the entry chosen in :meth:`show_current`."""

    def __init__(
        self,
        title: str,
        parent: QWidget | None = None,
        *,
        help: str = "",
        folder: Path | None = None,
        size: tuple[int, int] = (820, 520),
    ) -> None:
        super().__init__(title, parent)
        self.list = QListWidget()
        self.list.setFixedWidth(LIST_WIDTH)
        self.list.currentItemChanged.connect(lambda *_: self.show_current())
        self._tools = QHBoxLayout()
        self._tools.setContentsMargins(0, 0, 0, 0)
        self._tools.setSpacing(SPACE_XS)
        self._tools.addStretch(1)
        left = QVBoxLayout()
        left.setSpacing(SPACE_XS)
        left.addWidget(self.list, stretch=1)
        left.addLayout(self._tools)

        self.heading = QLabel()
        self.heading.setTextFormat(Qt.TextFormat.PlainText)
        self.heading.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        font = QFont(self.heading.font())
        font.setWeight(QFont.Weight.DemiBold)
        font.setPointSizeF(font.pointSizeF() * 1.2)
        self.heading.setFont(font)
        self.chips = ChipLabel()
        self.chips.setBackgroundRole(QPalette.ColorRole.Base)
        heading_row = QHBoxLayout()
        heading_row.setSpacing(SPACE_M)
        heading_row.addWidget(self.heading)
        heading_row.addWidget(self.chips, alignment=Qt.AlignmentFlag.AlignVCenter)
        heading_row.addStretch(1)
        self.details_layout = QVBoxLayout()
        self.details_layout.setSpacing(SPACE_S)
        self.details_layout.addLayout(heading_row)

        body, layout = page()
        row = QHBoxLayout()
        row.setSpacing(SPACE_XL)
        row.addLayout(left)
        row.addLayout(self.details_layout, stretch=1)
        layout.addLayout(row, stretch=1)
        self._row = row
        self.add_step(title, body, help=help)
        self.cancel_button.setText(self.tr("Close"))
        self.next_button.hide()
        if folder is not None:
            open_folder = QPushButton(self.tr("Open Folder"))
            open_folder.setToolTip(str(folder))
            open_folder.clicked.connect(lambda: _open_folder(folder))
            self.add_footer_button(open_folder)
        self.resize(*size)
        remember_size(self)

    # ------------------------------------------------------------------ building

    def tool(self, name: str, text: str, slot: Callable[[], object]) -> QToolButton:
        """An icon button under the list; ``text`` is its tooltip and accessible name."""
        action = QAction(icon(name), text, self)
        action.triggered.connect(lambda: slot())
        button = tool_button(action)
        self._tools.insertWidget(self._tools.count() - 1, button)
        return button

    def put_left(self, widget: QWidget) -> None:
        """Put a widget left of the list, such as the categories of the management tab."""
        self._row.insertWidget(0, widget)
        widget.show()

    def tool_gap(self) -> None:
        """Space between two groups of buttons under the list."""
        self._tools.insertSpacing(self._tools.count() - 1, SPACE_M)

    # ------------------------------------------------------------------ the list

    def current_data(self) -> object:
        item = self.list.currentItem()
        return item.data(Qt.ItemDataRole.UserRole) if item else None

    def select_data(self, data: object) -> bool:
        for row in range(self.list.count()):
            if self.list.item(row).data(Qt.ItemDataRole.UserRole) == data:
                self.list.setCurrentRow(row)
                return True
        return False

    def fill_list(self, entries: Iterable[tuple[str, object]]) -> None:
        """Fill the list with (text, data); what was chosen stays chosen, else the first."""
        keep = self.current_data()
        self.list.blockSignals(True)
        self.list.clear()
        # A little air above and below each name, like the rows of the tables.
        height = self.list.fontMetrics().height() + SPACE_S
        for text, data in entries:
            item = QListWidgetItem(text)
            item.setData(Qt.ItemDataRole.UserRole, data)
            item.setSizeHint(QSize(0, height))
            self.list.addItem(item)
        self.list.blockSignals(False)
        if not self.select_data(keep) and self.list.count():
            self.list.setCurrentRow(0)
        self.show_current()

    def show_current(self) -> None:
        """Show the entry chosen on the right; runs whenever the choice changes."""

    def show_heading(self, text: str, facts: Iterable[str] = ()) -> None:
        self.heading.setText(text)
        self.heading.setVisible(bool(text))
        facts = [fact for fact in facts if fact]
        self.chips.setText(ChipLabel.CHIP_SEPARATOR.join(facts))
        self.chips.setVisible(bool(facts))
        self.chips.updateGeometry()

    def done(self, result: int) -> None:
        # Inside a tab Esc must not hide the page.
        if self.isWindow():
            super().done(result)

    def confirm(self, title: str, text: str) -> bool:
        """Ask before something is lost; No is the default."""
        buttons = QMessageBox.StandardButton
        return (
            QMessageBox.question(self, title, text, buttons.Yes | buttons.No, buttons.No)
            == buttons.Yes
        )


def embed(dialog: StepDialog) -> StepDialog:
    """Show a dialog as a page of a task tab: no window of its own, no size grip and no
    Close or Cancel; the dialog's ``done`` must keep the page when it is not a window."""
    dialog.setWindowFlags(Qt.WindowType.Widget)
    dialog.setSizeGripEnabled(False)
    dialog.cancel_button.hide()
    return dialog


def _open_folder(folder: Path) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    QDesktopServices.openUrl(QUrl.fromLocalFile(str(folder)))
