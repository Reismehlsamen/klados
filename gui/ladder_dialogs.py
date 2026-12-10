"""Dialogs for size ladders: the list of ladders, and typing in the bands of one.

They only collect input; every change to a ladder goes through ``Ladders``.
"""

from __future__ import annotations

from collections.abc import Callable

from PySide6.QtCore import QLocale, Qt
from PySide6.QtWidgets import QDialog, QLabel, QLineEdit, QPlainTextEdit, QWidget

from core.analysis import Ladder, LadderError, parse_sizes
from gui.dialog_frame import StepDialog, form_layout, hint, page
from gui.ladders import Ladders
from gui.manage_frame import ManageDialog
from gui.sequence_paint import sequence_font
from gui.spacing import SPACE_S


def bands_column(ladder: Ladder) -> str:
    """The bands one under another, longest first, right-aligned like a lane of the gel."""
    sizes = [QLocale().toString(size) for size in ladder.sizes]
    width = max(map(len, sizes), default=0)
    return "\n".join(f"{size:>{width}} bp" for size in sizes)


class LadderEditor(StepDialog):
    """Name a ladder and type in the sizes of its bands. With ``save`` the ladder is
    saved on Save, and an error keeps the editor open with the reason in its footer."""

    def __init__(
        self,
        ladder: Ladder | None = None,
        parent: QWidget | None = None,
        *,
        save: Callable[[Ladder], object] | None = None,
    ) -> None:
        title = self.tr("Edit Ladder") if ladder else self.tr("New Ladder")
        super().__init__(title, parent)
        self._description = ladder.description if ladder else ""
        self._save = save

        self.name_edit = QLineEdit(ladder.name if ladder else "")
        self.name_edit.setPlaceholderText(self.tr("For example: Our 1 kb ladder"))
        self.name_edit.setMinimumWidth(300)
        self.sizes_edit = QPlainTextEdit(
            " ".join(str(size) for size in ladder.sizes) if ladder else ""
        )
        self.sizes_edit.setPlaceholderText(
            self.tr("Band sizes, for example: 10000 8000 6000 ... or 10 kb, 8 kb, 6 kb ...")
        )
        self.sizes_edit.setTabChangesFocus(True)
        self.sizes_edit.setMinimumWidth(300)
        self.status_label = hint()
        self.status_label.setMinimumWidth(300)

        form = form_layout()
        form.addRow(self.tr("Name"), self.name_edit)
        form.addRow(self.tr("Bands"), self.sizes_edit)
        form.addRow("", self.status_label)
        body, layout = page()
        layout.addLayout(form)
        layout.addStretch(1)
        self.add_step(
            title,
            body,
            help=self.tr(
                "Sizes in base pairs, separated by spaces or line breaks; kb may be "
                "written out (1.5 kb)."
            ),
            next_text=self.tr("Save"),
        )
        self.resize(500, 400)

        self.name_edit.textChanged.connect(self._update)
        self.sizes_edit.textChanged.connect(self._update)
        self._update()

    def ladder(self) -> Ladder:
        """The ladder as entered. Raises ``LadderError`` if it is not complete."""
        return Ladder(
            self.name_edit.text(), parse_sizes(self.sizes_edit.toPlainText()), self._description
        )

    def finish(self) -> None:
        try:
            ladder = self.ladder()
            if self._save is not None:
                self._save(ladder)
        except LadderError as exc:
            self.set_message(str(exc), warning=True)
            return
        self.accept()

    def _update(self) -> None:
        self.set_message("")
        text = self.sizes_edit.toPlainText()
        try:
            sizes = parse_sizes(text)
        except LadderError as exc:
            # Nothing typed yet is no mistake.
            self.status_label.setText(str(exc) if text.strip() else "")
            self.next_button.setEnabled(False)
            return
        self.status_label.setText(
            self.tr("{0} bands, {1} to {2} bp").format(
                len(sizes), QLocale().toString(sizes[-1]), QLocale().toString(sizes[0])
            )
        )
        self.next_button.setEnabled(bool(self.name_edit.text().strip()))


class LaddersDialog(ManageDialog):
    """All ladders: look at those that come with the program, make and change your own."""

    def __init__(self, ladders: Ladders, parent: QWidget | None = None) -> None:
        super().__init__(
            self.tr("Ladders"),
            parent,
            help=self.tr(
                "Ladders for the gel of a digest. Those that come with the program cannot "
                "be changed; your own are saved at once."
            ),
            folder=ladders.path.parent,
            size=(720, 520),
        )
        self._ladders = ladders

        self.ladder_list = self.list
        self.new_button = self.tool("add", self.tr("New Ladder"), self._new)
        self.edit_button = self.tool("edit", self.tr("Edit"), self._edit)
        self.delete_button = self.tool("delete", self.tr("Delete"), self._delete)
        self.description_label = hint()
        self.description_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.details_label = QLabel()
        self.details_label.setTextFormat(Qt.TextFormat.PlainText)
        self.details_label.setFont(sequence_font())
        self.details_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.details_layout.addWidget(self.description_label)
        self.details_layout.addSpacing(SPACE_S)
        self.details_layout.addWidget(self.details_label)
        self.details_layout.addStretch(1)

        self.ladder_list.itemDoubleClicked.connect(lambda _: self._edit())
        ladders.changed.connect(self._fill)
        self._fill()

    def current_name(self) -> str | None:
        return self.current_data()

    def select(self, name: str) -> None:
        self.select_data(name)

    def _fill(self) -> None:
        # The user's own come first: they are what this dialog can change.
        self.fill_list(
            (ladder.name, ladder.name) for ladder in self._ladders.own() + self._ladders.built_in()
        )

    def show_current(self) -> None:
        name = self.current_name()
        ladder = self._ladders.get(name)
        own = name is not None and self._ladders.is_own(name)
        self.edit_button.setEnabled(own)
        self.delete_button.setEnabled(own)
        if ladder is None:
            self.show_heading("")
            self.description_label.clear()
            self.details_label.clear()
            return
        bands = self.tr("{0} bands").format(len(ladder.sizes))
        self.show_heading(ladder.name, [bands] if own else [self.tr("Built in"), bands])
        self.description_label.setText(ladder.description)
        self.description_label.setVisible(bool(ladder.description))
        self.details_label.setText(bands_column(ladder))

    def _new(self) -> None:
        self._run_editor(None)

    def _edit(self) -> None:
        name = self.current_name()
        if name is not None and self._ladders.is_own(name):
            self._run_editor(self._ladders.get(name))

    def _run_editor(self, ladder: Ladder | None) -> None:
        replacing = ladder.name if ladder else None
        editor = LadderEditor(
            ladder,
            self,
            save=lambda edited: self._ladders.save_ladder(edited, replacing=replacing),
        )
        if editor.exec() == QDialog.DialogCode.Accepted:
            self.select(editor.ladder().name)
        editor.deleteLater()

    def _delete(self) -> None:
        name = self.current_name()
        if name is None or not self._ladders.is_own(name):
            return
        if not self.confirm(
            self.tr("Delete Ladder"), self.tr("Delete the ladder {0}?").format(repr(name))
        ):
            return
        try:
            self._ladders.delete_ladder(name)
        except LadderError as exc:
            self.set_message(str(exc), warning=True)
