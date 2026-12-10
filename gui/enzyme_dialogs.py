"""Dialogs for enzyme sets: the list of the user's sets, and choosing the enzymes of one.

They only collect input; every change to a set goes through ``EnzymeSets``. The list of
enzymes to tick (``EnzymePicker``) is also what the digest dialogs use.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable, Mapping

from PySide6.QtCore import QLocale, Qt, Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QDialog,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from core.analysis import Enzyme, EnzymeSet, EnzymeSetError
from gui.dialog_frame import StepDialog, form_layout, page
from gui.enzymes import EnzymeSets
from gui.manage_frame import ManageDialog
from gui.panel import EmptyHint, secondary
from gui.spacing import SPACE_L, SPACE_S
from gui.table_style import style_table


class EnzymePicker(QWidget):
    """A list of enzymes to tick, with a filter by name or site.

    With ``counts`` (how often each enzyme cuts the sequence at hand, by name) the list
    says so, and can be narrowed to the enzymes that cut.
    """

    changed = Signal()

    def __init__(
        self,
        enzymes: Iterable[Enzyme],
        chosen: Iterable[str] = (),
        counts: Mapping[str, int] | None = None,
        parent: QWidget | None = None,
    ) -> None:
        super().__init__(parent)
        self._counts = counts
        ticked = {name.casefold() for name in chosen}

        self.filter_edit = QLineEdit()
        self.filter_edit.setPlaceholderText(self.tr("Filter by name or site"))
        self.filter_edit.setClearButtonEnabled(True)
        self.commercial_box = QCheckBox(self.tr("Only commercially available"))
        self.commercial_box.setChecked(True)
        self.cutters_box = QCheckBox(self.tr("Only enzymes that cut"))
        self.cutters_box.setChecked(counts is not None)
        if counts is None:
            self.cutters_box.hide()
        self.chosen_only_box = QCheckBox(self.tr("Only ticked"))

        self.enzyme_list = QListWidget()
        self.enzyme_list.setUniformItemSizes(True)
        for enzyme in sorted(enzymes, key=lambda e: e.name.casefold()):
            text = f"{enzyme.name}    {enzyme.notation}"
            if counts is not None:
                text += "    " + self.tr("cuts {0}x").format(counts.get(enzyme.name, 0))
            item = QListWidgetItem(text)
            item.setData(Qt.ItemDataRole.UserRole, enzyme)
            item.setFlags(item.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            item.setCheckState(
                Qt.CheckState.Checked
                if enzyme.name.casefold() in ticked
                else Qt.CheckState.Unchecked
            )
            self.enzyme_list.addItem(item)
        self.count_label = secondary(QLabel())

        options = QHBoxLayout()
        options.setSpacing(SPACE_L)
        options.addWidget(self.commercial_box)
        options.addWidget(self.cutters_box)
        options.addWidget(self.chosen_only_box)
        options.addStretch(1)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(SPACE_S)
        layout.addWidget(self.filter_edit)
        layout.addLayout(options)
        layout.addWidget(self.enzyme_list, stretch=1)
        layout.addWidget(self.count_label)

        self.filter_edit.textChanged.connect(self._apply_filter)
        self.commercial_box.toggled.connect(self._apply_filter)
        self.cutters_box.toggled.connect(self._apply_filter)
        self.chosen_only_box.toggled.connect(self._apply_filter)
        self.enzyme_list.itemChanged.connect(self._update)
        self._apply_filter()

    def chosen(self) -> list[Enzyme]:
        """The ticked enzymes, by name."""
        return [
            self.enzyme_list.item(row).data(Qt.ItemDataRole.UserRole)
            for row in range(self.enzyme_list.count())
            if self.enzyme_list.item(row).checkState() == Qt.CheckState.Checked
        ]

    def chosen_names(self) -> list[str]:
        return [enzyme.name for enzyme in self.chosen()]

    def set_chosen(self, names: Iterable[str]) -> None:
        wanted = {name.casefold() for name in names}
        for row in range(self.enzyme_list.count()):
            item = self.enzyme_list.item(row)
            enzyme = item.data(Qt.ItemDataRole.UserRole)
            item.setCheckState(
                Qt.CheckState.Checked
                if enzyme.name.casefold() in wanted
                else Qt.CheckState.Unchecked
            )

    def visible_names(self) -> list[str]:
        """The enzymes the filter lets through."""
        return [
            self.enzyme_list.item(row).data(Qt.ItemDataRole.UserRole).name
            for row in range(self.enzyme_list.count())
            if not self.enzyme_list.item(row).isHidden()
        ]

    def _apply_filter(self) -> None:
        text = self.filter_edit.text().strip().casefold()
        commercial = self.commercial_box.isChecked()
        cutters = self._counts is not None and self.cutters_box.isChecked()
        chosen_only = self.chosen_only_box.isChecked()
        for row in range(self.enzyme_list.count()):
            item = self.enzyme_list.item(row)
            enzyme: Enzyme = item.data(Qt.ItemDataRole.UserRole)
            ticked = item.checkState() == Qt.CheckState.Checked
            cuts = self._counts is None or self._counts.get(enzyme.name, 0) > 0
            # What is ticked stays in sight, whatever the two "only" boxes say.
            visible = (
                (not text or text in enzyme.name.casefold() or text in enzyme.site.casefold())
                and (enzyme.is_commercial or not commercial or ticked)
                and (cuts or not cutters or ticked)
                and (ticked or not chosen_only)
            )
            item.setHidden(not visible)
        self._update()

    def _update(self) -> None:
        count = len(self.chosen())
        self.count_label.setText(self.tr("{0} enzymes ticked").format(QLocale().toString(count)))
        self.changed.emit()


class EnzymeSetEditor(StepDialog):
    """Name a set and tick its enzymes. With ``save`` the set is saved on Save, and an
    error keeps the editor open with the reason in its footer."""

    def __init__(
        self,
        enzymes: Iterable[Enzyme],
        enzyme_set: EnzymeSet | None = None,
        parent: QWidget | None = None,
        *,
        save: Callable[[EnzymeSet], object] | None = None,
    ) -> None:
        title = self.tr("Edit Enzyme Set") if enzyme_set else self.tr("New Enzyme Set")
        super().__init__(title, parent)
        self._save = save

        self.name_edit = QLineEdit(enzyme_set.name if enzyme_set else "")
        self.name_edit.setPlaceholderText(self.tr("For example: In our freezer"))
        self.name_edit.setMinimumWidth(280)
        self.picker = EnzymePicker(enzymes, enzyme_set.enzymes if enzyme_set else ())
        # The parts of the picker, under the names they had before it existed.
        self.filter_edit = self.picker.filter_edit
        self.commercial_box = self.picker.commercial_box
        self.chosen_only_box = self.picker.chosen_only_box
        self.enzyme_list = self.picker.enzyme_list
        self.count_label = self.picker.count_label

        form = form_layout()
        form.addRow(self.tr("Name"), self.name_edit)
        body, layout = page()
        layout.addLayout(form)
        layout.addSpacing(SPACE_S)
        layout.addWidget(self.picker, stretch=1)
        self.add_step(
            title,
            body,
            help=self.tr(
                "Tick the enzymes of the set; the filter finds them by name or site. Enzymes "
                "no longer sold show once Only commercially available is cleared."
            ),
            next_text=self.tr("Save"),
        )
        self.resize(520, 620)

        self.name_edit.textChanged.connect(self._update)
        self.picker.changed.connect(self._update)
        self._update()

    def chosen_names(self) -> list[str]:
        return self.picker.chosen_names()

    def set_chosen(self, names: Iterable[str]) -> None:
        self.picker.set_chosen(names)

    def enzyme_set(self) -> EnzymeSet:
        """The set as entered. Raises ``EnzymeSetError`` without a name."""
        return EnzymeSet(self.name_edit.text(), tuple(self.chosen_names()))

    def finish(self) -> None:
        try:
            enzyme_set = self.enzyme_set()
            if self._save is not None:
                self._save(enzyme_set)
        except EnzymeSetError as exc:
            self.set_message(str(exc), warning=True)
            return
        self.accept()

    def _update(self) -> None:
        self.set_message("")
        self.next_button.setEnabled(
            bool(self.name_edit.text().strip()) and bool(self.chosen_names())
        )


class EnzymeSetsDialog(ManageDialog):
    """The user's enzyme sets: make, change and delete them."""

    def __init__(
        self, sets: EnzymeSets, enzymes: Iterable[Enzyme], parent: QWidget | None = None
    ) -> None:
        super().__init__(
            self.tr("Enzyme Sets"),
            parent,
            help=self.tr(
                "Your own choices of enzymes, for example those in the freezer; choose one "
                "in the enzyme table or for a digest. Every change is saved at once."
            ),
            folder=sets.path.parent,
            size=(760, 500),
        )
        self._sets = sets
        self._enzymes = list(enzymes)
        self._by_name = {enzyme.name.casefold(): enzyme for enzyme in self._enzymes}

        self.set_list = self.list
        self.new_button = self.tool("add", self.tr("New Enzyme Set"), self._new)
        self.edit_button = self.tool("edit", self.tr("Edit"), self._edit)
        self.delete_button = self.tool("delete", self.tr("Delete"), self._delete)
        self.members = QTableWidget(0, 2)
        self.members.setHorizontalHeaderLabels([self.tr("Enzyme"), self.tr("Site")])
        style_table(self.members)
        self.members.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        EmptyHint(self.members, self.tr("No enzyme sets yet"), [self.new_button.defaultAction()])
        self.details_layout.addWidget(self.members, stretch=1)

        self.set_list.itemDoubleClicked.connect(lambda _: self._edit())
        sets.changed.connect(self._fill)
        self._fill()

    def current_name(self) -> str | None:
        return self.current_data()

    def _fill(self) -> None:
        self.fill_list((s.name, s.name) for s in self._sets.user_sets())

    def show_current(self) -> None:
        enzyme_set = self._find(self.current_name())
        self.edit_button.setEnabled(enzyme_set is not None)
        self.delete_button.setEnabled(enzyme_set is not None)
        names = enzyme_set.enzymes if enzyme_set else ()
        count = self.tr("{0} enzymes").format(QLocale().toString(len(names)))
        self.show_heading(enzyme_set.name if enzyme_set else "", [count] if enzyme_set else [])
        self.members.setRowCount(len(names))
        self.members.horizontalHeader().setVisible(bool(names))
        for row, name in enumerate(names):
            enzyme = self._by_name.get(name.casefold())
            site = enzyme.notation if enzyme else self.tr("not in the enzyme data")
            self.members.setItem(row, 0, QTableWidgetItem(enzyme.name if enzyme else name))
            self.members.setItem(row, 1, QTableWidgetItem(site))

    def _find(self, name: str | None) -> EnzymeSet | None:
        return next((s for s in self._sets.user_sets() if s.name == name), None)

    def _new(self) -> None:
        self._run_editor(None)

    def _edit(self) -> None:
        name = self.current_name()
        if name is not None:
            self._run_editor(self._find(name))

    def _run_editor(self, enzyme_set: EnzymeSet | None) -> None:
        replacing = enzyme_set.name if enzyme_set else None
        editor = EnzymeSetEditor(
            self._enzymes,
            enzyme_set,
            self,
            save=lambda edited: self._sets.save_set(edited, replacing=replacing),
        )
        if editor.exec() == QDialog.DialogCode.Accepted:
            self.select_data(editor.enzyme_set().name)
        editor.deleteLater()

    def _delete(self) -> None:
        name = self.current_name()
        if name is None or not self.confirm(
            self.tr("Delete Enzyme Set"),
            self.tr("Delete the set {0}? The enzymes themselves stay available.").format(
                repr(name)
            ),
        ):
            return
        try:
            self._sets.delete_set(name)
        except EnzymeSetError as exc:
            self.set_message(str(exc), warning=True)
