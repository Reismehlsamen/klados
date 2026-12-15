"""The styles of the map editor as a page of the management tab: look at those that come
with the program, rename and delete your own, choose the one for new maps, and share
styles as files (export and import)."""

from __future__ import annotations

import re
from pathlib import Path

from PySide6.QtCore import QCoreApplication, Qt
from PySide6.QtWidgets import QCheckBox, QFileDialog, QInputDialog, QWidget

from gui.dialog_frame import hint
from gui.manage_frame import ManageDialog
from gui.map_editor_edits import EditsError
from gui.map_editor_files import STYLE_SUFFIX, MapStyles
from gui.settings import map_style, save_map_style
from gui.spacing import SPACE_S


def _tr(text: str) -> str:
    return QCoreApplication.translate("MapStyles", text)


def choose_and_import(parent: QWidget, styles: MapStyles) -> tuple[list[str], list[str]] | None:
    """Ask for a file of styles and add what is in it; ``None`` if none was chosen.
    Raises ``EditsError``."""
    name, _ = QFileDialog.getOpenFileName(
        parent,
        _tr("Import map styles"),
        str(Path.home()),
        _tr("Map styles (*{0} *.json)").format(STYLE_SUFFIX),
    )
    return styles.import_file(Path(name)) if name else None


def import_summary(added: list[str], present: list[str]) -> str:
    parts = []
    if added:
        parts.append(_tr("Imported: {0}.").format(", ".join(added)))
    if present:
        parts.append(_tr("Already there: {0}.").format(", ".join(present)))
    return " ".join(parts) or _tr("The file holds no styles.")


class MapStylesDialog(ManageDialog):
    """All styles of the map editor."""

    def __init__(self, styles: MapStyles, parent: QWidget | None = None) -> None:
        super().__init__(
            _tr("Map Styles"),
            parent,
            help=_tr(
                "A style keeps how whole classes and kinds look on a map, and the size, font "
                "and background of the picture; single labels and their places stay with the "
                "map. Apply one in the map editor under Style, and save your own there.\n\n"
                "Export gives a style to a colleague as a file; Import adds the styles of such "
                "a file and never replaces one you have: a style of the same name that looks "
                "different comes in with a number."
            ),
            folder=styles.path.parent,
            size=(720, 480),
        )
        self._styles = styles
        self.rename_button = self.tool("edit", _tr("Rename"), self._rename)
        self.delete_button = self.tool("delete", _tr("Delete"), self._delete)
        self.tool_gap()
        self.import_button = self.tool("open", _tr("Import"), self._import)
        self.export_button = self.tool("export", _tr("Export"), self._export)
        self.description_label = hint()
        self.new_maps_box = QCheckBox(_tr("Use for new maps"))
        self.new_maps_box.clicked.connect(self._use_for_new_maps)
        self.details_layout.addWidget(self.description_label)
        self.details_layout.addSpacing(SPACE_S)
        self.details_layout.addWidget(self.new_maps_box)
        self.details_layout.addStretch(1)
        # Names come from other people's files.
        self.message.setTextFormat(Qt.TextFormat.PlainText)
        self.list.itemDoubleClicked.connect(lambda _: self._rename())
        styles.changed.connect(self._fill)
        self._fill()

    def current_name(self) -> str | None:
        return self.current_data()

    def _fill(self) -> None:
        # The user's own come first: they are what this page can change.
        self.fill_list(
            (style.name, style.name) for style in self._styles.own() + self._styles.built_in()
        )
        problem = self._styles.problem()
        if problem:
            self.set_message(problem, warning=True)

    def show_current(self) -> None:
        name = self.current_name()
        style = self._styles.get(name) if name is not None else None
        own = style is not None and self._styles.is_own(style.name)
        for button in (self.rename_button, self.delete_button, self.export_button):
            button.setEnabled(own)
        self.new_maps_box.setVisible(style is not None)
        if style is None:
            self.show_heading("")
            self.description_label.clear()
            return
        facts = [] if own else [_tr("Built in")]
        if style.with_canvas:
            facts.append(_tr("Sets size and font"))
        self.show_heading(style.name, facts)
        self.description_label.setText(style.description)
        self.description_label.setVisible(bool(style.description))
        self.new_maps_box.setChecked(map_style() == style.name)

    # ----------------------------------------------------------------- changes

    def _use_for_new_maps(self, checked: bool) -> None:
        save_map_style((self.current_name() or "") if checked else "")

    def _rename(self) -> None:
        name = self.current_name()
        if name is None or not self._styles.is_own(name):
            return
        new, ok = QInputDialog.getText(self, _tr("Rename Style"), _tr("Name"), text=name)
        if ok and new.strip() != name:
            try:
                self.select_data(self._styles.rename(name, new))
            except EditsError as exc:
                self.set_message(str(exc), warning=True)
            # The style for new maps moved after the list was filled again.
            self.show_current()

    def _delete(self) -> None:
        name = self.current_name()
        if name is None or not self._styles.is_own(name):
            return
        if not self.confirm(_tr("Delete Style"), _tr("Delete the style {0}?").format(name)):
            return
        try:
            self._styles.delete(name)
        except EditsError as exc:
            self.set_message(str(exc), warning=True)

    def _import(self) -> None:
        try:
            result = choose_and_import(self, self._styles)
        except EditsError as exc:
            self.set_message(str(exc), warning=True)
            return
        if result is not None:
            self.show_import(*result)

    def show_import(self, added: list[str], present: list[str]) -> None:
        """Choose what came in and say what happened."""
        if added or present:
            self.select_data((added or present)[0])
        self.set_message(import_summary(added, present))

    def _export(self) -> None:
        name = self.current_name()
        if name is None:
            return
        # Characters Windows does not allow in a file name.
        suggestion = re.sub(r'[<>:"/\\|?*]', "_", name) + STYLE_SUFFIX
        chosen, _ = QFileDialog.getSaveFileName(
            self,
            _tr("Export map style"),
            str(Path.home() / suggestion),
            _tr("Map style (*{0})").format(STYLE_SUFFIX),
        )
        if not chosen:
            return
        path = Path(chosen)
        if path.suffix.lower() != STYLE_SUFFIX:
            path = path.with_name(path.name + STYLE_SUFFIX)
        try:
            self._styles.export(name, path)
        except EditsError as exc:
            self.set_message(str(exc), warning=True)
            return
        self.set_message(_tr("Exported {0}").format(str(path)))
