"""The task tab that edits the picture of a map before it is exported.

One tab per file: it edits the map of its source as the main window last showed it,
and takes the map again whenever the main window shows the source anew (an edit, other
enzymes, another record or kind of map). Each record and kind of map keeps its edits
(``gui/map_editor.py``) for as long as the tab is open, also after its file was closed.
The tab has its own actions, so that the main window only opens it and tells it when to
look again. Nothing it does changes a record.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

from PySide6.QtCore import QCoreApplication, QPoint, Qt, QTimer
from PySide6.QtGui import QAction, QFont, QGuiApplication, QImage, QKeySequence, QShowEvent
from PySide6.QtWidgets import (
    QFileDialog,
    QHBoxLayout,
    QInputDialog,
    QLabel,
    QMenu,
    QMessageBox,
    QPushButton,
    QSplitter,
    QToolButton,
)

from core.analysis import CutSite
from core.analysis.orf import Orf
from core.model import SequenceRecord
from gui.appinfo import APP_NAME
from gui.document import Document
from gui.export import EXPORT_SUFFIXES, draw_image
from gui.icons import icon
from gui.map_editor import MapEditSession, MapSessions
from gui.map_editor_apply import export_edited, paint_page
from gui.map_editor_canvas import CanvasArea, MapCanvas, Preview
from gui.map_editor_edits import (
    EXPORT_DPI,
    NO_EDITS,
    EditsError,
    MapEdits,
    NoteKind,
    Style,
)
from gui.map_editor_files import (
    EDITS_SUFFIX,
    MapStyle,
    read_edits,
    write_edits,
)
from gui.map_editor_inspector import Inspector
from gui.map_editor_source import MapSource
from gui.map_editor_styles import choose_and_import, import_summary
from gui.map_view import MapMode
from gui.panel import TOOL_ICON_SIZE, Panel, secondary, tool_button
from gui.primer_style import PrimerSite
from gui.settings import (
    map_details_shown,
    map_lines_shown,
    map_style,
    save_map_details_shown,
    save_map_lines_shown,
)
from gui.spacing import SPACE_S, SPACE_XS
from gui.tabs.base import TaskTab

if TYPE_CHECKING:
    from gui.main_window import MainWindow
    from gui.open_files import OpenFile


def kind_title() -> str:
    return QCoreApplication.translate("MapEditorTab", "Edit Map")


@dataclass(frozen=True)
class ShownMap:
    """The map the main window shows, with all that is drawn on it."""

    document: Document
    index: int
    record: SequenceRecord
    mode: MapMode
    cuts: tuple[CutSite, ...]
    orfs: tuple[Orf, ...]
    primer_sites: tuple[PrimerSite, ...]
    font: QFont

    def is_same(self, other: ShownMap | None) -> bool:
        return (
            other is not None
            and self.document is other.document
            and self.index == other.index
            and self.record is other.record
            and self.mode is other.mode
            and self.cuts == other.cuts
            and self.orfs == other.orfs
            and self.primer_sites == other.primer_sites
        )


class MapEditorTab(TaskTab):
    """Edits the map of its source file."""

    def __init__(self, window: MainWindow, source: OpenFile | None) -> None:
        super().__init__(window, source, kind_title)
        # The map taken last from the main window, and the one the session shows.
        self._latest: ShownMap | None = None
        self._map: ShownMap | None = None
        self.sessions = MapSessions(self)
        self.styles = window.map_styles
        self._session: MapEditSession | None = None
        self._copied: Style | None = None
        self._last_directory = Path.home()
        self._exported: Path | None = None
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(0)
        self._timer.timeout.connect(self._show_latest)

        self.canvas = MapCanvas()
        self.canvas_area = CanvasArea(self.canvas)
        self.inspector = Inspector()
        self._build_actions()
        self._build_layout()
        self.canvas.context_menu_requested.connect(self._show_context_menu)
        self.canvas.hovered.connect(self._show_hint)
        self.canvas.zoom_changed.connect(self._update_zoom)
        self.inspector.details_button.setChecked(map_details_shown())
        self.inspector.details_button.toggled.connect(save_map_details_shown)
        self.inspector.lines_button.setChecked(map_lines_shown())
        self.inspector.lines_button.toggled.connect(save_map_lines_shown)
        self._update()
        self.refresh()

    # ----------------------------------------------------------------- building

    def _action(
        self, text: str, slot: Callable[[], object], icon_name: str = "", shortcut=None
    ) -> QAction:
        action = QAction(text, self)
        if icon_name:
            action.setIcon(icon(icon_name))
        if shortcut is not None:
            action.setShortcut(shortcut)
            action.setShortcutContext(Qt.ShortcutContext.WindowShortcut)
            self.addAction(action)
        action.triggered.connect(lambda _checked=False: slot())
        return action

    def _build_actions(self) -> None:
        keys = QKeySequence.StandardKey
        self.undo_action = self._action(self.tr("&Undo"), self._undo, "undo", keys.Undo)
        self.redo_action = self._action(self.tr("&Redo"), self._redo, "redo", keys.Redo)
        self.text_action = self._action(self.tr("Add Text"), self.canvas.add_text, "text")
        self.arrow_action = self._action(
            self.tr("Add Arrow"), lambda: self.canvas.add_note(NoteKind.ARROW), "arrow"
        )
        self.frame_action = self._action(
            self.tr("Add Frame"), lambda: self.canvas.add_note(NoteKind.FRAME), "frame"
        )
        self.copy_action = self._action(self.tr("Copy"), self.copy_picture, "copy", keys.Copy)
        self.copy_action.setToolTip(self.tr("Copy the picture, to paste it elsewhere"))
        self.export_action = self._action(
            self.tr("Export..."), self.choose_and_export, "export", keys.Save
        )
        self.export_action.setToolTip(self.tr("Export the picture as PNG, SVG or PDF"))
        # No Ctrl+O: in a tab of the main window that opens a file, as everywhere.
        self.open_edits_action = self._action(
            self.tr("&Open Edits..."), self.choose_and_open_edits, "open"
        )
        self.save_edits_action = self._action(
            self.tr("&Save Edits..."), self.choose_and_save_edits, "save", keys.SaveAs
        )
        self.reset_action = self._action(self.tr("&Reset All"), self._reset_all)
        self.copy_format_action = self._action(
            self.tr("Copy Format"), self.copy_format, shortcut=QKeySequence("Ctrl+Shift+C")
        )
        self.paste_format_action = self._action(
            self.tr("Apply Format"), self.apply_format, shortcut=QKeySequence("Ctrl+Shift+V")
        )
        self.rename_action = self._action(self.tr("Change Text"), self._rename)
        self.keep_action = self._action(self.tr("Keep Only Selected"), self._keep_only)
        self.keep_action.setToolTip(self.tr("Hide everything else of this kind"))
        self.hide_action = self._action(self.tr("Hide"), self._hide)
        self.reset_place_action = self._action(self.tr("Reset Position"), self._reset_place)
        self.reset_selected_action = self._action(self.tr("Reset"), self._reset_selected)
        self.select_all_action = self._action(
            self.tr("Select All"), self._select_all, shortcut=keys.SelectAll
        )
        self.fit_action = self._action(
            self.tr("Fit in Window"), self.canvas.fit, shortcut=QKeySequence("Ctrl+0")
        )
        self.real_size_action = self._action(
            self.tr("Size on Paper"),
            lambda: self.canvas.set_zoom(self.canvas.real_zoom()),
            shortcut=QKeySequence("Ctrl+1"),
        )
        self.zoom_in_action = self._action(
            self.tr("Zoom In"), lambda: self.canvas.zoom_by(1.25), shortcut=keys.ZoomIn
        )
        self.zoom_out_action = self._action(
            self.tr("Zoom Out"), lambda: self.canvas.zoom_by(0.8), shortcut=keys.ZoomOut
        )
        self.preview_actions: dict[Preview, QAction] = {}
        for preview, text in (
            (Preview.EDITED, self.tr("With Edits")),
            (Preview.ORIGINAL, self.tr("Show Original")),
            (Preview.GRAYSCALE, self.tr("In Grayscale")),
            (Preview.PROTANOPIA, self.tr("Without Red (Protanopia)")),
            (Preview.DEUTERANOPIA, self.tr("Without Green (Deuteranopia)")),
            (Preview.TRITANOPIA, self.tr("Without Blue (Tritanopia)")),
        ):
            action = self._action(text, lambda preview=preview: self.set_preview(preview))
            action.setCheckable(True)
            self.preview_actions[preview] = action

    def _menu_button(self, text: str, icon_name: str, menu: QMenu) -> QToolButton:
        button = QToolButton()
        button.setText(text)
        button.setIcon(icon(icon_name))
        button.setIconSize(TOOL_ICON_SIZE)
        button.setAutoRaise(True)
        button.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        button.setMenu(menu)
        return button

    def _build_layout(self) -> None:
        self.style_menu = QMenu(self)
        self.style_menu.setToolTipsVisible(True)
        self.style_menu.aboutToShow.connect(self._fill_style_menu)
        edits_menu = QMenu(self)
        edits_menu.addActions([self.open_edits_action, self.save_edits_action])
        edits_menu.addSeparator()
        edits_menu.addAction(self.reset_action)
        view_menu = QMenu(self)
        view_menu.addActions(
            [self.fit_action, self.real_size_action, self.zoom_in_action, self.zoom_out_action]
        )
        view_menu.addSeparator()
        view_menu.addActions(list(self.preview_actions.values()))

        add_menu = QMenu(self)
        add_menu.addActions([self.text_action, self.arrow_action, self.frame_action])

        # Left what changes the picture, right what looks at it, keeps it or takes it away.
        bar = QHBoxLayout()
        bar.setSpacing(2)
        for action in (self.undo_action, self.redo_action):
            bar.addWidget(tool_button(action))
        bar.addSpacing(10)
        bar.addWidget(self._menu_button(self.tr("Add"), "add", add_menu))
        bar.addWidget(self._menu_button(self.tr("Style"), "style", self.style_menu))
        bar.addStretch(1)
        self.view_button = self._menu_button("", "view", view_menu)
        bar.addWidget(self.view_button)
        bar.addSpacing(10)
        bar.addWidget(self._menu_button(self.tr("Edits"), "save", edits_menu))
        bar.addWidget(tool_button(self.copy_action, text=True))
        self.export_button = QPushButton(icon("export"), self.tr("Export..."))
        self.export_button.setToolTip(self.export_action.toolTip())
        self.export_button.clicked.connect(self.choose_and_export)
        bar.addWidget(self.export_button)

        self.map_panel = Panel(self.tr("Map"), self.canvas_area)
        self.side_panel = Panel(self.tr("Properties"), self.inspector)
        body = QSplitter(Qt.Orientation.Horizontal)
        body.addWidget(self.map_panel)
        body.addWidget(self.side_panel)
        body.setStretchFactor(0, 1)
        body.setSizes([860, 300])
        body.setHandleWidth(8)
        body.setChildrenCollapsible(False)

        self.hint_label = secondary(QLabel())
        # It names styles from other people's files.
        self.hint_label.setTextFormat(Qt.TextFormat.PlainText)
        self.save_next_button = QPushButton(self.tr("Save Edits Next to It"))
        self.save_next_button.setToolTip(
            self.tr("Save the edits beside the picture, to open and change them again")
        )
        self.save_next_button.clicked.connect(self.save_edits_next_to_picture)
        self.save_next_button.hide()
        status = QHBoxLayout()
        status.addWidget(self.hint_label, stretch=1)
        status.addWidget(self.save_next_button)
        # As high with the button as without, so that nothing jumps when it appears.
        status.setContentsMargins(4, 0, 4, 0)
        self.hint_label.setMinimumHeight(self.save_next_button.sizeHint().height())

        layout = self.content_layout
        layout.setContentsMargins(SPACE_S, SPACE_S, SPACE_S, SPACE_XS)
        layout.setSpacing(SPACE_S)
        layout.addLayout(bar)
        layout.addWidget(body, stretch=1)
        layout.addLayout(status)

    # ------------------------------------------------------------ what is edited

    @property
    def session(self) -> MapEditSession | None:
        return self._session

    def refresh(self) -> None:
        """Take the map of the source if the main window shows it now; it is laid out
        once the tab is shown and the main window is done changing it."""
        shown = self.main_window._shown_map()
        if self.source is not None and shown is not None and shown.document is self.source.document:
            self._latest = shown
            if self.isVisible():
                self._timer.start()

    def _show_latest(self) -> None:
        """Show the map taken last; nothing to do while nobody looks."""
        shown = self._latest
        if not self.isVisible() or shown is None or shown.is_same(self._map):
            return
        self._map = shown
        self._set_session(
            self.sessions.get(
                shown.document, shown.index, shown.mode, self._make_source, self._first_edits()
            )
        )

    def title(self) -> str:
        """With a ``*`` while edits are in no file, as file tabs have."""
        return super().title() + ("" if self.may_close() else "*")

    def may_close(self) -> bool:
        """False while a map of the tab has edits that are in no file."""
        return self.source is None or not self.sessions.unsaved(self.source.document)

    def ask_to_close(self) -> bool:
        """Show each map with edits that are in no file and offer to save them; this
        works after the source was closed too, as each session keeps its map. False if
        the user keeps the tab."""
        if self.may_close():
            return True
        self.main_window.show_task(self)
        buttons = QMessageBox.StandardButton
        for session in self.sessions.unsaved(self.source.document):
            self._set_session(session)
            answer = QMessageBox.question(
                self,
                APP_NAME,
                self.tr("The map of {0} was edited. Save the edits?").format(session.source.title),
                buttons.Save | buttons.Discard | buttons.Cancel,
                buttons.Save,
            )
            if answer == buttons.Cancel or (
                answer == buttons.Save and not self.choose_and_save_edits()
            ):
                return False
        return True

    def _make_source(self) -> MapSource:
        shown = self._map
        return MapSource(
            shown.record,
            shown.mode,
            shown.font,
            shown.cuts,
            shown.orfs,
            shown.primer_sites,
        )

    def _first_edits(self) -> MapEdits:
        # Reading the styles can move the style for new maps: read them first.
        styles = self.styles.all()
        style = next((style for style in styles if style.name == map_style()), None)
        if style is None:
            return NO_EDITS
        return style.applied_to(NO_EDITS, circular=self._map.mode is MapMode.CIRCULAR)

    def _set_session(self, session: MapEditSession | None) -> None:
        if session is not self._session:
            if self._session is not None:
                self._session.changed.disconnect(self._update)
                self._session.selection_changed.disconnect(self._update)
                self._session.history_changed.disconnect(self._update)
            self._session = session
            if session is not None:
                session.changed.connect(self._update)
                session.selection_changed.connect(self._update)
                session.history_changed.connect(self._update)
            self.canvas.set_session(session)
            self.inspector.set_session(session)
            self._set_exported(None)
        self._update()

    def _update(self) -> None:
        """Bring the title and the actions in line with the session."""
        session = self._session
        has = session is not None
        name = session.source.title if has else ""
        self.title_changed.emit()
        if has:
            kind = self.tr("Circular") if session.source.is_circular else self.tr("Linear")
            self.map_panel.set_info(f"{name}, {kind.lower()}")
        for action in (
            self.text_action,
            self.arrow_action,
            self.frame_action,
            self.copy_action,
            self.export_action,
            self.open_edits_action,
            self.save_edits_action,
            self.select_all_action,
        ):
            action.setEnabled(has)
        self.export_button.setEnabled(has)
        self.undo_action.setEnabled(has and session.undo_stack.canUndo())
        self.redo_action.setEnabled(has and session.undo_stack.canRedo())
        if has:
            undo, redo = session.undo_stack.undoText(), session.undo_stack.redoText()
            self.undo_action.setToolTip(self.tr("Undo: {0}").format(undo) if undo else "")
            self.redo_action.setToolTip(self.tr("Redo: {0}").format(redo) if redo else "")
        self.reset_action.setEnabled(has and bool(session.edits))
        selected = has and bool(session.selection)
        for action in (
            self.copy_format_action,
            self.hide_action,
            self.keep_action,
            self.reset_selected_action,
        ):
            action.setEnabled(selected)
        self.paste_format_action.setEnabled(selected and self._copied is not None)
        self.reset_place_action.setEnabled(
            selected and any(g in session.edits.positions for g in session.selection)
        )
        one = session.selection[0] if selected and len(session.selection) == 1 else None
        self.rename_action.setEnabled(one is not None and session.runs(one) is not None)
        for preview, action in self.preview_actions.items():
            action.setChecked(preview is self.canvas.preview)
        self._show_hint("")

    def _update_zoom(self) -> None:
        percent = round(100 * self.canvas.zoom / self.canvas.real_zoom())
        if self.canvas.fits:
            self.view_button.setText(self.tr("Fit ({0}%)").format(percent))
        else:
            self.view_button.setText(f"{percent}%")

    def _show_hint(self, group: str) -> None:
        if self._exported is not None and not group:
            self.hint_label.setText(self.tr("Exported {0}").format(str(self._exported)))
            return
        session = self._session
        if session is None:
            self.hint_label.setText(self.tr("Open a file to edit its map."))
        elif self.canvas.preview is not Preview.EDITED:
            self.hint_label.setText(
                self.tr("Only the view: {0}. What you export is not affected.").format(
                    self.preview_actions[self.canvas.preview].text()
                )
            )
        elif group:
            name = session.source.subject(group).name
            if session.runs(group) is not None:
                text = self.tr("{0}: drag its text to move it, double-click to change it.")
            else:
                text = self.tr("{0}: click to change how it looks.")
            self.hint_label.setText(text.format(name))
        else:
            self.hint_label.setText(
                self.tr("Click something to change it. Drag a label to move it. Del hides.")
            )

    def showEvent(self, event: QShowEvent) -> None:
        super().showEvent(event)
        self._show_latest()

    # ------------------------------------------------------------------ actions

    def _undo(self) -> None:
        if self._session is not None:
            self.canvas.finish_text(True)
            self._session.undo()

    def _redo(self) -> None:
        if self._session is not None:
            self._session.redo()

    def _rename(self) -> None:
        if self._session is not None and self._session.selection:
            self.canvas.edit_text(self._session.selection[0])

    def _hide(self) -> None:
        self._session.hide_selected()

    def _keep_only(self) -> None:
        self._session.keep_only_selected()

    def _reset_place(self) -> None:
        self._session.reset_place()

    def _reset_selected(self) -> None:
        self._session.reset_selected()

    def _reset_all(self) -> None:
        self._session.reset_all()

    def _select_all(self) -> None:
        session = self._session
        if session is not None:
            session.select(element.group for element in session.drawing.elements)

    def copy_format(self) -> None:
        if self._session is not None:
            self._copied = self._session.format()
            self._update()

    def apply_format(self) -> None:
        if self._session is not None and self._copied is not None:
            self._session.apply_format(self._copied)

    def set_preview(self, preview: Preview) -> None:
        """Show the picture as it is, or as others would see it. Never what is exported."""
        self.canvas.set_preview(preview)
        self._update()

    def _show_context_menu(self, at: QPoint) -> None:
        session = self._session
        if session is None:
            return
        menu = QMenu(self)
        if session.selection:
            menu.addActions([self.rename_action, self.hide_action, self.keep_action])
            for scope in session.scopes()[1:]:
                menu.addAction(
                    self.tr("Select {0}").format(session.scope_label(scope)),
                    lambda scope=scope: session.set_scope(scope),
                )
            menu.addSeparator()
            menu.addActions([self.copy_format_action, self.paste_format_action])
            menu.addSeparator()
            menu.addActions([self.reset_place_action, self.reset_selected_action])
        else:
            menu.addActions([self.text_action, self.arrow_action, self.frame_action])
            menu.addSeparator()
            menu.addAction(self.select_all_action)
        menu.exec(at)
        menu.deleteLater()

    # ------------------------------------------------------------------- styles

    def _fill_style_menu(self) -> None:
        menu = self.style_menu
        menu.clear()
        self.styles.reload()
        groups = (self.styles.built_in(), self.styles.own())
        default = map_style()
        for styles in groups:
            if styles and not menu.isEmpty():
                menu.addSeparator()
            for style in styles:
                text = style.name.replace("&", "&&")
                if style.name == default:
                    text = self.tr("{0} (for new maps)").format(text)
                action = menu.addAction(text, lambda style=style: self._session.apply_style(style))
                action.setToolTip(style.description)
        menu.addSeparator()
        menu.addAction(self.tr("Save as Style..."), self._choose_and_save_style)
        menu.addAction(self.tr("Import Styles..."), self._import_styles)
        menu.addAction(self.tr("Manage Styles..."), self.main_window.show_map_styles)
        menu.setEnabled(self._session is not None)

    def _import_styles(self) -> None:
        try:
            result = choose_and_import(self, self.styles)
        except EditsError as exc:
            QMessageBox.critical(self, self.tr("Cannot import styles"), str(exc))
            return
        if result is not None:
            self.hint_label.setText(import_summary(*result))

    def _choose_and_save_style(self) -> None:
        if self._session is None:
            return
        name, accepted = QInputDialog.getText(
            self,
            self.tr("Save as Style"),
            self.tr(
                "Name of the style. It keeps what was changed for whole classes and kinds,\n"
                "and the size, font and background, but not single labels."
            ),
        )
        if accepted and name.strip():
            self.save_style(name.strip())

    def save_style(self, name: str) -> bool:
        """Keep the general part of the edits as a style of the user."""
        own = {style.name.casefold() for style in self.styles.own()}
        if name.casefold() in own:
            buttons = QMessageBox.StandardButton
            answer = QMessageBox.question(
                self, APP_NAME, self.tr("Replace the style {0}?").format(name)
            )
            if answer != buttons.Yes:
                return False
        try:
            self.styles.save(MapStyle(name, self._session.edits))
        except EditsError as exc:
            QMessageBox.critical(self, self.tr("Cannot save style"), str(exc))
            return False
        return True

    # -------------------------------------------------------------------- edits

    def _suggestion(self, suffix: str) -> Path:
        name = "_".join(self._session.source.title.split()) or "map"
        return self._last_directory / f"{name}{suffix}"

    def choose_and_open_edits(self) -> None:
        name, _ = QFileDialog.getOpenFileName(
            self, self.tr("Open edits"), str(self._last_directory), self._edits_filter()
        )
        if name:
            self.open_edits(Path(name))

    def open_edits(self, path: Path) -> bool:
        """Give the map the edits in a file, as one step that can be undone."""
        try:
            content = read_edits(path)
        except EditsError as exc:
            QMessageBox.critical(self, self.tr("Cannot open edits"), str(exc))
            return False
        self._last_directory = path.parent
        session = self._session
        clean = not session.is_modified
        session.set_edits(content.edits, self.tr("Open edits"))
        if clean:
            session.mark_saved()
        missing = session.missing()
        if missing:
            shown = "\n".join(missing[:12]) + ("\n..." if len(missing) > 12 else "")
            QMessageBox.information(
                self,
                self.tr("Open edits"),
                self.tr("This map does not have everything that was edited:\n{0}").format(shown),
            )
        self._update()
        return True

    def _edits_filter(self) -> str:
        return self.tr("Map edits (*{0})").format(EDITS_SUFFIX)

    def choose_and_save_edits(self) -> bool:
        """Ask for a file and save the edits in it. Returns False if nothing was saved."""
        if self._session is None:
            return False
        name, _ = QFileDialog.getSaveFileName(
            self, self.tr("Save edits"), str(self._suggestion(EDITS_SUFFIX)), self._edits_filter()
        )
        if not name:
            return False
        path = Path(name)
        if path.suffix.lower() != EDITS_SUFFIX:
            path = path.with_name(path.name + EDITS_SUFFIX)
        return self.save_edits(path)

    def save_edits(self, path: Path) -> bool:
        self.canvas.finish_text(True)
        try:
            write_edits(path, self._session.file_content())
        except EditsError as exc:
            QMessageBox.critical(self, self.tr("Cannot save edits"), str(exc))
            return False
        self._session.mark_saved()
        self._last_directory = path.parent
        self._set_exported(None)
        self._update()
        self.hint_label.setText(self.tr("Saved {0}").format(str(path)))
        return True

    def save_edits_next_to_picture(self) -> None:
        if self._exported is None:
            return
        path = self._exported.with_suffix(EDITS_SUFFIX)
        if path.exists():
            answer = QMessageBox.question(self, APP_NAME, self.tr("Replace {0}?").format(path.name))
            if answer != QMessageBox.StandardButton.Yes:
                return
        self.save_edits(path)

    # ---------------------------------------------------------------- exporting

    def choose_and_export(self) -> None:
        if self._session is None:
            return
        self.canvas.finish_text(True)
        filters = {
            self.tr("PNG image (*.png)"): ".png",
            self.tr("SVG drawing (*.svg)"): ".svg",
            self.tr("PDF document (*.pdf)"): ".pdf",
        }
        name, chosen = QFileDialog.getSaveFileName(
            self, self.tr("Export map"), str(self._suggestion(".png")), ";;".join(filters)
        )
        if not name:
            return
        path = Path(name)
        if path.suffix.lower() not in EXPORT_SUFFIXES:
            path = path.with_name(path.name + filters.get(chosen, ".png"))
        self.export(path)

    def export(self, path: Path) -> bool:
        session = self._session
        try:
            export_edited(path, session.drawing, session.edits.canvas, session.source.title)
        except OSError as exc:
            QMessageBox.critical(self, self.tr("Cannot export map"), str(exc))
            return False
        self._last_directory = path.parent
        self._set_exported(path)
        self._show_hint("")
        return True

    def _set_exported(self, path: Path | None) -> None:
        self._exported = path
        session = self._session
        self.save_next_button.setVisible(
            path is not None and session is not None and session.is_modified
        )

    def picture(self) -> QImage:
        """The picture as it would be exported as PNG."""
        session = self._session
        canvas = session.edits.canvas
        drawing = session.drawing
        return draw_image(
            drawing.size * canvas.unit,
            drawing.background,
            lambda painter: paint_page(painter, drawing, canvas),
            dpi=None if canvas.dpi == EXPORT_DPI else canvas.dpi,
        )

    def copy_picture(self) -> None:
        if self._session is None:
            return
        self.canvas.finish_text(True)
        image = self.picture()
        if image.isNull():
            QMessageBox.critical(
                self, self.tr("Cannot copy map"), self.tr("The picture is too large.")
            )
            return
        QGuiApplication.clipboard().setImage(image)
        self._set_exported(None)
        self.hint_label.setText(self.tr("Copied the picture"))
