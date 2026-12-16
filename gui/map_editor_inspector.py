"""The side panel of the map editor: what can be changed about what is selected, or,
with nothing selected, about the picture as a whole.

The panel keeps nothing: it shows the look of the selection and calls the session.
"""

from __future__ import annotations

from collections.abc import Callable

from PySide6.QtCore import QCoreApplication, QSize, Qt, Signal
from PySide6.QtGui import QColor, QFont, QIcon, QPainter, QPalette, QPen, QPixmap
from PySide6.QtWidgets import (
    QButtonGroup,
    QCheckBox,
    QColorDialog,
    QComboBox,
    QDoubleSpinBox,
    QFontComboBox,
    QGridLayout,
    QHBoxLayout,
    QLabel,
    QMenu,
    QPushButton,
    QRadioButton,
    QScrollArea,
    QSizePolicy,
    QStackedWidget,
    QToolButton,
    QVBoxLayout,
    QWidget,
    QWidgetAction,
)

from gui.export import MAX_PIXELS
from gui.feature_style import FeatureClass, Theme, class_label
from gui.icons import icon
from gui.map_drawing import MapRole
from gui.map_editor import Align, MapEditSession, Scope, role_label
from gui.map_editor_edits import (
    MAX_LINE_WIDTH,
    MAX_MM,
    MAX_POINTS,
    MAX_TEXT,
    MIN_MM,
    MIN_POINTS,
    MIN_TEXT,
    POINTS_PER_MM,
    TRANSPARENT,
    WHITE,
    Dash,
    NoteKind,
    Purpose,
    Script,
    plain_runs,
)
from gui.map_editor_text import SYMBOLS, RunEdit
from gui.panel import TOOL_ICON_SIZE, border_colour, secondary

_COLUMNS = 8
_SWATCH = QSize(18, 18)
_RECENT = 8
_GRAYS = ("#0b0b0b", "#52514e", "#898781", "#c3c2b7", "#e8e6df", "#ffffff")
_RESOLUTIONS = (144, 220, 300, 600)


def _tr(text: str) -> str:
    return QCoreApplication.translate("MapEditor", text)


def purpose_label(purpose: Purpose) -> str:
    return {
        Purpose.EXPORT: _tr("As exported"),
        Purpose.ONE_COLUMN: _tr("Paper, one column"),
        Purpose.TWO_COLUMNS: _tr("Paper, two columns"),
        Purpose.SLIDE: _tr("Slide"),
        Purpose.POSTER: _tr("Poster"),
    }[purpose]


def _swatch_icon(color: QColor | None, palette: QPalette, ratio: float) -> QIcon:
    """A patch of colour; crossed out where there is none."""
    pixmap = QPixmap(_SWATCH * ratio)
    pixmap.setDevicePixelRatio(ratio)
    pixmap.fill(Qt.GlobalColor.transparent)
    painter = QPainter(pixmap)
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    # The outline keeps white and black patches apart from a light or dark panel.
    painter.setPen(QPen(palette.color(QPalette.ColorRole.PlaceholderText), 1))
    painter.setBrush(color if color is not None else Qt.BrushStyle.NoBrush)
    area = pixmap.deviceIndependentSize()
    painter.drawRoundedRect(1, 1, int(area.width()) - 2, int(area.height()) - 2, 3, 3)
    if color is None:
        painter.drawLine(3, int(area.height()) - 3, int(area.width()) - 3, 3)
    painter.end()
    return QIcon(pixmap)


class RecentColors:
    """The colours used last in this session of the program, shared by every palette."""

    def __init__(self) -> None:
        self.names: list[str] = []

    def add(self, name: str) -> None:
        if name in self.names:
            self.names.remove(name)
        self.names = [name, *self.names][:_RECENT]


class SwatchGrid(QWidget):
    """Patches of colour to click: those of the classes, grays and the ones used last."""

    picked = Signal(str)

    def __init__(self, recent: RecentColors, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._recent = recent
        self._current: str | None = None
        self._buttons: list[QToolButton] = []
        self._layout = QGridLayout(self)
        self._layout.setContentsMargins(0, 0, 0, 0)
        self._layout.setSpacing(1)
        self._layout.setColumnStretch(_COLUMNS, 1)
        self._shown: tuple[str, ...] = ()
        self._fill()

    def set_current(self, name: str | None) -> None:
        self._current = name
        self._fill()

    def _fill(self) -> None:
        theme = Theme.for_export()
        names = {theme.fill(cls).name(): class_label(cls) for cls in FeatureClass}
        names.update({gray: gray for gray in _GRAYS if gray not in names})
        names.update({name: name for name in self._recent.names if name not in names})
        shown = tuple(names)
        if shown != self._shown:
            self._shown = shown
            for button in self._buttons:
                self._layout.removeWidget(button)
                button.deleteLater()
            self._buttons = []
            for position, (name, label) in enumerate(names.items()):
                button = QToolButton()
                button.setAutoRaise(True)
                button.setCheckable(True)
                button.setIconSize(_SWATCH)
                button.setToolTip(label)
                button.setAccessibleName(label)
                button.clicked.connect(lambda _checked, name=name: self._pick(name))
                self._layout.addWidget(button, position // _COLUMNS, position % _COLUMNS)
                self._buttons.append(button)
        ratio = self.devicePixelRatioF()
        for name, button in zip(shown, self._buttons, strict=True):
            button.setIcon(_swatch_icon(QColor(name), self.palette(), ratio))
            button.setChecked(name == self._current)

    def _pick(self, name: str) -> None:
        self.set_current(name)
        self.picked.emit(name)


class ColorButton(QToolButton):
    """Shows a colour and opens the palette. ``picked`` carries "" for "automatic"."""

    picked = Signal(str)

    def __init__(
        self,
        recent: RecentColors,
        automatic: str = "",
        *,
        alpha: bool = False,
        parent: QWidget | None = None,
    ) -> None:
        super().__init__(parent)
        self._recent = recent
        self._alpha = alpha
        self._color: str | None = None
        self.setAutoRaise(False)
        self.setIconSize(_SWATCH)
        self.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        menu = QMenu(self)
        self.grid = SwatchGrid(recent)
        self.grid.setContentsMargins(6, 6, 6, 6)
        self.grid.picked.connect(self._pick)
        holder = QWidgetAction(menu)
        holder.setDefaultWidget(self.grid)
        menu.addAction(holder)
        if automatic:
            menu.addAction(automatic, lambda: self._pick(""))
        menu.addAction(_tr("More Colors..."), self.choose)
        menu.aboutToShow.connect(lambda: self.grid.set_current(self._color))
        self.setMenu(menu)

    def set_color(self, name: str | None, *, mixed: bool = False) -> None:
        self._color = name
        color = QColor(name) if name else None
        self.setIcon(_swatch_icon(color, self.palette(), self.devicePixelRatioF()))
        self.setToolTip(_tr("Several") if mixed else (name or _tr("None")))

    def choose(self) -> None:
        name = choose_color(self, self._color, alpha=self._alpha)
        if name:
            self._pick(name)

    def _pick(self, name: str) -> None:
        self.menu().close()
        if name:
            self._recent.add(name)
        self.picked.emit(name)


def choose_color(parent: QWidget, name: str | None, *, alpha: bool = False) -> str:
    """Ask for any colour; "" if the user cancelled."""
    options = QColorDialog.ColorDialogOption(0)
    if alpha:
        options = QColorDialog.ColorDialogOption.ShowAlphaChannel
    color = QColorDialog.getColor(QColor(name or "#2774d0"), parent, _tr("Color"), options)
    if not color.isValid():
        return ""
    with_alpha = alpha and color.alpha() < 255
    return color.name(QColor.NameFormat.HexArgb if with_alpha else QColor.NameFormat.HexRgb)


class _Row(QWidget):
    """A label and the controls that belong to it."""

    def __init__(self, label: str, *controls: QWidget) -> None:
        super().__init__()
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        self.label = QLabel(label)
        layout.addWidget(self.label)
        layout.addStretch(1)
        for control in controls:
            layout.addWidget(control)
        if controls:
            self.label.setBuddy(controls[0])


def _heading(text: str = "") -> QLabel:
    label = QLabel(text)
    font = QFont(label.font())
    font.setWeight(QFont.Weight.DemiBold)
    label.setFont(font)
    label.setWordWrap(True)
    return label


def _expander(text: str) -> QToolButton:
    """A switch that folds the part under it away."""
    button = QToolButton()
    button.setText(text)
    button.setAutoRaise(True)
    button.setCheckable(True)
    button.setArrowType(Qt.ArrowType.RightArrow)
    button.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
    button.toggled.connect(
        lambda shown: button.setArrowType(
            Qt.ArrowType.DownArrow if shown else Qt.ArrowType.RightArrow
        )
    )
    return button


def _folded(*widgets: QWidget) -> QWidget:
    """The part under an expander, set in a little."""
    box = QWidget()
    layout = QVBoxLayout(box)
    layout.setContentsMargins(12, 0, 0, 0)
    layout.setSpacing(4)
    for widget in widgets:
        layout.addWidget(widget)
    return box


class _Line(QWidget):
    """A quiet line between two parts of the panel."""

    def __init__(self) -> None:
        super().__init__()
        self.setFixedHeight(13)

    def paintEvent(self, _event) -> None:
        painter = QPainter(self)
        painter.setPen(QPen(border_colour(self.palette()), 1))
        painter.drawLine(0, 6, self.width(), 6)
        painter.end()


class Inspector(QScrollArea):
    """The side panel."""

    def __init__(self, recent: RecentColors | None = None, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.recent = recent or RecentColors()
        self._session: MapEditSession | None = None
        self._loading = False
        self._text_group = ""
        self._fold_lines = False
        self.setWidgetResizable(True)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.pages = QStackedWidget()
        self.selection_page = self._build_selection_page()
        self.picture_page = self._build_picture_page()
        self.pages.addWidget(self.picture_page)
        self.pages.addWidget(self.selection_page)
        self.setWidget(self.pages)
        self.setBackgroundRole(QPalette.ColorRole.Base)
        self.pages.setBackgroundRole(QPalette.ColorRole.Base)
        self.viewport().setBackgroundRole(QPalette.ColorRole.Base)
        self.setMinimumWidth(280)

    def set_session(self, session: MapEditSession | None) -> None:
        if session is self._session:
            return
        if self._session is not None:
            self._session.changed.disconnect(self.refresh)
            self._session.selection_changed.disconnect(self.refresh)
        self._session = session
        if session is not None:
            session.changed.connect(self.refresh)
            session.selection_changed.connect(self.refresh)
        self.refresh()

    # ------------------------------------------------------- page of a selection

    def _build_selection_page(self) -> QWidget:
        page = QWidget()
        layout = QVBoxLayout(page)
        layout.setContentsMargins(14, 10, 14, 10)
        layout.setSpacing(6)

        self.title_label = _heading()
        layout.addWidget(self.title_label)
        self.scope_buttons = QButtonGroup(page)
        self.scope_row = QWidget()
        scopes = QVBoxLayout(self.scope_row)
        scopes.setContentsMargins(0, 0, 0, 0)
        scopes.setSpacing(0)
        self._scope_buttons: dict[Scope, QRadioButton] = {}
        for scope in Scope:
            button = QRadioButton()
            button.clicked.connect(lambda _checked, scope=scope: self._set_scope(scope))
            self.scope_buttons.addButton(button)
            self._scope_buttons[scope] = button
            scopes.addWidget(button)
        layout.addWidget(self.scope_row)
        layout.addWidget(_Line())

        self.text_edit = RunEdit()
        self.text_edit.setAccessibleName(_tr("Label"))
        self.text_edit.finished.connect(self._on_text_finished)
        self.text_edit.edited.connect(self._on_text_edited)
        self.bold_button = self._format_button("bold", _tr("Bold"), self._toggle_bold)
        self.italic_button = self._format_button("italic", _tr("Italic"), self._toggle_italic)
        self.raised_button = self._format_button(
            "raised",
            _tr("Raise the marked letters"),
            lambda: self._toggle_script(Script.SUPER),
            checkable=False,
        )
        self.lowered_button = self._format_button(
            "lowered",
            _tr("Lower the marked letters"),
            lambda: self._toggle_script(Script.SUB),
            checkable=False,
        )
        self.symbol_button = QToolButton()
        self.symbol_button.setIcon(icon("symbol"))
        self.symbol_button.setIconSize(TOOL_ICON_SIZE)
        self.symbol_button.setAutoRaise(True)
        self.symbol_button.setToolTip(_tr("Insert a symbol"))
        self.symbol_button.setAccessibleName(_tr("Insert a symbol"))
        self.symbol_button.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.symbol_button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self.symbol_button.setMenu(self._symbol_menu())
        self.size_spin = QDoubleSpinBox()
        self.size_spin.setRange(0, MAX_POINTS)
        self.size_spin.setDecimals(1)
        self.size_spin.setSingleStep(0.5)
        self.size_spin.setSuffix(_tr(" pt"))
        self.size_spin.setKeyboardTracking(False)
        self.size_spin.valueChanged.connect(
            lambda value: self._style(
                _tr("Text size"), merge="size", text_size=self._text_units(value)
            )
        )
        self.text_row = QWidget()
        text_layout = QVBoxLayout(self.text_row)
        text_layout.setContentsMargins(0, 0, 0, 0)
        text_layout.setSpacing(4)
        text_layout.addWidget(self.text_edit)
        tools = QHBoxLayout()
        tools.setSpacing(0)
        for button in (
            self.bold_button,
            self.italic_button,
            self.raised_button,
            self.lowered_button,
            self.symbol_button,
        ):
            tools.addWidget(button)
        tools.addStretch(1)
        tools.addWidget(self.size_spin)
        text_layout.addLayout(tools)
        layout.addWidget(self.text_row)

        self.text_color_button = ColorButton(self.recent, _tr("Automatic"))
        self.text_color_button.picked.connect(
            lambda name: self._style(_tr("Text color"), text_color=name or None)
        )
        self.text_color_row = _Row(_tr("Text color"), self.text_color_button)
        layout.addWidget(self.text_color_row)
        self.contrast_label = QLabel()
        self.contrast_label.setWordWrap(True)
        self.contrast_button = QPushButton()
        self.contrast_button.clicked.connect(self._fix_contrast)
        self.contrast_row = QWidget()
        contrast = QVBoxLayout(self.contrast_row)
        contrast.setContentsMargins(0, 0, 0, 0)
        contrast.addWidget(self.contrast_label)
        contrast.addWidget(self.contrast_button, alignment=Qt.AlignmentFlag.AlignLeft)
        layout.addWidget(self.contrast_row)

        self.fill_label = QLabel(_tr("Color"))
        self.fill_grid = SwatchGrid(self.recent)
        self.fill_grid.picked.connect(lambda name: self._pick_main_color(name))
        self.more_button = QPushButton(_tr("More Colors..."))
        self.more_button.clicked.connect(self._choose_main_color)
        self.no_fill_button = QPushButton(_tr("No Fill"))
        self.no_fill_button.clicked.connect(lambda: self._style(_tr("Color"), fill=None))
        self.fill_row = QWidget()
        fill = QVBoxLayout(self.fill_row)
        fill.setContentsMargins(0, 0, 0, 0)
        fill.setSpacing(4)
        fill.addWidget(self.fill_label)
        fill.addWidget(self.fill_grid)
        more = QHBoxLayout()
        more.addWidget(self.more_button)
        more.addWidget(self.no_fill_button)
        more.addStretch(1)
        fill.addLayout(more)
        layout.addWidget(self.fill_row)

        self.line_button = ColorButton(self.recent, _tr("Automatic"))
        self.line_button.picked.connect(
            lambda name: self._style(_tr("Line color"), line=name or None)
        )
        self.width_spin = QDoubleSpinBox()
        self.width_spin.setRange(0, MAX_LINE_WIDTH)
        self.width_spin.setSingleStep(0.5)
        self.width_spin.setDecimals(1)
        self.width_spin.setSuffix(_tr(" pt"))
        self.width_spin.setKeyboardTracking(False)
        self.width_spin.valueChanged.connect(
            lambda value: self._style(
                _tr("Line width"), merge="width", line_width=round(value / self._unit(), 3)
            )
        )
        self.dash_combo = QComboBox()
        for dash, text in (
            (Dash.SOLID, _tr("Solid")),
            (Dash.DASHED, _tr("Dashed")),
            (Dash.DOTTED, _tr("Dotted")),
        ):
            self.dash_combo.addItem(text, dash)
        self.dash_combo.setAccessibleName(_tr("Kind of line"))
        self.dash_combo.activated.connect(
            lambda _index: self._style(_tr("Line"), dash=self.dash_combo.currentData())
        )
        self.line_row = _Row(_tr("Outline"), self.line_button, self.width_spin)
        self.dash_row = _Row("", self.dash_combo)
        self.leader_button = ColorButton(self.recent, _tr("Automatic"))
        self.leader_button.picked.connect(
            lambda name: self._style(_tr("Leader color"), leader=name or None)
        )
        self.leader_row = _Row(_tr("Line to label"), self.leader_button)
        # Outline and leader of a feature are seldom changed; of a line they are the thing.
        self.lines_button = _expander(_tr("Lines"))
        self.lines_button.toggled.connect(lambda _shown: self._place_lines())
        self.lines_button.toggled.connect(lambda _shown: self._fit_width())
        self.lines_box = _folded(self.line_row, self.dash_row, self.leader_row)
        layout.addWidget(self.lines_button)
        layout.addWidget(self.lines_box)

        self.head_box = self._note_box(_tr("Arrow head"), "head")
        self.ellipse_box = self._note_box(_tr("Round"), "ellipse")
        self.behind_box = self._note_box(_tr("Behind the map"), "behind")
        for box in (self.head_box, self.ellipse_box, self.behind_box):
            layout.addWidget(box)

        self.align_button = QPushButton(_tr("Align"))
        align = QMenu(self.align_button)
        for text, how in (
            (_tr("Align Left"), Align.LEFT),
            (_tr("Align Center"), Align.CENTER),
            (_tr("Align Right"), Align.RIGHT),
            (_tr("Same Height"), Align.MIDDLE),
        ):
            align.addAction(text, lambda how=how: self._session.align(how))
        align.addSeparator()
        self.distribute_action = align.addAction(
            _tr("Distribute"), lambda: self._session.distribute()
        )
        self.align_button.setMenu(align)
        layout.addWidget(self.align_button, alignment=Qt.AlignmentFlag.AlignLeft)
        layout.addWidget(_Line())

        buttons = QHBoxLayout()
        self.hide_button = QPushButton(_tr("Hide"))
        self.hide_button.clicked.connect(lambda: self._session.hide_selected())
        self.hide_label_button = QPushButton(_tr("Hide Label"))
        self.hide_label_button.clicked.connect(self._toggle_label)
        self.reset_button = QPushButton(_tr("Reset"))
        self.reset_button.setToolTip(_tr("Take back every change to what is selected"))
        self.reset_button.clicked.connect(lambda: self._session.reset_selected())
        for button in (self.hide_button, self.hide_label_button, self.reset_button):
            buttons.addWidget(button)
        buttons.addStretch(1)
        layout.addLayout(buttons)
        self.keep_button = QPushButton()
        self.keep_button.clicked.connect(lambda: self._session.keep_only_selected())
        layout.addWidget(self.keep_button, alignment=Qt.AlignmentFlag.AlignLeft)
        layout.addStretch(1)
        return page

    def _format_button(
        self, name: str, text: str, slot: Callable[[], None], *, checkable: bool = True
    ) -> QToolButton:
        button = QToolButton()
        button.setIcon(icon(name))
        button.setIconSize(TOOL_ICON_SIZE)
        button.setAutoRaise(True)
        button.setCheckable(checkable)
        button.setToolTip(text)
        button.setAccessibleName(text)
        # The letters marked in the text must stay marked.
        button.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        button.clicked.connect(lambda _checked: slot())
        return button

    def _symbol_menu(self) -> QMenu:
        menu = QMenu(self)
        grid = QWidget()
        layout = QGridLayout(grid)
        layout.setContentsMargins(6, 6, 6, 6)
        layout.setSpacing(0)
        for position, symbol in enumerate(SYMBOLS):
            button = QToolButton()
            button.setText(symbol)
            button.setAutoRaise(True)
            button.setFixedSize(28, 28)
            button.clicked.connect(lambda _checked, symbol=symbol: self._insert(menu, symbol))
            layout.addWidget(button, position // 8, position % 8)
        holder = QWidgetAction(menu)
        holder.setDefaultWidget(grid)
        menu.addAction(holder)
        return menu

    def _note_box(self, text: str, name: str) -> QCheckBox:
        box = QCheckBox(text)
        box.clicked.connect(lambda checked: self._session.set_notes(**{name: checked}))
        return box

    # ------------------------------------------------------- page of the picture

    def _build_picture_page(self) -> QWidget:
        page = QWidget()
        layout = QVBoxLayout(page)
        layout.setContentsMargins(14, 10, 14, 10)
        layout.setSpacing(6)

        self.purpose_combo = QComboBox()
        for purpose in Purpose:
            self.purpose_combo.addItem(purpose_label(purpose), purpose)
        # Named, never chosen: a size of one's own comes from the fields further down.
        self.purpose_combo.addItem(_tr("Custom size"), None)
        self.purpose_combo.model().item(len(Purpose)).setEnabled(False)
        self.purpose_combo.activated.connect(self._on_purpose)
        layout.addWidget(_Row(_tr("Made for"), self.purpose_combo))
        self.background_combo = QComboBox()
        self.background_combo.addItem(_tr("White"), WHITE)
        self.background_combo.addItem(_tr("Transparent"), TRANSPARENT)
        self.background_combo.addItem(_tr("Color..."), "")
        self.background_combo.activated.connect(self._on_background)
        layout.addWidget(_Row(_tr("Background"), self.background_combo))
        layout.addWidget(_Line())

        layout.addWidget(_heading(_tr("Show")))
        self._role_boxes: dict[MapRole, QCheckBox] = {}
        self.roles_layout = QVBoxLayout()
        self.roles_layout.setSpacing(2)
        layout.addLayout(self.roles_layout)
        self.cuts_combo = QComboBox()
        for text, cuts in (
            (_tr("All shown on the map"), 0),
            (_tr("Unique cutters"), 1),
            (_tr("1-2 cuts"), 2),
            (_tr("1-3 cuts"), 3),
        ):
            self.cuts_combo.addItem(text, cuts)
        self.cuts_combo.activated.connect(
            lambda _index: self._session.set_max_cuts(self.cuts_combo.currentData() or None)
        )
        self.cuts_row = _Row(_tr("Enzymes"), self.cuts_combo)
        layout.addWidget(self.cuts_row)
        self.hidden_button = QToolButton()
        self.hidden_button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self.hidden_menu = QMenu(self.hidden_button)
        self.hidden_menu.aboutToShow.connect(self._fill_hidden_menu)
        self.hidden_button.setMenu(self.hidden_menu)
        self.hidden_label = QLabel()
        self.hidden_button.setText(_tr("Show"))
        self.hidden_row = _Row("", self.hidden_button)
        layout.addWidget(self.hidden_row)
        self.missing_label = secondary(QLabel())
        self.missing_label.setWordWrap(True)
        layout.addWidget(self.missing_label)
        layout.addWidget(_Line())

        # What is seldom changed comes last, folded away.
        self.details_button = _expander(_tr("Size, font and layout"))
        self.paper_width_spin = self._length_spin("width")
        self.paper_height_spin = self._length_spin("height")
        self.font_combo = QFontComboBox()
        self.font_combo.setMinimumContentsLength(10)
        self.font_combo.setSizeAdjustPolicy(
            QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon
        )
        self.font_combo.activated.connect(
            lambda _index: self._canvas(font_family=self.font_combo.currentFont().family())
        )
        self.font_size_spin = QDoubleSpinBox()
        self.font_size_spin.setRange(MIN_POINTS, MAX_POINTS)
        self.font_size_spin.setDecimals(1)
        self.font_size_spin.setSingleStep(0.5)
        self.font_size_spin.setSuffix(_tr(" pt"))
        self.font_size_spin.setKeyboardTracking(False)
        self.font_size_spin.valueChanged.connect(
            lambda value: self._canvas(merge="font", font_size=value)
        )
        self.resolution_combo = QComboBox()
        for dpi in _RESOLUTIONS:
            self.resolution_combo.addItem(_tr("{0} dpi").format(dpi), dpi)
        self.resolution_combo.activated.connect(
            lambda _index: self._canvas(dpi=self.resolution_combo.currentData())
        )
        self.pixels_label = secondary(QLabel())
        self.pixels_label.setWordWrap(True)
        self.tidy_box = QCheckBox(_tr("Rearrange when something is hidden"))
        self.tidy_box.setToolTip(
            _tr("What is shown takes the room of what is hidden. Labels you moved stay put.")
        )
        self.tidy_box.clicked.connect(lambda checked: self._session.set_tidy(checked))
        self.details = _folded(
            _Row(_tr("Width"), self.paper_width_spin),
            _Row(_tr("Height"), self.paper_height_spin),
            _Row(_tr("Font"), self.font_combo),
            _Row(_tr("Text size"), self.font_size_spin),
            _Row(_tr("PNG"), self.resolution_combo),
            self.pixels_label,
            self.tidy_box,
        )
        self.details.hide()
        self.details_button.toggled.connect(self.details.setVisible)
        self.details_button.toggled.connect(lambda _shown: self._fit_width())
        layout.addWidget(self.details_button)
        layout.addWidget(self.details)
        layout.addStretch(1)
        return page

    def _on_purpose(self, _index: int) -> None:
        purpose = self.purpose_combo.currentData()
        if purpose is not None and self._session is not None:
            self._session.set_purpose(purpose)

    def _length_spin(self, name: str) -> QDoubleSpinBox:
        spin = QDoubleSpinBox()
        spin.setRange(MIN_MM, MAX_MM)
        spin.setDecimals(1)
        spin.setSuffix(_tr(" mm"))
        spin.setKeyboardTracking(False)
        spin.valueChanged.connect(lambda value: self._set_length(name, value))
        return spin

    def _set_length(self, name: str, value: float) -> None:
        if self._loading or self._session is None:
            return
        # Both at once: a picture has no width without a height.
        canvas = self._session.canvas()
        lengths = {"width": canvas.width, "height": canvas.height}
        lengths[name] = value * POINTS_PER_MM
        self._session.set_canvas(merge=name, **lengths)

    # ------------------------------------------------------------------ showing

    def refresh(self) -> None:
        """Show the selection, or the picture if nothing is selected."""
        session = self._session
        self.setEnabled(session is not None)
        if session is None:
            return
        self._loading = True
        try:
            if session.selection:
                self.pages.setCurrentWidget(self.selection_page)
                self._show_selection(session)
            else:
                self.pages.setCurrentWidget(self.picture_page)
                self._show_picture(session)
        finally:
            self._loading = False
        # The page that is not shown must not make the panel scroll.
        for page in (self.selection_page, self.picture_page):
            current = page is self.pages.currentWidget()
            policy = QSizePolicy.Policy.Preferred if current else QSizePolicy.Policy.Ignored
            page.setSizePolicy(QSizePolicy.Policy.Preferred, policy)
        self._fit_width()

    def _fit_width(self) -> None:
        """As wide as the controls need in the font and style at hand, with room for the
        scroll bar, never narrower again. The pages are as wide as the widest of them."""
        room = self.verticalScrollBar().sizeHint().width() + 2 * self.frameWidth() + 2
        self.pages.currentWidget().layout().activate()
        needed = self.pages.minimumSizeHint().width() + room
        self.setMinimumWidth(max(self.minimumWidth(), needed))
        self.pages.adjustSize()

    def _show_selection(self, session: MapEditSession) -> None:
        look = session.look()
        notes = [note for g in session.selection if (note := session.edits.note(g)) is not None]
        self.title_label.setText(session.title())
        scopes = session.scopes()
        for scope, button in self._scope_buttons.items():
            button.setVisible(scope in scopes)
            if scope in scopes:
                button.setText(session.scope_label(scope))
            button.setChecked(scope is session.scope)
        self.scope_row.setVisible(len(scopes) > 1)

        single = session.selection[0] if len(session.selection) == 1 else ""
        one_text = session.scope is Scope.ONE and single and "text" in look.has
        self.text_row.setVisible("text" in look.has)
        self.text_edit.setVisible(bool(one_text))
        for button in (self.raised_button, self.lowered_button, self.symbol_button):
            button.setVisible(bool(one_text))
        if one_text:
            runs = session.runs(single) or plain_runs("")
            if single != self._text_group or self.text_edit.runs() != runs:
                self.text_edit.set_runs(runs)
            self._text_group = single
        else:
            self._text_group = ""
        self.bold_button.setChecked(bool(look.bold))
        self.italic_button.setChecked(bool(look.italic))
        unit = self._unit()
        self._set_spin(self.size_spin, None if look.text_size is None else look.text_size * unit)
        self.text_color_row.setVisible("text_color" in look.has)
        self.text_color_button.set_color(look.text_color, mixed="text_color" in look.mixed)
        problem = session.contrast_problem()
        self.contrast_row.setVisible(problem is not None)
        if problem is not None:
            ratio, ink = problem
            text = _tr("Hard to read: the contrast is {0}:1, 4.5:1 is the least.")
            self.contrast_label.setText(text.format(self.locale().toString(ratio, "f", 1)))
            self.contrast_button.setText(
                _tr("Use White Text") if ink == WHITE else _tr("Use Dark Text")
            )

        main = self._main_color()
        self.fill_row.setVisible(main is not None)
        if main is not None:
            self.fill_grid.set_current(look.values.get(main))
        frame = any(note.kind is NoteKind.FRAME for note in notes)
        self.no_fill_button.setVisible(frame)
        self.fill_label.setText(_tr("Fill") if frame else _tr("Color"))
        self.line_row.setVisible("line" in look.has and main != "line")
        self.line_row.label.setText(_tr("Line") if frame else _tr("Outline"))
        self.line_button.set_color(look.line, mixed="line" in look.mixed)
        # A line that is the thing itself still has a width.
        if main == "line":
            self.line_row.setVisible(True)
            self.line_row.label.setText(_tr("Line"))
        self.line_button.setVisible(main != "line")
        width = look.line_width
        self._set_spin(self.width_spin, None if width is None else width * unit)
        self.dash_row.setVisible("dash" in look.has)
        index = self.dash_combo.findData(look.dash) if look.dash is not None else -1
        self.dash_combo.setCurrentIndex(index)
        self.leader_row.setVisible("leader" in look.has)
        self.leader_button.set_color(look.leader, mixed="leader" in look.mixed)
        self._fold_lines = main == "fill" and not notes
        self._place_lines()

        for box, name in (
            (self.head_box, "head"),
            (self.ellipse_box, "ellipse"),
            (self.behind_box, "behind"),
        ):
            box.setVisible(name in look.has and len(notes) == len(session.selection))
            box.setChecked(bool(look.values.get(name)))
        texts = len(session.selection) if "text" in look.has else 0
        self.align_button.setVisible(texts > 1 and session.scope is Scope.ONE)
        self.distribute_action.setEnabled(texts > 2)
        only_notes = len(notes) == len(session.selection)
        self.hide_button.setText(_tr("Delete") if only_notes else _tr("Hide"))
        label_hidden = session.labels_hidden()
        roles = {session.source.subject(group).role for group in session.selection}
        self.keep_button.setVisible(session.scope is Scope.ONE and roles == {MapRole.ENZYME.value})
        self.keep_button.setText(
            _tr("Show Only This Enzyme Site")
            if single
            else _tr("Show Only These {0} Enzyme Sites").format(len(session.selection))
        )
        labelled = not only_notes and (label_hidden or {"fill", "text"} <= look.has)
        self.hide_label_button.setVisible(labelled)
        self.hide_label_button.setText(
            _tr("Hide Label") if "text" in look.has else _tr("Show Label")
        )

    def _place_lines(self) -> None:
        """Lines of a feature fold away behind their switch; those of anything else
        show as they are."""
        rows = (self.line_row, self.dash_row, self.leader_row)
        some = any(not row.isHidden() for row in rows)
        fold = self._fold_lines
        self.lines_button.setVisible(fold and some)
        self.lines_box.setVisible(some and (self.lines_button.isChecked() or not fold))
        self.lines_box.layout().setContentsMargins(12 if fold else 0, 0, 0, 0)

    def _main_color(self) -> str | None:
        """Which property the big palette is for: the fill, else the line, else the text."""
        look = self._session.look()
        for name in ("fill", "line"):
            if name in look.has:
                return name
        return None

    def _unit(self) -> float:
        """How many points a unit of the drawing is; sizes are shown in points."""
        return self._session.edits.canvas.unit if self._session is not None else 1.0

    def _text_units(self, points: float) -> int:
        return min(MAX_TEXT, max(MIN_TEXT, round(points / self._unit())))

    @staticmethod
    def _set_spin(spin: QDoubleSpinBox, value: float | None) -> None:
        """Show a value; nothing where the selection has several."""
        spin.setSpecialValueText("" if value is not None else " ")
        spin.setValue(spin.minimum() if value is None else value)

    def _show_picture(self, session: MapEditSession) -> None:
        purpose = session.purpose()
        self.purpose_combo.setCurrentIndex(
            len(Purpose) if purpose is None else self.purpose_combo.findData(purpose)
        )
        canvas = session.canvas()
        self.paper_width_spin.setValue(canvas.width / POINTS_PER_MM)
        self.paper_height_spin.setValue(canvas.height / POINTS_PER_MM)
        # A font of the system is in no list of fonts.
        index = self.font_combo.findText(canvas.font_family)
        self.font_combo.setCurrentIndex(index)
        if index < 0:
            self.font_combo.setEditText(canvas.font_family)
        self.font_combo.lineEdit().setCursorPosition(0)
        self.font_size_spin.setValue(canvas.font_size)
        index = self.resolution_combo.findData(canvas.dpi)
        self.resolution_combo.setCurrentIndex(index)
        width = int(canvas.width * canvas.dpi / 72)
        height = int(canvas.height * canvas.dpi / 72)
        locale = self.locale()
        text = _tr("{0} by {1} pixels").format(locale.toString(width), locale.toString(height))
        if width * height > MAX_PIXELS:
            text = _tr("{0}: too large for a PNG").format(text)
        self.pixels_label.setText(text)
        self.background_combo.setCurrentIndex({WHITE: 0, TRANSPARENT: 1}.get(canvas.background, 2))

        roles = session.roles()
        for role in list(self._role_boxes):
            if role not in roles:
                box = self._role_boxes.pop(role)
                self.roles_layout.removeWidget(box)
                box.deleteLater()
        for position, role in enumerate(roles):
            box = self._role_boxes.get(role)
            if box is None:
                box = QCheckBox(role_label(role.value))
                box.clicked.connect(
                    lambda checked, role=role: self._session.set_shown(role, checked)
                )
                self._role_boxes[role] = box
            self.roles_layout.insertWidget(position, box)
            box.setChecked(session.is_shown(role))
        enzymes = MapRole.ENZYME in roles
        self.cuts_row.setVisible(enzymes and session.is_shown(MapRole.ENZYME))
        cuts = session.edits.max_cuts or 0
        self.cuts_combo.setCurrentIndex(self.cuts_combo.findData(cuts))
        self.tidy_box.setChecked(session.edits.tidy)
        hidden = session.hidden()
        self.hidden_row.setVisible(bool(hidden))
        self.hidden_row.label.setText(_tr("Hidden: {0}").format(len(hidden)))
        missing = session.missing()
        self.missing_label.setVisible(bool(missing))
        shown = ", ".join(missing[:6]) + (", ..." if len(missing) > 6 else "")
        self.missing_label.setText(
            _tr("Changes to things this map does not have are left out: {0}").format(shown)
        )

    def role_box(self, role: MapRole) -> QCheckBox:
        return self._role_boxes[role]

    def scope_button(self, scope: Scope) -> QRadioButton:
        return self._scope_buttons[scope]

    # ----------------------------------------------------------------- changing

    def _style(self, description: str, *, merge: str = "", **properties) -> None:
        if not self._loading and self._session is not None:
            self._session.set_style(description, merge=merge, **properties)

    def _canvas(self, *, merge: str = "", **properties) -> None:
        if not self._loading and self._session is not None:
            self._session.set_canvas(merge=merge, **properties)

    def _set_scope(self, scope: Scope) -> None:
        self._session.set_scope(scope)

    def _pick_main_color(self, name: str) -> None:
        main = self._main_color()
        if main is not None:
            self._style(_tr("Color"), **{main: name})

    def _choose_main_color(self) -> None:
        main = self._main_color()
        if main is None:
            return
        frame = not self.no_fill_button.isHidden()
        name = choose_color(self, self._session.look().values.get(main), alpha=frame)
        if name:
            self.recent.add(name)
            self._style(_tr("Color"), **{main: name})

    def _fix_contrast(self) -> None:
        problem = self._session.contrast_problem()
        if problem is not None:
            self._style(_tr("Text color"), text_color=problem[1])

    def _toggle_bold(self) -> None:
        if self.text_edit.has_selected_text:
            self.text_edit.toggle_bold()
        else:
            self._style(_tr("Bold"), bold=not self._session.look().bold)
        self.refresh()

    def _toggle_italic(self) -> None:
        if self.text_edit.has_selected_text:
            self.text_edit.toggle_italic()
        else:
            self._style(_tr("Italic"), italic=not self._session.look().italic)
        self.refresh()

    def _toggle_script(self, script: Script) -> None:
        if not self.text_edit.has_selected_text:
            self.text_edit.selectAll()
        self.text_edit.toggle_script(script)

    def _insert(self, menu: QMenu, symbol: str) -> None:
        menu.close()
        self.text_edit.insert_symbol(symbol)
        self.text_edit.setFocus()

    def _on_text_edited(self) -> None:
        self._take_text(merge=True)

    def _on_text_finished(self, keep: bool) -> None:
        if not keep and self._text_group:
            self.text_edit.set_runs(self._session.runs(self._text_group) or ())

    def _take_text(self, *, merge: bool) -> None:
        if self._loading or not self._text_group or self._session is None:
            return
        runs = self.text_edit.runs()
        if any(run.text.strip() for run in runs):
            key = f"text {self._text_group}" if merge else ""
            self._session.set_text(self._text_group, runs, merge=key)

    def _toggle_label(self) -> None:
        look = self._session.look()
        self._session.hide_labels("text" in look.has)

    def _on_background(self, index: int) -> None:
        value = self.background_combo.itemData(index)
        if not value:
            now = self._session.edits.canvas.background
            value = choose_color(self, now if now.startswith("#") else WHITE)
        if value:
            self._canvas(background=value)
        self.refresh()

    def _fill_hidden_menu(self) -> None:
        self.hidden_menu.clear()
        hidden = self._session.hidden()
        for subject in hidden[:40]:
            self.hidden_menu.addAction(
                subject.name.replace("&", "&&"),
                lambda group=subject.group: self._session.show(group),
            )
        if len(hidden) > 1:
            self.hidden_menu.addSeparator()
            self.hidden_menu.addAction(_tr("Show All"), self._session.show_all)
