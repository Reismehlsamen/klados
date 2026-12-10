"""Fusion in the colours of :mod:`gui.tokens`, on every system, light or dark."""

from __future__ import annotations

from PySide6.QtCore import QObject, QRect, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QFont, QPainter, QPalette
from PySide6.QtWidgets import (
    QApplication,
    QProxyStyle,
    QStyle,
    QStyleOption,
    QStyleOptionTab,
    QStyleOptionToolButton,
    QWidget,
)

from gui.spacing import SPACE_M, SPACE_XS
from gui.tokens import Tokens, tokens

_FOLLOWS = "kladosThemeFollowsSystem"
_CONNECTED = "kladosThemeConnected"
#: Set on a tab bar of the graphite frame whose chosen tab lies on the ground of the
#: document below it (the file tabs), so that tab and document read as one surface.
JOINS_DOCUMENT = "kladosTabJoinsDocument"
#: Set by gui/table_style.py on a list table and its header: the room left and right of
#: the text of each cell, in pixels.
CELL_PADDING = "kladosCellPadding"


class _Signals(QObject):
    #: The application palette was set anew. Qt tells only top-level windows; widgets with
    #: a palette of their own (the graphite frame) listen here.
    changed = Signal()


signals = _Signals()


def build_palette(t: Tokens) -> QPalette:
    # Built from button and window colour so that Fusion derives its bevel shades.
    palette = QPalette(QColor(t.panel), QColor(t.ground))
    role = QPalette.ColorRole
    for name, colour in (
        (role.Window, t.ground),
        (role.WindowText, t.text),
        (role.Base, t.panel),
        (role.AlternateBase, t.hover),
        (role.Text, t.text),
        (role.Button, t.panel),
        (role.ButtonText, t.text),
        (role.Highlight, t.accent),
        (role.HighlightedText, "#FFFFFF"),
        (role.PlaceholderText, t.text_3),
        (role.Link, t.accent_ink),
        (role.ToolTipBase, t.shell),
        (role.ToolTipText, t.shell_text),
        (role.Mid, t.line_2),
    ):
        palette.setColor(name, QColor(colour))
    for name in (role.Text, role.WindowText, role.ButtonText):
        palette.setColor(QPalette.ColorGroup.Disabled, name, QColor(t.text_3))
    return palette


def shell_palette(t: Tokens) -> QPalette:
    """The graphite frame around the work (tab row, left rail), the same in both modes
    but for its own steps."""
    palette = QPalette(build_palette(t))
    role = QPalette.ColorRole
    for name, colour in (
        (role.Window, t.shell),
        (role.WindowText, t.shell_text),
        (role.Button, t.shell_hover),
        (role.ButtonText, t.shell_text),
        (role.Base, t.shell_field),
        (role.AlternateBase, t.shell_hover),
        (role.Text, t.shell_text),
        (role.PlaceholderText, t.shell_text_2),
        (role.Mid, t.shell_line),
    ):
        palette.setColor(name, QColor(colour))
    for name in (role.Text, role.WindowText, role.ButtonText):
        palette.setColor(QPalette.ColorGroup.Disabled, name, QColor(t.shell_text_2))
    return palette


class _ShellPalette(QObject):
    """Keeps its parent widget graphite; a child object, so that the connection ends with
    the widget."""

    def __init__(self, widget: QWidget) -> None:
        super().__init__(widget)
        self._widget = widget
        widget.setAutoFillBackground(True)
        self.apply()
        signals.changed.connect(self.apply)

    def apply(self) -> None:
        self._widget.setPalette(shell_palette(current_tokens(QApplication.palette())))


def paint_as_shell(widget: QWidget) -> None:
    """Give a widget the graphite palette, now and whenever light or dark changes."""
    _ShellPalette(widget)


def palette_is_dark(palette: QPalette) -> bool:
    """Whether a palette is a dark one, judged by its text background."""
    return palette.color(QPalette.ColorRole.Base).lightness() < 128


def current_tokens(palette: QPalette) -> Tokens:
    """The tokens a palette was built from, light or dark."""
    return tokens(palette_is_dark(palette))


def apply_theme(app: QApplication, dark: bool | None = None) -> None:
    """Fusion with the palette of the tokens; ``None`` follows the system's colour scheme,
    also when it changes while the program runs."""
    app.setProperty(_FOLLOWS, dark is None)
    if dark is None and not app.property(_CONNECTED):
        app.setProperty(_CONNECTED, True)
        app.styleHints().colorSchemeChanged.connect(lambda scheme: _follow(app, scheme))
    app.setStyle(_TokenStyle("Fusion"))
    if dark is None:
        dark = app.styleHints().colorScheme() == Qt.ColorScheme.Dark
    app.setPalette(build_palette(tokens(dark)))
    signals.changed.emit()


def _follow(app: QApplication, scheme: Qt.ColorScheme) -> None:
    if app.property(_FOLLOWS):
        app.setPalette(build_palette(tokens(scheme == Qt.ColorScheme.Dark)))
        signals.changed.emit()


_PE = QStyle.PrimitiveElement
_CC = QStyle.ComplexControl
_OUTLINED_PRIMITIVES = frozenset(
    {
        _PE.PE_FrameLineEdit,
        _PE.PE_IndicatorCheckBox,
        _PE.PE_IndicatorRadioButton,
        _PE.PE_PanelButtonCommand,
    }
)
_OUTLINED_CONTROLS = frozenset({_CC.CC_ComboBox, _CC.CC_SpinBox})
_SLIDER = QStyle.SubControl.SC_ScrollBarSlider
_CE = QStyle.ControlElement
_HAS_MENU = QStyleOptionToolButton.ToolButtonFeature.HasMenu
_SPLIT_MENU = QStyleOptionToolButton.ToolButtonFeature.MenuButtonPopup
#: The room right of a tool button's label for the arrow of its menu.
_MENU_ARROW = SPACE_M
_TAB_RADIUS = SPACE_XS
_PADDED = frozenset({QStyle.PixelMetric.PM_FocusFrameHMargin, QStyle.PixelMetric.PM_HeaderMargin})


def _arrow_beside(option: QStyleOption) -> bool:
    """A tool button whose whole face opens a menu; Fusion would put the arrow in its
    lower corner, under the text's baseline."""
    return (
        isinstance(option, QStyleOptionToolButton)
        and bool(option.features & _HAS_MENU)
        and not option.features & _SPLIT_MENU
    )


class _TokenStyle(QProxyStyle):
    """Fusion, with the outlines of controls, focus rings and scroll bar handles in token
    colours.

    Fusion takes a control's outline from the window colour (140 % darker) and its focus
    ring from the highlight (125 % darker); on these palettes both stay below the 3:1 WCAG
    2.1 asks of a control's boundary. For the controls that draw them, the style hands
    Fusion a palette from which it derives the token colours instead. A scroll bar's handle
    and groove both come from the button colour, about 1.2:1 apart whatever it is, so the
    handle is painted here.

    Fusion lightens a check box's edge whenever the system is dark, so a light window on a
    dark system lost it; the edge is painted here in the outline of a field. A tool button
    that opens a menu gets its arrow beside the label, centred in height.
    """

    #: While a menu tool button draws its label: the room kept free for the arrow.
    _arrow_room = 0

    def drawPrimitive(self, element, option, painter, widget=None) -> None:
        if element == _PE.PE_PanelStatusBar:
            # A surface of its own under the ground of the window, a line above it.
            t = current_tokens(option.palette)
            painter.fillRect(option.rect, QColor(t.panel))
            painter.fillRect(
                option.rect.adjusted(0, 0, 0, 1 - option.rect.height()), QColor(t.line_2)
            )
            return
        if element in _OUTLINED_PRIMITIVES:
            option = _outlined(option)
        super().drawPrimitive(element, option, painter, widget)
        focused = QStyle.StateFlag.State_HasFocus | QStyle.StateFlag.State_KeyboardFocusChange
        if element == _PE.PE_IndicatorCheckBox and option.state & focused != focused:
            painter.save()
            painter.setRenderHint(QPainter.RenderHint.Antialiasing)
            painter.setPen(QColor(current_tokens(option.palette).control_line))
            painter.setBrush(Qt.BrushStyle.NoBrush)
            painter.drawRect(QRectF(option.rect).adjusted(0.5, 0.5, -0.5, -0.5))
            painter.restore()

    def pixelMetric(self, metric, option=None, widget=None) -> int:
        if metric in _PADDED and widget is not None:
            padding = widget.property(CELL_PADDING)
            if padding is not None:
                # Qt adds a pixel to the margin of a cell's text, not to a header's.
                return padding - (metric == QStyle.PixelMetric.PM_FocusFrameHMargin)
        return super().pixelMetric(metric, option, widget)

    def drawControl(self, element, option, painter, widget=None) -> None:
        if element == _CE.CE_HeaderEmptyArea:
            # A header band ends with the last column (and the last row of a matrix).
            painter.fillRect(option.rect, option.palette.base())
            return
        if element == _CE.CE_ToolButtonLabel and self._arrow_room:
            option = QStyleOptionToolButton(option)
            option.rect = option.rect.adjusted(0, 0, -self._arrow_room, 0)
        elif (
            element == _CE.CE_TabBarTab
            and option.state & QStyle.StateFlag.State_Selected
            and widget is not None
            and widget.property(JOINS_DOCUMENT)
        ):
            # A piece of the document's ground, without Fusion's frame, rounded on top.
            option = QStyleOptionTab(option)
            option.palette = QApplication.palette()
            painter.save()
            painter.setRenderHint(QPainter.RenderHint.Antialiasing)
            painter.setClipRect(option.rect)
            painter.setPen(Qt.PenStyle.NoPen)
            painter.setBrush(QColor(current_tokens(option.palette).ground))
            shape = QRectF(option.rect).adjusted(0, 0, 0, _TAB_RADIUS)  # square at the foot
            painter.drawRoundedRect(shape, _TAB_RADIUS, _TAB_RADIUS)
            font = QFont(painter.font())
            font.setWeight(QFont.Weight.DemiBold)
            painter.setFont(font)
            super().drawControl(_CE.CE_TabBarTabLabel, option, painter, widget)
            painter.restore()
            return
        super().drawControl(element, option, painter, widget)

    def sizeFromContents(self, kind, option, size, widget=None):
        size = super().sizeFromContents(kind, option, size, widget)
        if kind == QStyle.ContentsType.CT_ToolButton and _arrow_beside(option):
            size.setWidth(size.width() + _MENU_ARROW)
        return size

    def drawComplexControl(self, control, option, painter, widget=None) -> None:
        if control == _CC.CC_ToolButton and _arrow_beside(option):
            plain = QStyleOptionToolButton(option)
            plain.features &= ~_HAS_MENU
            self._arrow_room = _MENU_ARROW
            try:
                super().drawComplexControl(control, plain, painter, widget)
            finally:
                self._arrow_room = 0
            arrow = QStyleOptionToolButton(option)
            right = option.rect.right() - SPACE_XS
            arrow.rect = QRect(
                right - _MENU_ARROW + 1, option.rect.top(), _MENU_ARROW, option.rect.height()
            )
            super().drawPrimitive(_PE.PE_IndicatorArrowDown, arrow, painter, widget)
            return
        if control in _OUTLINED_CONTROLS:
            option = _outlined(option)
        if control != _CC.CC_ScrollBar or not option.subControls & _SLIDER:
            super().drawComplexControl(control, option, painter, widget)
            return
        groove = type(option)(option)
        groove.subControls &= ~_SLIDER
        super().drawComplexControl(control, groove, painter, widget)
        t = current_tokens(option.palette)
        hovered = bool(option.activeSubControls & _SLIDER)
        painter.save()
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(QColor(t.text_3 if hovered else t.control_line))
        rect = self.subControlRect(control, option, _SLIDER, widget).adjusted(2, 2, -2, -2)
        painter.drawRoundedRect(rect, 3, 3)
        painter.restore()


def _outlined(option: QStyleOption) -> QStyleOption:
    palette = QPalette(option.palette)
    role = QPalette.ColorRole
    dark = palette_is_dark(palette)
    t = tokens(dark)
    palette.setColor(role.Window, QColor(t.control_line).lighter(140))
    if dark:
        # The focus token is too light on white (2.2:1); there Fusion's ring from the
        # accent stays (7.3:1).
        palette.setColor(role.Highlight, QColor(t.focus).lighter(125))
    copy = type(option)(option)
    copy.palette = palette
    return copy
