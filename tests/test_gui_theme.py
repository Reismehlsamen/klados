"""Fusion coloured from the tokens, following the system's light or dark setting."""

from __future__ import annotations

import pytest
from PySide6.QtCore import Qt
from PySide6.QtGui import QColor, QPalette
from PySide6.QtWidgets import QCheckBox, QComboBox, QLineEdit, QScrollBar, QVBoxLayout, QWidget

from gui.feature_style import Theme, contrast_ratio
from gui.spacing import SPACE_XS
from gui.theme import apply_theme, build_palette
from gui.tokens import DARK, LIGHT, tokens


@pytest.fixture
def themed(qapp):
    palette = qapp.palette()
    scheme = qapp.styleHints().colorScheme()
    yield qapp
    apply_theme(qapp, dark=False)  # stops following the system
    qapp.styleHints().setColorScheme(scheme)
    qapp.setPalette(palette)


def test_palette_carries_the_tokens(qapp):
    p = build_palette(LIGHT)
    assert p.color(QPalette.ColorRole.Window).name() == LIGHT.ground.lower()
    assert p.color(QPalette.ColorRole.Base).name() == LIGHT.panel.lower()
    assert p.color(QPalette.ColorRole.Text).name() == LIGHT.text.lower()
    assert p.color(QPalette.ColorRole.Highlight).name() == LIGHT.accent.lower()
    assert p.color(QPalette.ColorRole.PlaceholderText).name() == LIGHT.text_3.lower()
    disabled = p.color(QPalette.ColorGroup.Disabled, QPalette.ColorRole.Text)
    assert disabled.name() == LIGHT.text_3.lower()


def test_apply_theme_uses_fusion(themed):
    apply_theme(themed, dark=False)
    assert themed.style().baseStyle().name().lower() == "fusion"
    assert not Theme.from_palette(themed.palette()).dark
    apply_theme(themed, dark=True)
    assert Theme.from_palette(themed.palette()).dark


def _switch(app, scheme) -> None:
    """Ask for a colour scheme; the offscreen platform ignores the request, so there the
    signal the system would send is sent by hand."""
    hints = app.styleHints()
    hints.setColorScheme(scheme)
    if hints.colorScheme() != scheme:
        hints.colorSchemeChanged.emit(scheme)
    app.processEvents()


def test_theme_follows_colour_scheme(themed):
    apply_theme(themed)
    _switch(themed, Qt.ColorScheme.Dark)
    assert themed.palette().color(QPalette.ColorRole.Base).name() == DARK.panel.lower()
    _switch(themed, Qt.ColorScheme.Light)
    assert themed.palette().color(QPalette.ColorRole.Base).name() == LIGHT.panel.lower()


def test_a_chosen_theme_ignores_the_system(themed):
    apply_theme(themed)
    apply_theme(themed, dark=False)
    _switch(themed, Qt.ColorScheme.Dark)
    assert not Theme.from_palette(themed.palette()).dark


# Fusion draws outlines from the window colour and focus rings from the highlight, both
# too faint on these palettes; gui/theme.py's style draws them from tokens. WCAG 2.1 asks
# 3:1 of the boundary of a control. Measured on the pixels Qt really paints.


def _panel_with(themed, widget: QWidget) -> QWidget:
    host = QWidget()
    host.setAutoFillBackground(True)
    host.setBackgroundRole(QPalette.ColorRole.Base)
    QVBoxLayout(host).addWidget(widget)
    host.resize(240, 240)
    host.show()
    themed.processEvents()
    return host


def _edge(widget: QWidget, panel: QColor) -> float:
    """The strongest contrast in the leftmost columns, at half height: the outline."""
    image = widget.grab().toImage()
    y = image.height() // 2
    return max(contrast_ratio(QColor(image.pixel(x, y)), panel) for x in range(3))


@pytest.mark.parametrize("dark", [False, True], ids=["light", "dark"])
def test_control_outlines_and_focus_stand_out(themed, dark):
    apply_theme(themed, dark=dark)
    panel = QColor(tokens(dark).panel)
    edit, box, combo = QLineEdit("abc"), QCheckBox("on"), QComboBox()
    combo.addItem("one")
    _hosts = [_panel_with(themed, widget) for widget in (edit, box, combo)]  # keeps them alive
    for widget in (edit, box, combo):
        assert _edge(widget, panel) >= 3.0, widget
    edit.setFocus()
    themed.processEvents()
    assert _edge(edit, panel) >= 3.0


@pytest.mark.parametrize("dark", [False, True], ids=["light", "dark"])
def test_scroll_bar_handle_stands_out(themed, dark):
    apply_theme(themed, dark=dark)
    bar = QScrollBar(Qt.Orientation.Vertical)
    bar.setRange(0, 100)
    bar.setPageStep(20)
    bar.setFixedHeight(200)
    _host = _panel_with(themed, bar)  # keeps it alive
    image = bar.grab().toImage()
    x = image.width() // 2
    groove = QColor(image.pixel(x, image.height() - 30))  # below the handle, at the top
    column = [QColor(image.pixel(x, y)) for y in range(20, 60)]
    assert max(contrast_ratio(colour, groove) for colour in column) >= 3.0


@pytest.mark.parametrize("dark", [False, True], ids=["light", "dark"])
def test_the_chosen_strand_can_be_seen(themed, dark):
    from core.model import Location
    from gui.dialogs import FeatureDialog

    apply_theme(themed, dark=dark)
    dialog = FeatureDialog(120, True, location=Location.simple(10, 40))
    dialog.show()
    themed.processEvents()
    dialog.forward_button.setChecked(True)
    dialog.reverse_button.setChecked(False)
    themed.processEvents()
    t = tokens(dark)
    sheet = QColor(t.panel)  # the page of a dialog, under the header
    # Both framed like a field; the chosen one tinted with the accent.
    assert _edge(dialog.forward_button, sheet) >= 3.0
    assert _edge(dialog.reverse_button, sheet) >= 3.0
    middle = dialog.forward_button.rect().center()
    image = dialog.forward_button.grab().toImage()
    assert QColor(image.pixel(SPACE_XS, middle.y())).name() == t.accent_tint.lower()
    image = dialog.reverse_button.grab().toImage()
    assert QColor(image.pixel(SPACE_XS, middle.y())).name() == t.panel.lower()
    assert dialog.forward_button.height() >= dialog.location_edit.height() - 2  # as tall
    # A click leaves the focus where it was; Enter stays with the dialog's main button.
    for button in (dialog.forward_button, dialog.reverse_button):
        assert button.focusPolicy() == Qt.FocusPolicy.TabFocus and not button.autoDefault()
    dialog.deleteLater()


def test_a_strand_out_of_use_shows_no_choice(themed):
    from core.model import Location, Segment, Strand
    from gui.dialogs import FeatureDialog

    apply_theme(themed, dark=False)
    both = Location((Segment(10, 20, Strand.REVERSE), Segment(30, 40, Strand.FORWARD)))
    dialog = FeatureDialog(120, True, location=both)
    dialog.show()
    themed.processEvents()
    assert not dialog.strand_switch.isEnabled()
    image = dialog.forward_button.grab().toImage()
    middle = dialog.forward_button.rect().center().y()
    assert QColor(image.pixel(SPACE_XS, middle)).name() == LIGHT.panel.lower()
    dialog.deleteLater()


@pytest.mark.parametrize("dark", [False, True], ids=["light", "dark"])
def test_a_check_box_has_the_outline_of_a_field(themed, dark):
    # Fusion lightens the edge when the system is dark, near white on a light window.
    apply_theme(themed, dark=dark)
    box = QCheckBox("off")
    _host = _panel_with(themed, box)  # keeps it alive
    image = box.grab().toImage()
    edge = {QColor(image.pixel(x, image.height() // 2)).name() for x in range(3)}
    assert tokens(dark).control_line.lower() in edge


def test_a_menu_arrow_stands_beside_the_label_in_the_middle(themed):
    from PySide6.QtWidgets import QMenu, QToolButton

    apply_theme(themed, dark=False)
    button = QToolButton()
    button.setText("Fit (75%)")
    plain_width = button.sizeHint().width()
    button.setMenu(QMenu(button))
    button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
    assert button.sizeHint().width() > plain_width  # room for the arrow
    _host = _panel_with(themed, button)
    button.resize(button.sizeHint())
    image = button.grab().toImage()
    panel = QColor(LIGHT.panel)
    rows = [  # inside the button's outline, right of the label
        y
        for y in range(2, image.height() - 2)
        for x in range(image.width() - 16, image.width() - 3)
        if contrast_ratio(QColor(image.pixel(x, y)), panel) >= 3.0
    ]
    assert rows
    assert abs(sum(rows) / len(rows) - image.height() / 2) <= 2
