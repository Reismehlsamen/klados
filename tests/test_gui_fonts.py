"""The fonts Klados brings along, and the font of the controls."""

from __future__ import annotations

from PySide6.QtGui import QFont, QFontDatabase

from gui import app
from gui.fonts import BASES_FAMILY, FIGURE_FAMILY, apply_ui_font, load_fonts


def test_bundled_fonts_load(qapp):
    assert set(load_fonts()) >= {FIGURE_FAMILY, BASES_FAMILY}
    assert FIGURE_FAMILY in QFontDatabase.families()


def test_missing_font_folder(qapp, tmp_path):
    assert load_fonts(tmp_path) == []


def _installed(monkeypatch, *families: str) -> None:
    monkeypatch.setattr(QFontDatabase, "families", staticmethod(lambda *a: list(families)))


def test_ui_font_falls_back(qapp, monkeypatch):
    before = qapp.font().family()
    _installed(monkeypatch, "Arial")
    apply_ui_font(qapp)
    assert qapp.font().family() == before


def test_ui_font_prefers_segoe_variable(qapp, monkeypatch):
    before = qapp.font()
    _installed(monkeypatch, "Segoe UI", "Segoe UI Variable Text")
    apply_ui_font(qapp)
    try:
        assert qapp.font().family() == "Segoe UI Variable Text"
        assert qapp.font().pointSizeF() == before.pointSizeF()
    finally:
        qapp.setFont(before)


def test_smoke_test_checks_fonts(window, monkeypatch, capsys):
    _installed(monkeypatch)
    assert app._run_smoke_test(window) != 0
    assert FIGURE_FAMILY in capsys.readouterr().err


def test_figures_keep_the_system_font(qapp):
    """The controls may get Segoe UI Variable; map, sequence and gel, and so their
    exports, keep the system font their layouts are made for."""
    from gui.gel_view import GelWidget
    from gui.map_view import MapWidget
    from gui.selection import Selection
    from gui.sequence_view import SequenceView

    before = qapp.font()
    ui_font = QFont(before)
    ui_font.setFamily("Courier New")
    qapp.setFont(ui_font)
    try:
        system = QFontDatabase.systemFont(QFontDatabase.SystemFont.GeneralFont).family()
        for view in (MapWidget(Selection()), SequenceView(Selection()), GelWidget()):
            assert view.font().family() == system, view
    finally:
        qapp.setFont(before)
