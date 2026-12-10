"""The fonts Klados brings along (SIL Open Font License, licence texts beside them) and the
font of the controls."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtGui import QFontDatabase
from PySide6.QtWidgets import QApplication, QWidget

FONT_DIR = Path(__file__).with_name("fonts")
#: Figures: maps, legends, panel letters.
FIGURE_FAMILY = "Hanken Grotesk"
#: Bases and other monospaced text.
BASES_FAMILY = "Red Hat Mono"
#: Controls, where Windows has them; Segoe UI Variable is missing on Windows 10.
UI_FAMILIES = ("Segoe UI Variable Text", "Segoe UI")


def load_fonts(folder: Path = FONT_DIR) -> list[str]:
    """Register every ``*.ttf`` of ``folder`` and return the families they bring."""
    families: list[str] = []
    for path in sorted(folder.glob("*.ttf")):
        font_id = QFontDatabase.addApplicationFont(str(path))
        if font_id != -1:
            families += QFontDatabase.applicationFontFamilies(font_id)
    return families


def apply_ui_font(app: QApplication) -> None:
    """Set the first of :data:`UI_FAMILIES` that is installed; the size stays the system's."""
    names = set(QFontDatabase.families())
    for family in UI_FAMILIES:
        if family in names:
            font = app.font()
            font.setFamily(family)
            app.setFont(font)
            return


def keep_system_font(view: QWidget) -> None:
    """Keep the system's font on a view that draws a figure (map, sequence, gel): its
    layout and its exports are made for that font; :func:`apply_ui_font` is for controls."""
    view.setFont(QFontDatabase.systemFont(QFontDatabase.SystemFont.GeneralFont))
