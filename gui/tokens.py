"""The colours of the window, once for light and once for dark, as ``#RRGGBB`` strings
(the shadow with alpha in front).

Qt-free: :mod:`gui.theme` turns them into a palette, ``feature_style.Theme`` reads its
inks from here. Every text colour holds 4.5:1 on the surfaces it is used on (WCAG 2.1),
checked in ``tests/test_gui_tokens.py`` with ``feature_style.contrast_ratio``.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Tokens:
    shell: str
    shell_hover: str
    shell_line: str
    shell_field: str
    shell_text: str
    shell_text_2: str
    ground: str
    panel: str
    text: str
    text_2: str
    text_3: str
    line: str
    line_2: str
    #: The outline of a control (field, box, button): 3:1 on panel, ground and hover.
    control_line: str
    hover: str
    accent: str
    accent_hover: str
    accent_tint: str
    accent_ink: str
    focus: str
    warn_text: str
    warn_bg: str
    warn_line: str
    #: The shadow of a surface lying over others (C over the views); ``#AARRGGBB``.
    shadow: str


LIGHT = Tokens(
    shell="#22262B",
    shell_hover="#30353C",
    shell_line="#3A4048",
    shell_field="#2C3137",
    shell_text="#E8EBEE",
    shell_text_2="#B4BBC3",
    ground="#E7E9EC",
    panel="#FFFFFF",
    text="#1B1E22",
    text_2="#454D57",
    text_3="#5F6873",
    line="#D3D7DC",
    line_2="#C3C9D0",
    control_line="#7E868F",
    hover="#F1F3F5",
    accent="#0072B2",
    accent_hover="#005F94",
    accent_tint="#DCEBF5",
    accent_ink="#004F7C",
    focus="#56B4E9",
    warn_text="#8A5600",
    warn_bg="#FFF4DC",
    warn_line="#EBCB8E",
    shadow="#3822262B",
)

# The graphite shell stays; ground and panels turn dark grey, inks light. The accent keeps
# white text on the primary button readable and still stands 3:1 off the dark panel.
DARK = Tokens(
    shell="#1A1D21",
    shell_hover="#272B31",
    shell_line="#353B43",
    shell_field="#22262B",
    shell_text="#E8EBEE",
    shell_text_2="#B4BBC3",
    ground="#131518",
    panel="#1C1F23",
    text="#E8EBEE",
    text_2="#C3C9D0",
    text_3="#9AA3AD",
    line="#353B43",
    line_2="#4A515A",
    control_line="#737B85",
    hover="#272B31",
    accent="#0072B2",
    accent_hover="#0A80C4",
    accent_tint="#173247",
    accent_ink="#7CC4F0",
    focus="#56B4E9",
    warn_text="#F0C470",
    warn_bg="#33290F",
    warn_line="#6B5426",
    shadow="#99000000",
)


def tokens(dark: bool) -> Tokens:
    return DARK if dark else LIGHT
