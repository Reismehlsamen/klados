"""The icons of the user interface, drawn for this program.

Each icon is a small line drawing on a 24 x 24 grid. It is painted on demand in the
text colour of the current palette, so it follows light and dark mode and is greyed
out with its action, at any size and screen scaling.
"""

from __future__ import annotations

from PySide6.QtCore import QByteArray, QRect, QRectF, QSize
from PySide6.QtGui import (
    QColor,
    QGuiApplication,
    QIcon,
    QIconEngine,
    QPainter,
    QPalette,
    QPixmap,
    Qt,
)
from PySide6.QtSvg import QSvgRenderer

from gui.theme import current_tokens, shell_palette

_COLOUR = "currentColor"

_LINE_ICONS = {
    "open": (
        '<path d="M3.5 7a1.5 1.5 0 0 1 1.5-1.5h4.3l2 2.3h7.7a1.5 1.5 0 0 1 1.5 1.5v8.2'
        'a1.5 1.5 0 0 1-1.5 1.5H5a1.5 1.5 0 0 1-1.5-1.5z"/>'
        '<path d="M3.5 10.5h17"/>'
    ),
    "save": (
        '<path d="M5 3.5h11.5l4 4V19a1.5 1.5 0 0 1-1.5 1.5H5A1.5 1.5 0 0 1 3.5 19V5'
        'A1.5 1.5 0 0 1 5 3.5z"/>'
        '<path d="M8 3.5V8h7V3.5"/>'
        '<path d="M7.5 20.5v-6h9v6"/>'
    ),
    "undo": '<path d="M9 13.5 4.5 9 9 4.5"/><path d="M4.5 9h10a5 5 0 0 1 0 10H11"/>',
    "redo": '<path d="M15 13.5 19.5 9 15 4.5"/><path d="M19.5 9h-10a5 5 0 0 0 0 10H13"/>',
    "find": '<circle cx="10.5" cy="10.5" r="6"/><path d="m15 15 5 5"/>',
    "zoom-in": '<circle cx="10.5" cy="10.5" r="6"/><path d="m15 15 5 5M8 10.5h5M10.5 8v5"/>',
    "zoom-out": '<circle cx="10.5" cy="10.5" r="6"/><path d="m15 15 5 5M8 10.5h5"/>',
    "map-circular": (
        '<circle cx="12" cy="12" r="7.5"/>'
        '<path d="M12 4.5a7.5 7.5 0 0 1 6.5 11.25" stroke-width="4" stroke-linecap="butt"/>'
    ),
    "map-linear": (
        '<path d="M3 18.5h18"/>'
        '<path d="M4 6.5h8l2.5 2.5-2.5 2.5H4z"/>'
        '<path d="M15 15h5" stroke-width="3.5" stroke-linecap="butt"/>'
    ),
    "export": (
        '<path d="M12 14.5V4"/><path d="M7.5 8.5 12 4l4.5 4.5"/>'
        '<path d="M4.5 13.5v5A1.5 1.5 0 0 0 6 20h12a1.5 1.5 0 0 0 1.5-1.5v-5"/>'
    ),
    "print": (
        '<path d="M7 9V3.5h10V9"/>'
        '<path d="M7 17H5a1.5 1.5 0 0 1-1.5-1.5v-5A1.5 1.5 0 0 1 5 9h14a1.5 1.5 0 0 1 1.5 1.5'
        'v5A1.5 1.5 0 0 1 19 17h-2"/>'
        '<path d="M7 13.5h10v7H7z"/>'
    ),
    "add": '<path d="M12 5v14M5 12h14"/>',
    "edit": '<path d="M14.5 5.5l4 4L9 19H5v-4z"/><path d="M12.5 7.5l4 4"/>',
    "delete": (
        '<path d="M4.5 7h15"/><path d="M9.5 7V4.5h5V7"/>'
        '<path d="M6.5 7l1 12.5a1 1 0 0 0 1 .9h7a1 1 0 0 0 1-.9l1-12.5"/>'
        '<path d="M10 11v5.5M14 11v5.5"/>'
    ),
    "close": '<path d="M7 7l10 10M17 7 7 17"/>',
    "help": (
        '<circle cx="12" cy="12" r="8.5"/>'
        '<path d="M9.7 9.6a2.4 2.4 0 1 1 3.3 2.2c-.6.3-1 .8-1 1.5v.5"/>'
        '<path d="M12 16.6v.1"/>'
    ),
    "cut": (
        '<circle cx="6.5" cy="17.5" r="2.75"/><circle cx="17.5" cy="17.5" r="2.75"/>'
        '<path d="M8.4 15.5 17 4.5"/><path d="M15.6 15.5 7 4.5"/>'
    ),
    "sets": ('<path d="M4.5 6.5h15M4.5 12h15M4.5 17.5h9"/>'),
    "library": (
        '<rect x="4" y="4.5" width="4" height="15" rx="1"/>'
        '<rect x="9.5" y="4.5" width="4" height="15" rx="1"/>'
        '<path d="m15.2 6.2 3.8-1 3.4 13.6-3.8 1z"/>'
    ),
    "drop": (
        '<path d="M12 4v10.5M7.5 10l4.5 4.5 4.5-4.5"/>'
        '<path d="M4.5 15v3.5a1.5 1.5 0 0 0 1.5 1.5h12a1.5 1.5 0 0 0 1.5-1.5V15"/>'
    ),
    "gel": (
        '<rect x="3.5" y="3.5" width="17" height="17" rx="2"/>'
        '<path d="M7 8h4M7 11.5h4M7 16.5h4M13.5 9.5h3.5M13.5 14h3.5"/>'
    ),
    "ladder": (
        '<path d="M8 4.5h8M8 7.5h8M8 10h8M8 13.5h8M8 16h8M8 19.5h8"/>'
        '<path d="M5 3.5v17M19 3.5v17" stroke-width="1"/>'
    ),
    "settings": (
        '<path d="M4 7h8M16 7h4M4 12h2M10 12h10M4 17h10M18 17h2"/>'
        '<circle cx="14" cy="7" r="2"/><circle cx="8" cy="12" r="2"/>'
        '<circle cx="16" cy="17" r="2"/>'
    ),
    "home": (
        '<path d="M3.5 11.5 12 4l8.5 7.5"/>'
        '<path d="M6 9.5v9.5a1 1 0 0 0 1 1h10a1 1 0 0 0 1-1V9.5"/>'
        '<path d="M10 20v-5.5h4V20"/>'
    ),
    "text": '<path d="M5 8V5h14v3"/><path d="M12 5v14"/><path d="M9 19h6"/>',
    "arrow": '<path d="M5 19 18.5 5.5"/><path d="M10.5 5.5h8v8"/>',
    "frame": ('<rect x="4" y="5.5" width="16" height="13" rx="1.5" stroke-dasharray="3.2 2.6"/>'),
    "bold": (
        '<path d="M7.5 5h5.2a3.4 3.4 0 0 1 0 6.8H7.5z" stroke-width="2.6"/>'
        '<path d="M7.5 11.8h6a3.6 3.6 0 0 1 0 7.2h-6z" stroke-width="2.6"/>'
    ),
    "italic": '<path d="M10 5h7M7 19h7M14 5l-4 14"/>',
    "raised": (
        '<path d="m4.5 8.5 8 10.5M12.5 8.5 4.5 19"/>'
        '<path d="M16 6.2a2.1 2.1 0 1 1 3.7 1.4L16 11.5h4.2" stroke-width="1.4"/>'
    ),
    "lowered": (
        '<path d="m4.5 4.5 8 10.5M12.5 4.5 4.5 15"/>'
        '<path d="M16 15.2a2.1 2.1 0 1 1 3.7 1.4L16 20.5h4.2" stroke-width="1.4"/>'
    ),
    "symbol": ('<path d="M4.5 19h5v-2.6a6.2 6.2 0 1 1 5 0V19h5"/>'),
    "style": (
        '<path d="M12 4a8 8 0 1 0 0 16c1.5 0 2-.8 2-1.7 0-1.4-.9-1.6-.9-2.7 0-.9.7-1.4 '
        '1.7-1.4H17a3 3 0 0 0 3-3C20 7.2 16.4 4 12 4z"/>'
        '<path d="M8 10.5h.01M11.5 7.800h.01M15.5 9h.01" stroke-width="2.6"/>'
    ),
    "copy": (
        '<rect x="8.5" y="8.5" width="11" height="11" rx="1.5"/>'
        '<path d="M15.5 8.5V6A1.5 1.5 0 0 0 14 4.5H6A1.5 1.5 0 0 0 4.5 6v8'
        'A1.5 1.5 0 0 0 6 15.5h2.5"/>'
    ),
    "view": (
        '<path d="M3 12s3.3-6 9-6 9 6 9 6-3.3 6-9 6-9-6-9-6z"/><circle cx="12" cy="12" r="2.6"/>'
    ),
    "previous": '<path d="M6 14.5l6-6 6 6"/>',
    "next": '<path d="M6 9.5l6 6 6-6"/>',
    "folder": (
        '<path d="M3.5 7.5A1.5 1.5 0 0 1 5 6h4.5l2 2.5H19a1.5 1.5 0 0 1 1.5 1.5v8'
        'a1.5 1.5 0 0 1-1.5 1.5H5A1.5 1.5 0 0 1 3.5 18z"/>'
    ),
    "primer": '<path d="M3.5 16h17"/><path d="M5 11.5h12l-3-3"/>',
    "cloning": (
        '<rect x="3.5" y="8" width="9" height="8" rx="1.5"/>'
        '<rect x="11.5" y="8" width="9" height="8" rx="1.5"/>'
    ),
    "reads": ('<path d="M3 19c2 0 2.5-9 4-9s2 9 3.5 9 2-13 3.5-13 2 13 3.5 13 2-6 3.5-6"/>'),
    "pairwise": (
        '<path d="M3.5 8h17M3.5 16h6.5M14 16h6.5"/><path d="M7 10v4M17 10v4" stroke-width="1"/>'
    ),
    "multiple": '<path d="M3.5 6h17M3.5 12h7M14 12h6.5M3.5 18h10.5M17.5 18h3"/>',
    "structure": (
        '<path d="M9.5 20.5v-9M14.5 20.5v-9"/><path d="M9.5 11.5a4 4 0 1 1 5 0"/>'
        '<path d="M9.5 14.5h5M9.5 17.5h5" stroke-width="1"/>'
    ),
    "curve": '<path d="M4 4.5v15h16"/><path d="M4 14.5c3 0 3.2-7 6.4-7s3 8.5 6 5.5 2.2-4 3.6-4"/>',
}

# The program's own symbol: a plasmid ring with three features on it.
# The Klados mark: a plasmid map of four features on a graphite tile.
_APP_ICON = (
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 256 256">'
    '<rect width="256" height="256" rx="51" fill="#1f2329"/>'
    '<path fill="#009e73" d="M136 40.36A88 88 0 0 1 214.97 141.44'
    'L172.9 130.95A45 45 0 0 0 136 83.72Z"/>'
    '<path fill="#2484c6" d="M211.1 156.96A88 88 0 0 1 111.53 214.45'
    'L123.48 172.77A45 45 0 0 0 169.03 146.48Z"/>'
    '<path fill="#e69f00" d="M96.15 210.04A88 88 0 0 1 44.69 99.66'
    'L84.29 117.3A45 45 0 0 0 108.1 168.36Z"/>'
    '<path fill="#cc79a7" d="M51.19 85.05A88 88 0 0 1 120 40.36'
    'L120 83.72A45 45 0 0 0 90.8 102.68Z"/>'
    "</svg>"
)

# Up to 20 px the mark has its own drawing with a thicker ring, or the four colours run together.
_APP_ICON_SMALL = (
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 16 16">'
    '<rect width="16" height="16" rx="3" fill="#1f2329"/>'
    '<path fill="#009e73" d="M9 1.07A7 7 0 0 1 14.96 8.71L12 7.97A4 4 0 0 0 9 4.13Z"/>'
    '<path fill="#2484c6" d="M14.48 10.65A7 7 0 0 1 7.05 14.94L7.89 12A4 4 0 0 0 11.52 9.91Z"/>'
    '<path fill="#e69f00" d="M5.13 14.38A7 7 0 0 1 1.26 6.1L4.06 7.34A4 4 0 0 0 5.97 11.45Z"/>'
    '<path fill="#cc79a7" d="M2.08 4.27A7 7 0 0 1 7 1.07L7 4.13A4 4 0 0 0 4.87 5.51Z"/>'
    "</svg>"
)
SMALL_FROM = 20


def _line_svg(body: str) -> str:
    return (
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24" fill="none"'
        f' stroke="{_COLOUR}" stroke-width="1.75" stroke-linecap="round"'
        f' stroke-linejoin="round">{body}</svg>'
    )


class _SvgIconEngine(QIconEngine):
    """Paints an SVG drawing; ``recolour`` replaces its colour by the palette's text colour,
    ``small`` is a drawing of its own for sizes up to ``SMALL_FROM`` pixels."""

    def __init__(
        self, svg: str, recolour: bool, shell: bool = False, tab: bool = False, small: str = ""
    ) -> None:
        super().__init__()
        self._svg = svg
        self._small = small
        self._recolour = recolour
        self._shell = shell
        self._tab = tab
        self._renderers: dict[str, QSvgRenderer] = {}

    def clone(self) -> QIconEngine:
        return _SvgIconEngine(self._svg, self._recolour, self._shell, self._tab, self._small)

    def paint(self, painter: QPainter, rect: QRect, mode: QIcon.Mode, state: QIcon.State) -> None:
        # The chosen tab (state On) lies on the document's ground, the others on graphite.
        shell = self._shell or (self._tab and state is QIcon.State.Off)
        colour = _colour_for(mode, shell) if self._recolour else QColor()
        name = colour.name() if colour.isValid() else ""
        small = bool(self._small) and max(rect.width(), rect.height()) <= SMALL_FROM
        key = f"small:{name}" if small else name
        renderer = self._renderers.get(key)
        if renderer is None:
            svg = self._small if small else self._svg
            svg = svg.replace(_COLOUR, name) if name else svg
            renderer = QSvgRenderer(QByteArray(svg.encode("utf-8")))
            self._renderers[key] = renderer
        painter.save()
        if colour.isValid():
            # SVG colours have no alpha; palettes often grey out with transparency.
            painter.setOpacity(painter.opacity() * colour.alphaF())
        renderer.render(painter, QRectF(rect))
        painter.restore()

    def pixmap(self, size: QSize, mode: QIcon.Mode, state: QIcon.State) -> QPixmap:
        pixmap = QPixmap(size)
        pixmap.fill(Qt.GlobalColor.transparent)
        painter = QPainter(pixmap)
        self.paint(painter, QRect(0, 0, size.width(), size.height()), mode, state)
        painter.end()
        return pixmap


def _colour_for(mode: QIcon.Mode, shell: bool = False) -> QColor:
    palette = QGuiApplication.palette()
    if shell:  # the graphite frame keeps its light inks in both modes
        palette = shell_palette(current_tokens(palette))
    if mode is QIcon.Mode.Disabled:
        return palette.color(QPalette.ColorGroup.Disabled, QPalette.ColorRole.ButtonText)
    if mode is QIcon.Mode.Selected:
        return palette.color(QPalette.ColorRole.HighlightedText)
    return palette.color(QPalette.ColorRole.ButtonText)


_cache: dict[str, QIcon] = {}


def icon(name: str, *, shell: bool = False, tab: bool = False) -> QIcon:
    """One of the line icons, by name; ``shell`` paints it for the graphite frame, ``tab``
    for a tab of it whose chosen state lies on the document's ground.
    Raises ``KeyError`` for an unknown name."""
    key = f"tab:{name}" if tab else f"shell:{name}" if shell else name
    if key not in _cache:
        _cache[key] = QIcon(_SvgIconEngine(_line_svg(_LINE_ICONS[name]), True, shell, tab))
    return _cache[key]


def app_icon() -> QIcon:
    """The program's own icon, for windows and the about box."""
    if "app" not in _cache:
        _cache["app"] = QIcon(_SvgIconEngine(_APP_ICON, recolour=False, small=_APP_ICON_SMALL))
    return _cache["app"]


def names() -> tuple[str, ...]:
    return tuple(_LINE_ICONS)
