"""A panel as a figure: a title, and a legend under the view that says
what it shows and under which conditions. A legend may end in a "Change" link, which
offers the conditions it names (a menu) or runs one action.
"""

from __future__ import annotations

from html import escape

from PySide6.QtCore import Qt
from PySide6.QtGui import QAction, QCursor, QFont
from PySide6.QtWidgets import QLabel, QWidget

from gui.fonts import FIGURE_FAMILY
from gui.panel import Panel, secondary
from gui.spacing import SPACE_M, SPACE_S, SPACE_XS

LEGEND_PIXELS = 12


class FigurePanel(Panel):
    def __init__(self, title: str, body: QWidget, parent: QWidget | None = None) -> None:
        super().__init__(title, body, parent)
        title_font = QFont(FIGURE_FAMILY)
        title_font.setPointSizeF(self.font().pointSizeF())
        title_font.setWeight(QFont.Weight.DemiBold)
        self.title_label.setFont(title_font)

        self.legend_label = secondary(QLabel())
        legend_font = QFont(FIGURE_FAMILY)
        legend_font.setPixelSize(LEGEND_PIXELS)
        self.legend_label.setFont(legend_font)
        self.legend_label.setWordWrap(True)
        self.legend_label.setTextFormat(Qt.TextFormat.RichText)
        self.legend_label.setTextInteractionFlags(
            Qt.TextInteractionFlag.LinksAccessibleByMouse
            | Qt.TextInteractionFlag.LinksAccessibleByKeyboard
        )
        self.legend_label.setContentsMargins(SPACE_M - 3, SPACE_XS, SPACE_S, SPACE_S)
        self.legend_label.linkActivated.connect(self._change)
        self.legend_label.hide()
        self.layout().addWidget(self.legend_label)
        self.change_action: QAction | None = None
        self.legend = ""  # as plain text, for the figure export

    def set_legend(self, text: str, change: QAction | None = None) -> None:
        self.change_action = change
        self.legend = text
        html = escape(text)
        if change is not None and text:
            link = self.tr("Change")
            html += f' <a href="change">{escape(link)}</a>'
        self.legend_label.setText(html)
        self.legend_label.setVisible(bool(text))

    def _change(self, _link: str) -> None:
        if self.change_action is None:
            return
        menu = self.change_action.menu()
        if menu is not None:
            menu.popup(QCursor.pos())
        else:
            self.change_action.trigger()
