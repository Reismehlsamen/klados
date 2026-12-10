"""The start page: what the main window shows before a file is opened.

At the top a slim dashed strip that says a file can be dropped onto the window, with the
button to open one. Below it, taking most of the page, the files opened last, each as a
card with a small map drawn from the summary kept in the recent-file list
(``gui/recent_files.py``); from :data:`FILTER_FROM` files on, a field filters them by
name. The page only shows and asks; opening is the main window's.

Everything is painted from the palette, without style sheets.
"""

from __future__ import annotations

from datetime import datetime, timedelta
from pathlib import Path

from PySide6.QtCore import (
    QCoreApplication,
    QLocale,
    QModelIndex,
    QPersistentModelIndex,
    QRectF,
    QSize,
    Qt,
    Signal,
)
from PySide6.QtGui import (
    QFont,
    QFontMetrics,
    QKeyEvent,
    QPainter,
    QPaintEvent,
    QPalette,
    QPen,
)
from PySide6.QtWidgets import (
    QAbstractItemView,
    QFrame,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListView,
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QSizePolicy,
    QStyle,
    QStyledItemDelegate,
    QStyleOptionViewItem,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from gui.feature_style import Theme
from gui.fonts import FIGURE_FAMILY
from gui.icons import icon
from gui.panel import border_colour, mix, secondary
from gui.recent_files import RecentFile
from gui.spacing import SPACE_L, SPACE_M, SPACE_S, SPACE_XL, SPACE_XS

CARD_SIZE = QSize(224, 200)
_PREVIEW_HEIGHT = 116
#: From this many recent files on, a field filters them; fewer are seen at a glance.
FILTER_FROM = 6
_RADIUS = 7.0
_RECENT_ROLE = Qt.ItemDataRole.UserRole


def _tr(text: str) -> str:
    return QCoreApplication.translate("WelcomePage", text)


def preview_rect(card: QRectF) -> QRectF:
    return QRectF(card.left(), card.top(), card.width(), _PREVIEW_HEIGHT)


def paint_preview(painter: QPainter, rect: QRectF, recent: RecentFile, theme: Theme) -> None:
    """A small map of the file: a ring or a line with its largest features."""
    length = max(recent.length, 1)
    painter.save()
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    if recent.circular:
        radius = min(rect.width(), rect.height()) / 2 - 12
        circle = QRectF(
            rect.center().x() - radius, rect.center().y() - radius, 2 * radius, 2 * radius
        )
        painter.setPen(QPen(theme.axis, 1.5))
        painter.drawEllipse(circle)
        for span in recent.features:
            pen = QPen(theme.fill(span.feature_class), 6)
            pen.setCapStyle(Qt.PenCapStyle.FlatCap)
            painter.setPen(pen)
            # Qt counts angles counter-clockwise from three o'clock in 1/16 degree; the map
            # runs clockwise from twelve.
            start = 90.0 - span.start / length * 360.0
            sweep = -max((span.end - span.start) / length * 360.0, 2.0)
            painter.drawArc(circle, round(start * 16), round(sweep * 16))
    else:
        left, right = rect.left() + 16, rect.right() - 16
        axis_y = rect.center().y() + 4
        painter.setPen(QPen(theme.axis, 1.5))
        painter.drawLine(round(left), round(axis_y), round(right), round(axis_y))
        painter.setPen(Qt.PenStyle.NoPen)
        width = right - left
        for span in recent.features:
            x = left + span.start / length * width
            w = max((span.end - span.start) / length * width, 2.0)
            y = axis_y + 4 if span.reverse else axis_y - 11
            painter.setBrush(theme.fill(span.feature_class))
            painter.drawRect(QRectF(x, y, w, 7))
    painter.restore()


def when_text(opened: datetime, now: datetime | None = None) -> str:
    """'Today, 09:12', 'Yesterday' or the date, in the user's locale."""
    now = now or datetime.now()
    locale = QLocale()
    if opened.date() == now.date():
        time = locale.toString(opened.time(), QLocale.FormatType.ShortFormat)
        return _tr("Today, {0}").format(time)
    if opened.date() == (now - timedelta(days=1)).date():
        return _tr("Yesterday")
    return locale.toString(opened.date(), QLocale.FormatType.ShortFormat)


def size_text(recent: RecentFile) -> str:
    if recent.record_count > 1:
        return _tr("{0} records").format(recent.record_count)
    topology = _tr("circular") if recent.circular else _tr("linear")
    return _tr("{0} bp · {1}").format(QLocale().toString(recent.length), topology)


class _CardDelegate(QStyledItemDelegate):
    """Paints one recent file as a card: preview, name, size, when it was opened."""

    def sizeHint(self, option: QStyleOptionViewItem, index: QModelIndex) -> QSize:
        return CARD_SIZE

    def paint(
        self,
        painter: QPainter,
        option: QStyleOptionViewItem,
        index: QModelIndex | QPersistentModelIndex,
    ) -> None:
        recent: RecentFile = index.data(_RECENT_ROLE)
        palette = option.palette
        base = palette.color(QPalette.ColorRole.Base)
        text = palette.color(QPalette.ColorRole.Text)
        highlight = palette.color(QPalette.ColorRole.Highlight)
        border = border_colour(palette)
        state = option.state
        selected = bool(state & QStyle.StateFlag.State_Selected)
        hovered = bool(state & QStyle.StateFlag.State_MouseOver)
        focused = bool(state & QStyle.StateFlag.State_HasFocus)

        card = QRectF(option.rect).adjusted(6.5, 6.5, -6.5, -6.5)
        painter.save()
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        if selected or focused:
            pen = QPen(highlight, 2)
        elif hovered:
            pen = QPen(mix(border, highlight, 0.5), 1)
        else:
            pen = QPen(border, 1)
        painter.setPen(pen)
        painter.setBrush(base)
        painter.drawRoundedRect(card, _RADIUS, _RADIUS)

        # The preview sits on a slightly darker band, cut off by a line.
        band = preview_rect(card).adjusted(1, 1, -1, 0)
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(mix(base, text, 0.03))
        painter.setClipRect(band)
        painter.drawRoundedRect(card.adjusted(1, 1, -1, -1), _RADIUS - 1, _RADIUS - 1)
        painter.setClipping(False)
        painter.setPen(QPen(border, 1))
        painter.drawLine(band.bottomLeft(), band.bottomRight())

        missing = not recent.exists()
        if missing:
            painter.setOpacity(0.45)
        paint_preview(painter, band, recent, Theme.from_palette(palette))

        x = card.left() + 11
        width = card.width() - 22
        y = band.bottom() + 8
        name_font = QFont(option.font)
        name_font.setWeight(QFont.Weight.DemiBold)
        painter.setFont(name_font)
        painter.setPen(text)
        metrics = QFontMetrics(name_font)
        name = metrics.elidedText(recent.path.name, Qt.TextElideMode.ElideMiddle, round(width))
        painter.drawText(QRectF(x, y, width, metrics.height()), name)
        y += metrics.height() + 1

        painter.setFont(option.font)
        quiet = palette.color(QPalette.ColorRole.PlaceholderText)
        painter.setPen(quiet)
        small = QFontMetrics(option.font)
        detail = _tr("File not found") if missing else size_text(recent)
        painter.drawText(QRectF(x, y, width, small.height()), detail)
        y += small.height()
        painter.drawText(QRectF(x, y, width, small.height()), when_text(recent.opened))
        painter.restore()


class RecentList(QListWidget):
    """The recent files as a grid of cards that wraps with the window width."""

    file_chosen = Signal(Path)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setViewMode(QListView.ViewMode.IconMode)
        self.setResizeMode(QListView.ResizeMode.Adjust)
        self.setMovement(QListView.Movement.Static)
        self.setUniformItemSizes(True)
        self.setGridSize(CARD_SIZE)
        self.setSpacing(0)
        self.setFrameShape(QFrame.Shape.NoFrame)
        self.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.setMouseTracking(True)
        self.setItemDelegate(_CardDelegate(self))
        self.setVerticalScrollMode(QAbstractItemView.ScrollMode.ScrollPerPixel)
        # The cards sit on the page, not in a white box.
        self.viewport().setBackgroundRole(QPalette.ColorRole.Window)
        self.setBackgroundRole(QPalette.ColorRole.Window)
        self.itemClicked.connect(self._choose)

    def set_files(self, files: list[RecentFile]) -> None:
        self.clear()
        for recent in files:
            item = QListWidgetItem(recent.path.name)
            item.setData(_RECENT_ROLE, recent)
            item.setToolTip(str(recent.path))
            item.setSizeHint(CARD_SIZE)
            self.addItem(item)

    def filter(self, text: str) -> None:
        """Show only the files whose name contains ``text``, ignoring case."""
        needle = text.strip().casefold()
        for row in range(self.count()):
            item = self.item(row)
            item.setHidden(needle not in item.data(_RECENT_ROLE).path.name.casefold())

    def keyPressEvent(self, event: QKeyEvent) -> None:
        if event.key() in (Qt.Key.Key_Return, Qt.Key.Key_Enter) and self.currentItem():
            self._choose(self.currentItem())
            return
        super().keyPressEvent(event)

    def _choose(self, item: QListWidgetItem) -> None:
        self.file_chosen.emit(item.data(_RECENT_ROLE).path)


class DropZone(QWidget):
    """The dashed strip at the top: drop files here, or open them with the button.

    The drop itself is the main window's, which accepts files anywhere; the zone only
    says so.
    """

    def __init__(self, formats: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setMinimumHeight(104)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)

        symbol = QLabel()
        symbol.setPixmap(icon("drop").pixmap(QSize(32, 32), self.devicePixelRatioF()))
        self.title_label = QLabel(self.tr("Drop sequence files here"))
        title_font = QFont(FIGURE_FAMILY)
        title_font.setPointSizeF(self.title_label.font().pointSizeF() * 1.25)
        title_font.setWeight(QFont.Weight.DemiBold)
        self.title_label.setFont(title_font)
        self.formats_label = secondary(QLabel(formats))
        self.formats_label.setWordWrap(True)
        text_column = QVBoxLayout()
        text_column.setSpacing(SPACE_XS)
        text_column.addStretch(1)
        text_column.addWidget(self.title_label)
        text_column.addWidget(self.formats_label)
        text_column.addStretch(1)

        self.open_button = QPushButton(icon("open"), self.tr("Open File..."))
        self.open_button.setIconSize(QSize(18, 18))
        self.open_button.setMinimumHeight(36)
        self.open_button.setMinimumWidth(180)
        self.open_button.setDefault(True)

        layout = QHBoxLayout(self)
        layout.setContentsMargins(SPACE_XL, SPACE_L, SPACE_XL, SPACE_L)
        layout.setSpacing(SPACE_L)
        layout.addWidget(symbol)
        layout.addLayout(text_column, stretch=1)
        layout.addWidget(self.open_button)

    def paintEvent(self, event: QPaintEvent) -> None:
        palette = self.palette()
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        window = palette.color(QPalette.ColorRole.Window)
        pen = QPen(mix(window, palette.color(QPalette.ColorRole.WindowText), 0.3), 1.4)
        pen.setStyle(Qt.PenStyle.DashLine)
        painter.setPen(pen)
        painter.setBrush(palette.color(QPalette.ColorRole.Base))
        radius = _RADIUS * 1.5
        painter.drawRoundedRect(QRectF(self.rect()).adjusted(1, 1, -1, -1), radius, radius)
        painter.end()


class WelcomePage(QWidget):
    """The start page. ``open_requested`` asks for the file dialog, ``file_chosen`` for a file."""

    open_requested = Signal()
    file_chosen = Signal(Path)
    clear_requested = Signal()

    def __init__(self, formats: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.drop_zone = DropZone(formats)
        self.open_button = self.drop_zone.open_button
        self.open_button.clicked.connect(self.open_requested)

        # Headings in the figure face, the page itself on the ground colour (Window).
        heading = self.heading = QLabel(self.tr("Recent Files"))
        heading_font = QFont(FIGURE_FAMILY)
        heading_font.setPointSizeF(heading.font().pointSizeF() * 1.15)
        heading_font.setWeight(QFont.Weight.DemiBold)
        heading.setFont(heading_font)
        self.clear_button = QToolButton()
        self.clear_button.setText(self.tr("Clear List"))
        self.clear_button.setAutoRaise(True)
        self.clear_button.clicked.connect(self.clear_requested)
        self.filter_edit = QLineEdit()
        self.filter_edit.setPlaceholderText(self.tr("Filter by name"))
        self.filter_edit.addAction(icon("find"), QLineEdit.ActionPosition.LeadingPosition)
        self.filter_edit.setClearButtonEnabled(True)
        self.filter_edit.setMaximumWidth(240)
        heading_row = QHBoxLayout()
        heading_row.setContentsMargins(SPACE_XS, 0, 0, 0)
        heading_row.setSpacing(SPACE_S)
        heading_row.addWidget(heading)
        heading_row.addStretch(1)
        heading_row.addWidget(self.filter_edit)
        heading_row.addWidget(self.clear_button)

        self.recent_list = RecentList()
        self.recent_list.file_chosen.connect(self.file_chosen)
        self.filter_edit.textChanged.connect(self.recent_list.filter)
        self.empty_label = secondary(QLabel(self.tr("Files you open will be listed here.")))
        self.empty_label.setContentsMargins(SPACE_XS, 0, 0, 0)

        # One centred column, so that on a wide screen the cards stay near the drop zone.
        column = QWidget()
        column.setMaximumWidth(1060)
        column_layout = QVBoxLayout(column)
        column_layout.setContentsMargins(0, 0, 0, 0)
        column_layout.setSpacing(SPACE_M)
        column_layout.addWidget(self.drop_zone)
        column_layout.addSpacing(SPACE_L)
        column_layout.addLayout(heading_row)
        column_layout.addWidget(self.recent_list, stretch=1)
        column_layout.addWidget(self.empty_label)
        self._filler = QWidget()
        column_layout.addWidget(self._filler, stretch=1)

        layout = QHBoxLayout(self)
        layout.setContentsMargins(40, 32, 40, SPACE_XL)
        layout.addStretch(1)
        layout.addWidget(column, stretch=100)
        layout.addStretch(1)
        self.set_files([])

    def set_files(self, files: list[RecentFile]) -> None:
        self.recent_list.set_files(files)
        has_files = bool(files)
        self.recent_list.setVisible(has_files)
        self.empty_label.setVisible(not has_files)
        self._filler.setVisible(not has_files)
        self.clear_button.setEnabled(has_files)
        self.filter_edit.clear()
        self.filter_edit.setVisible(len(files) >= FILTER_FROM)
