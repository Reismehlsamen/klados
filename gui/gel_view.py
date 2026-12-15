"""The virtual gel: ladders and digests drawn as lanes of bands.

Like the map, the gel is worked out once per size into a scene that painting, hit
testing and the export share. Where the bands lie is decided in ``gui/gel_layout.py``;
it is an approximation, see there.

Colours come from the palette: dark bands on a light gel in light mode, light bands on a
dark gel in dark mode. Exports and printouts are always light.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from PySide6.QtCore import QCoreApplication, QEvent, QLineF, QLocale, QPointF, QRectF, QSizeF, Qt
from PySide6.QtCore import Signal as QtSignal
from PySide6.QtGui import (
    QColor,
    QFont,
    QFontInfo,
    QFontMetricsF,
    QMouseEvent,
    QPainter,
    QPaintEvent,
    QPalette,
    QPen,
    QResizeEvent,
)
from PySide6.QtPrintSupport import QPrinter
from PySide6.QtWidgets import QToolTip, QWidget

from core.analysis import Digest, Ladder
from gui.export import EXPORT_SUFFIXES, export_drawing, print_drawing
from gui.feature_style import Theme
from gui.fonts import keep_system_font
from gui.gel_layout import BandSpec, GelLayout, GelRun, LaneSpec, Metrics
from gui.panel import mix

_EXPORT_FONT_PIXELS = 13
_MIN_GEL_HEIGHT = 150.0


def _tr(text: str) -> str:
    return QCoreApplication.translate("GelWidget", text)


def size_text(size: int) -> str:
    return _tr("{0} bp").format(QLocale().toString(size))


@dataclass(frozen=True)
class GelLane:
    """One lane as the gel shows it: its name and its bands.

    The bands of a digest are in the order of its fragments, so that the number of a
    band is the number of its fragment.
    """

    title: str
    sizes: tuple[int, ...]
    amounts: tuple[float, ...]
    is_ladder: bool = False
    circular: bool = False  # its one band is a circle that was not cut

    @classmethod
    def for_ladder(cls, ladder: Ladder) -> GelLane:
        return cls(ladder.name, ladder.sizes, ladder.amounts(), is_ladder=True)

    @classmethod
    def for_sizes(cls, title: str, sizes: Sequence[int], circular: bool = False) -> GelLane:
        """A lane of fragments of equal amounts, as many molecules of each, so that the
        longer ones hold more DNA and show stronger."""
        longest = max(sizes, default=1)
        return cls(title, tuple(sizes), tuple(size / longest for size in sizes), circular=circular)

    @classmethod
    def for_digest(cls, title: str, digest: Digest) -> GelLane:
        return cls.for_sizes(
            title,
            [fragment.length for fragment in digest.fragments],
            any(fragment.is_circular for fragment in digest.fragments),
        )

    def summary(self, limit: float = 0.0) -> str:
        """The sizes in words, longest first: ``3,985 + 376 bp``.

        Fragments shorter than ``limit`` cannot be seen on the gel and are only counted:
        ``3,985 + 376 bp; 4 under 100 bp``.
        """
        if not self.sizes:
            return _tr("no bands")
        if self.circular:
            return _tr("{0}, circular").format(size_text(self.sizes[0]))
        shown = sorted((size for size in self.sizes if size >= limit), reverse=True)
        hidden = len(self.sizes) - len(shown)
        text = _tr("{0} bp").format(" + ".join(QLocale().toString(size) for size in shown))
        if not hidden:
            return text
        small = _tr("{0} under {1} bp").format(hidden, QLocale().toString(round(limit)))
        return f"{text}; {small}" if shown else small


@dataclass
class _Text:
    rect: QRectF
    text: str
    flags: Qt.AlignmentFlag
    bold: bool = False
    small: bool = False
    quiet: bool = False


class _Scene:
    """Everything that gets drawn for one gel at one size."""

    def __init__(
        self,
        title: str,
        subtitle: str,
        lanes: Sequence[GelLane],
        area: QRectF,
        font: QFont,
        *,
        legend: bool,
        run: GelRun | None = None,
    ) -> None:
        self.lanes = tuple(lanes)
        self.font = QFont(font)
        if self.font.pixelSize() <= 0:
            self.font.setPixelSize(QFontInfo(font).pixelSize())
        self.bold_font = QFont(self.font)
        self.bold_font.setBold(True)
        self.small_font = QFont(self.font)
        self.small_font.setPixelSize(max(8, round(self.font.pixelSize() * 0.85)))
        metrics = QFontMetricsF(self.font)
        bold_metrics = QFontMetricsF(self.bold_font)
        small_metrics = QFontMetricsF(self.small_font)

        self.texts: list[_Text] = []
        self.leaders: list[QLineF] = []
        self.wells: list[QRectF] = []
        self.band_rects: dict[tuple[int, int], QRectF] = {}
        # One pale band per lane for the fragments that are too small to see.
        self.gathered_rects: dict[int, QRectF] = {}

        # Lane names: M for a ladder, numbers for the samples.
        ladders = sum(lane.is_ladder for lane in self.lanes)
        self.lane_names: list[str] = []
        ladder_number = sample_number = 0
        for lane in self.lanes:
            if lane.is_ladder:
                ladder_number += 1
                self.lane_names.append("M" if ladders == 1 else f"M{ladder_number}")
            else:
                sample_number += 1
                self.lane_names.append(str(sample_number))

        top = area.top()
        left = area.left()
        centre = Qt.AlignmentFlag.AlignCenter
        left_aligned = Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter
        if title:
            width = min(bold_metrics.horizontalAdvance(title) + 2, area.width())
            self.texts.append(
                _Text(QRectF(left, top, width, metrics.height()), title, left_aligned, bold=True)
            )
            if subtitle:
                self.texts.append(
                    _Text(
                        QRectF(left + width + 10, top, area.width() - width - 10, metrics.height()),
                        subtitle,
                        left_aligned,
                        quiet=True,
                    )
                )
            top += metrics.height() + 8

        # The legend below the gel says what is in each lane; without it the lane numbers
        # of an exported picture would mean nothing.
        row_height = small_metrics.height() + 3
        legend_height = len(self.lanes) * row_height + 8 if self.lanes else 0.0
        if not legend and area.bottom() - top - legend_height < _MIN_GEL_HEIGHT:
            legend_height = 0.0
        bottom = area.bottom() - legend_height

        sides = self._label_sides()
        labelled = [
            size
            for lane, side in zip(self.lanes, sides, strict=True)
            if side
            for size in lane.sizes
        ]
        label_width = max(
            (small_metrics.horizontalAdvance(QLocale().toString(size)) for size in labelled),
            default=0.0,
        )
        specs = [
            LaneSpec(
                tuple(
                    BandSpec(size, amount, uncertain=lane.circular)
                    for size, amount in zip(lane.sizes, lane.amounts, strict=True)
                ),
                side,
                lane.is_ladder,
            )
            for lane, side in zip(self.lanes, sides, strict=True)
        ]
        self.layout = GelLayout(
            specs,
            area.width(),
            max(bottom - top, 60.0),
            Metrics(
                label_width=label_width,
                label_height=small_metrics.height(),
                header_height=metrics.height() + 4,
            ),
            run,
        )
        layout = self.layout
        self.offset = QPointF(left, top)
        self.gel = QRectF(
            left + layout.gel_left,
            top + layout.gel_top,
            layout.gel_right - layout.gel_left,
            layout.gel_bottom - layout.gel_top,
        )

        for index, name in enumerate(self.lane_names):
            lane_left, lane_right = layout.lane_span(index)
            self.texts.append(
                _Text(
                    QRectF(
                        left + lane_left - 6, top, lane_right - lane_left + 12, metrics.height()
                    ),
                    name,
                    centre,
                )
            )
            self.wells.append(
                QRectF(
                    left + lane_left + 2,
                    top + layout.well_top,
                    lane_right - lane_left - 4,
                    layout.metrics.well_height,
                )
            )
        for band in layout.bands:
            lane_left, lane_right = layout.lane_span(band.lane)
            self.band_rects[(band.lane, band.index)] = QRectF(
                left + lane_left,
                top + band.y - band.height / 2,
                lane_right - lane_left,
                band.height,
            )
        for item in layout.gathered:
            lane_left, lane_right = layout.lane_span(item.lane)
            rect = QRectF(
                left + lane_left,
                top + item.y - item.height / 2,
                lane_right - lane_left,
                item.height,
            )
            self.gathered_rects[item.lane] = rect
            # Each of these fragments is found at the band they share.
            for index in item.indices:
                self.band_rects[(item.lane, index)] = rect
        for label in layout.labels:
            text = QLocale().toString(label.size)
            height = small_metrics.height()
            if label.side < 0:
                rect = QRectF(
                    left + label.x - label_width, top + label.y - height / 2, label_width, height
                )
                flags = Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter
                start = QPointF(left + label.x + 3, top + label.y)
                end = QPointF(left + label.lane_x - 2, top + label.band_y)
            else:
                rect = QRectF(left + label.x, top + label.y - height / 2, label_width, height)
                flags = left_aligned
                start = QPointF(left + label.x - 3, top + label.y)
                end = QPointF(left + label.lane_x + 2, top + label.band_y)
            self.texts.append(_Text(rect, text, flags, small=True, quiet=True))
            self.leaders.append(QLineF(start, end))

        if legend_height:
            y = bottom + 8
            number_width = (
                max(small_metrics.horizontalAdvance(name) for name in self.lane_names) + 10
            )
            for name, lane in zip(self.lane_names, self.lanes, strict=True):
                self.texts.append(
                    _Text(
                        QRectF(left, y, number_width, row_height),
                        name,
                        left_aligned,
                        small=True,
                        bold=True,
                    )
                )
                text = (
                    lane.title
                    if lane.is_ladder
                    else f"{lane.title}:  {lane.summary(layout.run_off)}"
                )
                room = area.width() - number_width
                self.texts.append(
                    _Text(
                        QRectF(left + number_width, y, room, row_height),
                        small_metrics.elidedText(text, Qt.TextElideMode.ElideRight, room),
                        left_aligned,
                        small=True,
                        quiet=True,
                    )
                )
                y += row_height

    def _label_sides(self) -> list[int]:
        """Sizes are written next to the ladders: left of the first lane if it is a
        ladder, right of the last one if that is a ladder."""
        sides = [0] * len(self.lanes)
        if self.lanes and self.lanes[0].is_ladder:
            sides[0] = -1
        if len(self.lanes) > 1 and self.lanes[-1].is_ladder:
            sides[-1] = 1
        return sides

    def band_at(self, point: QPointF) -> tuple[int, int] | None:
        """Lane and fragment at a point. On the band of gathered small fragments that is
        the longest of them."""
        x, y = point.x() - self.offset.x(), point.y() - self.offset.y()
        band = self.layout.band_at(x, y)
        if band is not None:
            return band.lane, band.index
        gathered = self.layout.gathered_at(x, y)
        return None if gathered is None else (gathered.lane, gathered.indices[0])


def _paint(
    painter: QPainter,
    scene: _Scene,
    theme: Theme,
    highlight: QColor,
    selected: tuple[int, int] | None,
) -> None:
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    painter.setRenderHint(QPainter.RenderHint.TextAntialiasing)

    painter.setPen(QPen(theme.axis, 1))
    painter.setBrush(mix(theme.surface, theme.ink, 0.05))
    painter.drawRoundedRect(scene.gel, 4, 4)
    painter.setPen(QPen(theme.muted, 1))
    painter.setBrush(theme.surface)
    for well in scene.wells:
        painter.drawRect(well)

    painter.setPen(QPen(theme.muted, 1))
    for leader in scene.leaders:
        painter.drawLine(leader)

    # Pale and dashed: something is there, but not as bands one could tell apart.
    faint = QColor(theme.ink)
    faint.setAlphaF(0.14)
    for rect in scene.gathered_rects.values():
        painter.setPen(QPen(theme.muted, 1, Qt.PenStyle.DotLine))
        painter.setBrush(faint)
        painter.drawRoundedRect(rect, 3, 3)

    for band in scene.layout.bands:
        key = (band.lane, band.index)
        rect = scene.band_rects[key]
        if key == selected:
            continue
        if band.uncertain:
            # Drawn as an outline: where a circle runs is not known from its length.
            pen = QPen(theme.ink, 1.2, Qt.PenStyle.DashLine)
            painter.setPen(pen)
            painter.setBrush(Qt.BrushStyle.NoBrush)
            painter.drawRoundedRect(rect.adjusted(0.5, -1, -0.5, 1), 2, 2)
            continue
        colour = QColor(theme.ink)
        colour.setAlphaF(band.opacity)
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(colour)
        painter.drawRoundedRect(rect, 1.5, 1.5)
    if selected in scene.band_rects:
        painter.setPen(QPen(theme.ink, 1))
        painter.setBrush(highlight)
        painter.drawRoundedRect(scene.band_rects[selected].adjusted(-2, -1.5, 2, 1.5), 2, 2)

    for text in scene.texts:
        font = scene.small_font if text.small else scene.font
        if text.bold:
            font = QFont(font)
            font.setBold(True)
        painter.setFont(font)
        painter.setPen(theme.secondary_ink if text.quiet else theme.ink)
        painter.drawText(text.rect, text.flags.value | Qt.TextFlag.TextDontClip.value, text.text)


def export_size(lanes: Sequence[GelLane]) -> QSizeF:
    """How large the exported picture of a gel is: wider with more lanes, higher with
    more lines of legend."""
    return QSizeF(min(max(240 + 72 * len(lanes), 520), 1400), 600 + 17 * len(lanes))


def export_gel(
    title: str,
    subtitle: str,
    lanes: Sequence[GelLane],
    path: Path,
    font: QFont,
    run: GelRun | None = None,
) -> None:
    """Write the gel as PNG, SVG or PDF, chosen by the file suffix.

    Exports always use the light theme on white, whatever the screen looks like.

    Raises:
        ValueError: for an unknown suffix.
        OSError: if the file cannot be written.
    """
    if path.suffix.lower() not in EXPORT_SUFFIXES:
        raise ValueError(f"cannot export a gel as {path.suffix.lower() or '(no suffix)'}")
    size, scene = _export_scene(title, subtitle, lanes, font, run)
    theme = Theme.for_export()
    export_drawing(
        path,
        size,
        title,
        theme.surface,
        lambda painter: _paint(painter, scene, theme, QColor(), None),
        what="a gel",
    )


def print_gel(
    title: str,
    subtitle: str,
    lanes: Sequence[GelLane],
    printer: QPrinter,
    font: QFont,
    run: GelRun | None = None,
) -> None:
    """Print the gel with its legend on one page, as large as fits, in the light theme.

    Raises:
        OSError: if printing cannot be started.
    """
    size, scene = _export_scene(title, subtitle, lanes, font, run)
    theme = Theme.for_export()
    if not printer.docName():
        printer.setDocName(title)
    print_drawing(printer, size, lambda painter: _paint(painter, scene, theme, QColor(), None))


def _export_scene(
    title: str, subtitle: str, lanes: Sequence[GelLane], font: QFont, run: GelRun | None
) -> tuple[QSizeF, _Scene]:
    """The gel at the size of an export, with a font sized in pixels and the legend."""
    size = export_size(lanes)
    export_font = QFont(font)
    export_font.setPixelSize(_EXPORT_FONT_PIXELS)
    area = QRectF(QPointF(0, 0), size).adjusted(16, 14, -16, -10)
    return size, _Scene(title, subtitle, lanes, area, export_font, legend=True, run=run)


class GelWidget(QWidget):
    """Shows a gel and lets the user pick a band by clicking."""

    band_clicked = QtSignal(int, int)  # lane, band
    band_double_clicked = QtSignal(int, int)  # lane, band

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        keep_system_font(self)
        self._title = ""
        self._subtitle = ""
        self._lanes: tuple[GelLane, ...] = ()
        self._run: GelRun | None = None
        self._message = ""
        self._selected: tuple[int, int] | None = None
        self._scene: _Scene | None = None
        self.setMouseTracking(True)
        self.setMinimumSize(260, 260)

    # ------------------------------------------------------------------ public API

    @property
    def lanes(self) -> tuple[GelLane, ...]:
        return self._lanes

    @property
    def message(self) -> str:
        return self._message

    @property
    def selected(self) -> tuple[int, int] | None:
        return self._selected

    def set_gel(
        self, title: str, subtitle: str, lanes: Sequence[GelLane], run: GelRun | None = None
    ) -> None:
        """Show these lanes, on a gel as ``run`` says or with the scale fitted to them; the
        selection belongs to the old ones and is dropped."""
        self._title, self._subtitle, self._lanes = title, subtitle, tuple(lanes)
        self._run = run
        self._message = ""
        self._selected = None
        self._invalidate()

    def set_message(self, text: str) -> None:
        """Show a line of text instead of a gel, for example why there is none."""
        self._title = self._subtitle = ""
        self._lanes = ()
        self._message = text
        self._selected = None
        self._invalidate()

    def set_selected(self, lane: int | None, band: int | None) -> None:
        selected = None if lane is None or band is None else (lane, band)
        if selected != self._selected:
            self._selected = selected
            self.update()

    def lane_names(self) -> list[str]:
        """What stands above the lanes: ``M`` for a ladder, numbers for the samples."""
        scene = self._current_scene()
        return list(scene.lane_names) if scene else []

    def band_at(self, point: QPointF) -> tuple[int, int] | None:
        """Lane and band drawn at a point of the widget, or ``None``."""
        scene = self._current_scene()
        return scene.band_at(point) if scene else None

    def band_rect(self, lane: int, band: int) -> QRectF | None:
        scene = self._current_scene()
        rect = scene.band_rects.get((lane, band)) if scene else None
        return QRectF(rect) if rect is not None else None

    def size_labels(self) -> list[tuple[int, int]]:
        """Lane and size of every size label that is drawn."""
        scene = self._current_scene()
        return [(label.lane, label.size) for label in scene.layout.labels] if scene else []

    def export(self, path: Path) -> None:
        """Write the gel to a file; see :func:`export_gel`."""
        if not self._lanes:
            raise ValueError("there is no gel to export")
        export_gel(self._title, self._subtitle, self._lanes, path, self.font(), self._run)

    def print_to(self, printer: QPrinter) -> None:
        """Print the gel; see :func:`print_gel`."""
        if not self._lanes:
            raise ValueError("there is no gel to print")
        print_gel(self._title, self._subtitle, self._lanes, printer, self.font(), self._run)

    # ------------------------------------------------------------------ internals

    def _invalidate(self) -> None:
        self._scene = None
        self.update()

    def _current_scene(self) -> _Scene | None:
        if not self._lanes:
            return None
        if self._scene is None:
            area = QRectF(self.rect()).adjusted(12, 10, -12, -8)
            self._scene = _Scene(
                self._title,
                self._subtitle,
                self._lanes,
                area,
                self.font(),
                legend=False,
                run=self._run,
            )
        return self._scene

    def _tooltip(self, lane: int, band: int) -> str:
        shown = self._lanes[lane]
        scene = self._current_scene()
        assert scene is not None
        layout = scene.layout
        if shown.circular:
            return _tr(
                "{0}\n{1}, circular\nUncut circles do not run like linear fragments;\n"
                "this band only marks the length."
            ).format(shown.title, size_text(shown.sizes[band]))
        gathered = layout.gathered_of(lane)
        if gathered is not None and band in gathered.indices:
            sizes = ", ".join(QLocale().toString(shown.sizes[i]) for i in gathered.indices)
            return _tr(
                "{0}\n{1} fragments under {2} bp: {3}\nToo small to be seen on this gel."
            ).format(
                shown.title,
                len(gathered.indices),
                QLocale().toString(round(layout.run_off)),
                sizes,
            )
        hit = next(b for b in layout.bands_of(lane) if b.index == band)
        together = layout.bands_near(hit)
        if len(together) > 1:
            sizes = " + ".join(QLocale().toString(b.size) for b in together)
            return _tr("{0}\n{1} fragments that run as one band: {2} bp").format(
                shown.title, len(together), sizes
            )
        return f"{shown.title}\n{size_text(shown.sizes[band])}"

    def tooltip_at(self, point: QPointF) -> str:
        """What the tooltip says at a point of the widget; empty where there is no band."""
        hit = self.band_at(point)
        return self._tooltip(*hit) if hit is not None else ""

    # ------------------------------------------------------------------ events

    def paintEvent(self, event: QPaintEvent) -> None:
        theme = Theme.from_palette(self.palette())
        painter = QPainter(self)
        painter.fillRect(self.rect(), theme.surface)
        scene = self._current_scene()
        if scene is not None:
            highlight = self.palette().color(QPalette.ColorRole.Highlight)
            _paint(painter, scene, theme, highlight, self._selected)
        elif self._message:
            painter.setPen(theme.secondary_ink)
            painter.drawText(
                QRectF(self.rect()).adjusted(24, 24, -24, -24),
                Qt.AlignmentFlag.AlignCenter | Qt.TextFlag.TextWordWrap,
                self._message,
            )
        painter.end()

    def resizeEvent(self, event: QResizeEvent) -> None:
        self._scene = None
        super().resizeEvent(event)

    def changeEvent(self, event: QEvent) -> None:
        if event.type() in (QEvent.Type.FontChange, QEvent.Type.PaletteChange):
            self._invalidate()
        super().changeEvent(event)

    def mousePressEvent(self, event: QMouseEvent) -> None:
        if event.button() != Qt.MouseButton.LeftButton:
            return
        hit = self.band_at(event.position())
        if hit is not None:
            self.band_clicked.emit(*hit)

    def mouseDoubleClickEvent(self, event: QMouseEvent) -> None:
        hit = self.band_at(event.position())
        if event.button() == Qt.MouseButton.LeftButton and hit is not None:
            self.band_double_clicked.emit(*hit)

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        over = self.band_at(event.position()) is not None
        self.setCursor(Qt.CursorShape.PointingHandCursor if over else Qt.CursorShape.ArrowCursor)

    def event(self, event: QEvent) -> bool:
        if event.type() == QEvent.Type.ToolTip:
            hit = self.band_at(QPointF(event.pos()))
            if hit is not None:
                QToolTip.showText(event.globalPos(), self._tooltip(*hit), self)
            else:
                QToolTip.hideText()
                event.ignore()
            return True
        return super().event(event)
