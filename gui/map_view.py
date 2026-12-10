"""Map of a record: circular or linear, with features, cut sites, ORFs, primer binding
sites, scale, labels and a legend.

The geometry is worked out once per size into a scene of ready-made shapes. Painting,
hit testing and the export to PNG, SVG and PDF all use that same scene, so what is
exported is what is on screen.
"""

from __future__ import annotations

import enum
import heapq
import math
from collections.abc import Sequence
from dataclasses import dataclass
from functools import cached_property
from operator import attrgetter
from pathlib import Path

from PySide6.QtCore import (
    QEvent,
    QLineF,
    QLocale,
    QPoint,
    QPointF,
    QRectF,
    QSizeF,
    Qt,
    Signal,
)
from PySide6.QtGui import (
    QColor,
    QContextMenuEvent,
    QFont,
    QFontInfo,
    QFontMetricsF,
    QKeyEvent,
    QMouseEvent,
    QPainter,
    QPainterPath,
    QPainterPathStroker,
    QPaintEvent,
    QResizeEvent,
    QWheelEvent,
)
from PySide6.QtPrintSupport import QPrinter
from PySide6.QtWidgets import QFrame, QScrollArea, QToolTip, QWidget

from core.analysis import CutSite
from core.analysis.methylation import Effect
from core.analysis.orf import Orf
from core.model import Feature, Location, Segment, SequenceRecord, Strand
from gui.cut_text import cut_tooltip
from gui.export import EXPORT_SUFFIXES, export_drawing, print_drawing
from gui.feature_style import FeatureClass, Theme, class_label, class_of, is_displayed
from gui.fonts import keep_system_font
from gui.map_drawing import (
    ArcTextElement,
    LineElement,
    MapDrawing,
    MapElement,
    MapRole,
    PathElement,
    TextElement,
    paint_drawing,
)
from gui.map_layout import (
    LABEL_CUT,
    LABEL_PLAIN,
    LABEL_PRIMER,
    angle_at_base,
    assign_lanes,
    base_at_angle,
    caption_width,
    fill_gaps,
    flag_rows,
    has_direction,
    label_priorities,
    nice_step,
    pack_lanes,
    span_location,
    spread_around,
    tick_values,
    top_strand_extent,
)
from gui.orf_style import orf_tooltip
from gui.primer_style import PrimerSite, primer_site_label, primer_site_tooltip
from gui.selection import Selection

_MAX_LANES = 6
_MAX_FLAG_ROWS = 8  # rows of labels above a linear map
_MAX_LINEAR_LANES = 8
_MAX_FLAG_WIDTH = 160.0
_LABEL_TRIES = 150  # labels that are looked at for the room above a linear map
_LANE_WIDTH = 18.0  # of a feature, on either map
_FLARE = 3.5  # how far the head of an arrow of that width stands out on each side
_MIN_FEATURE = 5.0  # pixels along the molecule; shorter features are drawn this long
_MAX_ORF_LANES = 3  # rings or lines of ORFs; ORFs that find no room are left out
_ORF_LANE_STEP = 4.0
_MAX_PRIMER_LANES = 3  # rings or rows of primer arrows; more sites are left out
_PRIMER_LANE_STEP = 5.0  # on the circular map
_EXPORT_FONT_PIXELS = 13
_EXPORT_SIZES = {"circular": QSizeF(1000, 800), "linear": QSizeF(1200, 440)}


class MapMode(enum.Enum):
    CIRCULAR = "circular"
    LINEAR = "linear"


@dataclass
class _Shape:
    feature_index: int
    feature_class: FeatureClass
    path: QPainterPath
    anchor: QPointF  # a point inside the shape


@dataclass
class _Label:
    """The label of a feature, or of a cut site if ``cut_index`` is set."""

    feature_index: int | None
    text: str
    rect: QRectF
    flags: Qt.AlignmentFlag
    on_fill: FeatureClass | None = None  # drawn inside a shape of this class
    leader: QLineF | None = None
    cut_index: int | None = None
    primer_index: int | None = None
    stem: QLineF | None = None  # from the feature to where its leader begins
    arc: tuple[float, float] | None = None  # radius and angle of a label along an arc


@dataclass
class _LabelRequest:
    """A label that would like to be placed; ``priority`` decides who stays if space runs out."""

    angle: float
    tip: QPointF  # where the leader begins
    text: str
    priority: tuple
    feature_index: int | None = None
    cut_index: int | None = None
    primer_index: int | None = None
    stem: QLineF | None = None

    @property
    def east(self) -> bool:
        """Whether the label goes to the right of a circular map."""
        return math.sin(math.radians(self.angle)) >= 0


_PRIORITY = attrgetter("priority")


@dataclass
class _Tick:
    line: QLineF
    text: str
    rect: QRectF | None


@dataclass
class _Text:
    key: str
    rect: QRectF
    text: str
    font: QFont


@dataclass
class _LegendEntry:
    swatch: QRectF
    feature_class: FeatureClass
    rect: QRectF
    text: str


class _Keys:
    """Hands out element keys; one that was handed out before gets a number."""

    def __init__(self) -> None:
        self._seen: dict[str, int] = {}

    def __call__(self, key: str) -> str:
        times = self._seen.get(key, 0) + 1
        self._seen[key] = times
        return key if times == 1 else f"{key}:{times}"


class _Scene:
    """Everything that gets drawn for one record at one size."""

    def __init__(
        self,
        record: SequenceRecord,
        area: QRectF,
        font: QFont,
        cuts: tuple[CutSite, ...] = (),
        orfs: tuple[Orf, ...] = (),
        primer_sites: tuple[PrimerSite, ...] = (),
    ) -> None:
        self.record = record
        self.length = max(len(record), 1)
        self.cuts = cuts
        self.orfs = orfs
        self.primer_sites = primer_sites
        # Thin lines, one or more per ORF (one per stretch), with the index of the ORF.
        self.orf_paths: list[tuple[int, QPainterPath]] = []
        # Arrows to the 3' end, one shaft or more and a head per primer site, with the
        # index of the site and which of the two it is.
        self.primer_paths: list[tuple[int, str, QPainterPath]] = []
        counts: dict[str, int] = {}
        for cut in cuts:
            counts[cut.enzyme.name] = counts.get(cut.enzyme.name, 0) + 1
        self._cut_counts = counts
        self.items: list[tuple[int, Feature]] = [
            (index, feature)
            for index, feature in enumerate(record.features)
            if is_displayed(feature)
        ]

        self.font = QFont(font)
        if self.font.pixelSize() <= 0:
            self.font.setPixelSize(QFontInfo(font).pixelSize())
        self.bold_font = QFont(self.font)
        self.bold_font.setBold(True)
        self.small_font = self._scaled_font(0.85)
        self.title_font = self._scaled_font(1.35)
        self.title_font.setBold(True)
        # Cut sites and primers are written a little smaller than features, names on a
        # feature a little heavier, so that they carry on a fill.
        self.cut_font = self._scaled_font(0.92)
        self.cut_bold_font = QFont(self.cut_font)
        self.cut_bold_font.setBold(True)
        self.fill_font = self._scaled_font(0.92)
        self.fill_font.setWeight(QFont.Weight.Medium)
        self.fill_bold_font = QFont(self.fill_font)
        self.fill_bold_font.setBold(True)
        self.metrics = QFontMetricsF(self.font)
        self.bold_metrics = QFontMetricsF(self.bold_font)
        self.small_metrics = QFontMetricsF(self.small_font)
        self.title_metrics = QFontMetricsF(self.title_font)
        self.cut_metrics = QFontMetricsF(self.cut_font)
        self.cut_bold_metrics = QFontMetricsF(self.cut_bold_font)
        self.fill_bold_metrics = QFontMetricsF(self.fill_bold_font)

        self.shapes: list[_Shape] = []
        # Thin lines between the parts of a joined feature, with its index.
        self.connectors: list[tuple[int, QPainterPath]] = []
        self.labels: list[_Label] = []
        self.ticks: list[_Tick] = []
        self.texts: list[_Text] = []
        self.legend: list[_LegendEntry] = []
        self.cut_marks: list[QLineF] = []
        self.backbone = QPainterPath()
        self.center = QPointF()  # of a circular map
        self.ruler: QLineF | None = None  # the line the ticks of a linear map stand on

        legend_height = self._build_legend(area)
        self._build(area.adjusted(0, 0, 0, -legend_height))

    def _scaled_font(self, factor: float) -> QFont:
        font = QFont(self.font)
        font.setPixelSize(max(8, round(self.font.pixelSize() * factor)))
        return font

    # -- to be provided by the two kinds of map

    def _build(self, area: QRectF) -> None:
        raise NotImplementedError

    # -- ORFs

    def _orf_lanes(self, gap: float) -> list[tuple[int, int]]:
        """``(ORF index, lane)`` for the ORFs that find a lane; on a crowded map the
        others are left out rather than drawn on top of each other."""
        if not self.orfs:
            return []
        extents = [top_strand_extent(orf.location, self.length) for orf in self.orfs]
        period = self.length if isinstance(self, _CircularScene) else None
        lanes = assign_lanes(extents, period=period, gap=gap, max_lanes=_MAX_ORF_LANES + 1)
        return [(i, lane) for i, lane in enumerate(lanes) if lane < _MAX_ORF_LANES]

    @staticmethod
    def _orf_band(orf_lanes: list[tuple[int, int]]) -> float:
        lanes = max((lane for _, lane in orf_lanes), default=-1) + 1
        return lanes * _ORF_LANE_STEP + (4 if lanes else 0)

    # -- primer binding sites

    def _primer_lanes(
        self, extents: list[tuple[float, float]], gap: float
    ) -> list[tuple[int, int]]:
        """``(site index, lane)`` for the primer sites that find a lane."""
        if not extents:
            return []
        period = self.length if isinstance(self, _CircularScene) else None
        lanes = assign_lanes(extents, period=period, gap=gap, max_lanes=_MAX_PRIMER_LANES + 1)
        return [(i, lane) for i, lane in enumerate(lanes) if lane < _MAX_PRIMER_LANES]

    def selection_path(self, location: Location) -> QPainterPath:
        raise NotImplementedError

    def point_at(self, position: int) -> QPointF:
        """A point on the map that stands for a position between two bases."""
        raise NotImplementedError

    def position_at(self, point: QPointF) -> int | None:
        """The position between two bases a point stands for, or ``None`` where none
        does (the very middle of the circle, beside the ends of the line)."""
        raise NotImplementedError

    def bases_per_pixel(self) -> float:
        raise NotImplementedError

    # -- shared

    def length_text(self) -> str:
        unit = "nt" if self.record.is_rna else "bp"
        return f"{QLocale().toString(len(self.record))} {unit}"

    @cached_property
    def cut_groups(self) -> list[str]:
        """The group of each cut in the drawing, see :mod:`gui.map_drawing`."""
        # What _Keys does, written out: this runs for every cut shown.
        seen: dict[str, int] = {}
        groups = []
        length = len(self.record)
        for cut in self.cuts:
            key = f"cut:{cut.enzyme.name}:{cut.top or length}"  # see cut_base
            times = seen.get(key, 0) + 1
            seen[key] = times
            groups.append(key if times == 1 else f"{key}:{times}")
        return groups

    def cuts_at(self, site: Location | None) -> set[int]:
        """The indices of the cuts that are made at a recognition site."""
        if site is None:
            return set()
        # Asking for the site of a cut makes it; only those that begin alike need that.
        starts = {segment.start for segment in site.segments}
        return {
            index
            for index, cut in enumerate(self.cuts)
            if cut.site_start in starts and cut.site == site
        }

    def cut_base(self, cut: CutSite) -> int:
        """The base after which the top strand is cut, counted from 1."""
        return cut.top or len(self.record)

    def cut_text(self, cut: CutSite) -> str:
        """Enzyme name and the base after which the top strand is cut; a site that
        methylation blocks says by which, one it may block adds a question mark."""
        position = self.cut_base(cut)
        methylation = cut.methylation
        if methylation.is_blocked:
            return f"{cut.enzyme.name} ({position}, {'/'.join(methylation.methylases)})"
        if methylation.effect is Effect.MAY_BE_BLOCKED:
            return f"{cut.enzyme.name} ({position}, {'/'.join(methylation.methylases)}?)"
        return f"{cut.enzyme.name} ({position})"

    def cut_priority(self, index: int) -> tuple:
        """Enzymes that cut once keep their labels first, then those that cut twice..."""
        return (LABEL_CUT, self._cut_counts[self.cuts[index].enzyme.name], index)

    def feature_priorities(self) -> list[tuple[float, float, int] | None]:
        """How the labels of the drawn features rank; see :func:`label_priorities`."""
        features = [feature for _, feature in self.items]
        return label_priorities(
            [feature.label for feature in features],
            [feature.type for feature in features],
            [top_strand_extent(feature.location, self.length) for feature in features],
        )

    def _build_legend(self, area: QRectF) -> float:
        """Lay the legend out along the bottom edge; returns the height it takes."""
        present = {class_of(feature) for _, feature in self.items}
        classes = [cls for cls in FeatureClass if cls in present]
        if len(classes) < 2:
            return 0.0
        metrics = self.small_metrics
        row_height = metrics.height() + 3
        swatch = round(metrics.ascent() * 0.8)
        gap = 16
        available = area.width() - 16

        rows: list[list[tuple[FeatureClass, str, float]]] = [[]]
        used = 0.0
        for cls in classes:
            text = class_label(cls)
            width = swatch + 5 + metrics.horizontalAdvance(text)
            if rows[-1] and used + width > available:
                rows.append([])
                used = 0.0
            rows[-1].append((cls, text, width))
            used += width + gap

        height = len(rows) * row_height + 8
        y = area.bottom() - height + 4
        for row in rows:
            x = area.center().x() - (sum(w for _, _, w in row) + gap * (len(row) - 1)) / 2
            for cls, text, width in row:
                self.legend.append(
                    _LegendEntry(
                        QRectF(x, y + (row_height - swatch) / 2, swatch, swatch),
                        cls,
                        QRectF(x + swatch + 5, y, width - swatch - 5, row_height),
                        text,
                    )
                )
                x += width + gap
            y += row_height
        return height


class _CircularScene(_Scene):
    """Features lie on the circle, those that overlap them on rings inside it, so that the
    outside belongs to the labels: no line to a label has to cross a feature."""

    def _build(self, area: QRectF) -> None:
        length = self.length
        center = area.center()
        self.center = center
        priorities = self.feature_priorities()

        # Room for labels left and right of the circle, and for those that meet above
        # and below it.
        side = min(150.0, area.width() * 0.24)
        r_out = max(
            30.0,
            min(area.width() / 2 - side, area.height() / 2 - self._pole_room(priorities)),
        )
        # Primer sites run on rings outside the features, which take that room from them.
        primer_lanes = self._primer_lanes(
            [top_strand_extent(m.location, length) for m in self.primer_sites],
            2 * length / (2 * math.pi * r_out),
        )
        primer_band = (max((lane for _, lane in primer_lanes), default=-1) + 1) * _PRIMER_LANE_STEP
        if primer_band:
            primer_band += 3
            r_out = max(30.0, r_out - primer_band)
        self._tip_radius = r_out + primer_band + 4

        lane_width = min(_LANE_WIDTH, max(7.0, r_out * 0.082))
        bases_per_pixel = length / (2 * math.pi * r_out)
        extents = []
        for _, feature in self.items:
            start, end = top_strand_extent(feature.location, length)
            middle, half = (start + end) / 2, (end - start) / 2
            half = max(half, _MIN_FEATURE / 2 * bases_per_pixel)
            extents.append((middle - half, middle + half))
        lanes = pack_lanes(extents, period=length, max_lanes=_MAX_LANES)
        lane_count = max(lanes, default=0) + 1
        flare = _FLARE * lane_width / _LANE_WIDTH
        pitch = lane_width + 1.2 * flare + 3
        if lane_count * pitch > r_out * 0.5:
            shrink = r_out * 0.5 / (lane_count * pitch)
            lane_width, flare, pitch = lane_width * shrink, flare * shrink, pitch * shrink

        # Lane 0 lies on the backbone; features that overlap it stack inwards.
        half_lane = lane_width / 2 + flare if self.items else 5.0
        r_backbone = r_out - half_lane
        self._r_inner = r_backbone - (lane_count - 1) * pitch - half_lane
        self._r_outer = r_out
        radii = [r_backbone - lane * pitch for lane in lanes]

        self.backbone.addEllipse(center, r_backbone, r_backbone)
        # ORFs run on thin rings inside the features, the ticks inside them.
        orf_lanes = self._orf_lanes(2 * bases_per_pixel)
        for orf_index, lane in orf_lanes:
            radius = self._r_inner - 4 - lane * _ORF_LANE_STEP
            for start, end in _runs(self.orfs[orf_index].location.on_top_strand().segments, length):
                self.orf_paths.append(
                    (orf_index, _arc(center, radius, 360 * start / length, 360 * end / length))
                )
        tick_radius = self._r_inner - 2 - self._orf_band(orf_lanes)
        # Without ORFs each tick stands right inside what is drawn at its place.
        inner_edges = [
            (360 * start / length, 360 * end / length, radius - half_lane - 2)
            for (start, end), radius in zip(extents, radii, strict=True)
        ]
        outermost = r_backbone - 6
        self._build_ticks(tick_radius, None if orf_lanes else (inner_edges, outermost))
        self._build_title(tick_radius)

        self.fill_font.setPixelSize(
            max(1, round(min(self.font.pixelSize() * 0.9, lane_width * 0.68)))
        )
        self.fill_bold_font.setPixelSize(self.fill_font.pixelSize())
        self.fill_bold_metrics = QFontMetricsF(self.fill_bold_font)
        on_arc = self.fill_font.pixelSize() >= 9

        label_requests = []
        for ((index, feature), radius), priority in zip(
            zip(self.items, radii, strict=True), priorities, strict=True
        ):
            r0, r1 = radius - lane_width / 2, radius + lane_width / 2
            start, end, head = self._add_feature(index, feature, r0, r1, flare)
            if not feature.label or priority is None:
                continue
            angle = (start + end) / 2
            room = math.radians(end - start) * radius - head - 10
            if on_arc and self.fill_bold_metrics.horizontalAdvance(feature.label) <= room:
                # In the middle of the part behind the head. A feature on both strands
                # (strand None) has no head and stays where it is.
                strand = feature.location.strand
                if head and strand is not None:
                    angle -= math.copysign(math.degrees(head / radius) / 2, strand)
                self.labels.append(
                    _Label(
                        index,
                        feature.label,
                        QRectF(),
                        Qt.AlignmentFlag.AlignCenter,
                        on_fill=class_of(feature),
                        arc=(radius, angle),
                    )
                )
                continue
            tip = _polar(center, self._tip_radius, angle)
            label_requests.append(
                _LabelRequest(
                    angle,
                    tip,
                    feature.label,
                    priority,
                    feature_index=index,
                    stem=QLineF(_polar(center, r1, angle), tip),
                )
            )
        # A cut is a short line from the backbone outwards, its label at the end of it.
        # This runs for every cut shown, so it is _polar written out, sine and cosine
        # taken once for both ends, and it keeps no more than numbers for the labels:
        # of ten thousand cuts a few hundred get one (see _build_labels).
        x, y, tip_radius = center.x(), center.y(), self._tip_radius
        marks = self.cut_marks
        east: list[bool] = []
        sin, cos, radians = math.sin, math.cos, math.radians
        for cut in self.cuts:
            angle = 360 * cut.top / length
            sine, cosine = sin(radians(angle)), cos(radians(angle))
            marks.append(
                QLineF(
                    x + r_backbone * sine,
                    y - r_backbone * cosine,
                    x + tip_radius * sine,
                    y - tip_radius * cosine,
                )
            )
            east.append(sine >= 0)
        primer_requests = []
        for site_index, lane in primer_lanes:
            radius = r_out + 5 + lane * _PRIMER_LANE_STEP
            mark = self.primer_sites[site_index]
            angle = self._add_primer_arrow(site_index, mark, radius)
            tip = _polar(center, self._tip_radius, angle)
            primer_requests.append(
                _LabelRequest(
                    angle,
                    tip,
                    primer_site_label(mark),
                    (LABEL_PRIMER, 0.0, site_index),
                    primer_index=site_index,
                    stem=QLineF(_polar(center, radius + 1.5, angle), tip),
                )
            )
        self._build_labels(area, label_requests, east, primer_requests, self._tip_radius + 12)

    def _pole_room(self, priorities: list) -> float:
        """Height to keep free above and below the circle: labels that point at its top
        or bottom have to stand on top of each other."""
        length = self.length
        angles = [360 * cut.top / length for cut in self.cuts]
        for (_, feature), priority in zip(self.items, priorities, strict=True):
            if priority is not None:
                start, end = top_strand_extent(feature.location, length)
                angles.append(180 * (start + end) / length)
        counts = [0, 0, 0, 0]  # right and left of the top, right and left of the bottom
        for angle in angles:
            angle %= 360
            if angle < 14:
                counts[0] += 1
            elif angle >= 346:
                counts[1] += 1
            elif 166 <= angle < 194:
                counts[2 if angle < 180 else 3] += 1
        return self.metrics.height() * min(max(0.6 * max(counts), 1.2), 4.5) + 16

    def _add_primer_arrow(self, site_index: int, mark: PrimerSite, radius: float) -> float:
        """An arc along the annealed part with a barb at the 3' end; returns its middle."""
        length = self.length
        center = self.center
        runs = _runs(mark.location.on_top_strand().segments, length)
        barb = math.degrees(5 / radius)
        for start, end in runs:
            a0, a1 = 360 * start / length, 360 * end / length
            self.primer_paths.append((site_index, "shaft", _arc(center, radius, a0, a1)))
        forward = mark.site.strand is Strand.FORWARD
        tip = 360 * (runs[-1][1] if forward else runs[0][0]) / length
        back = tip - barb if forward else tip + barb
        head = QPainterPath()
        head.moveTo(_polar(center, radius - 3, back))
        head.lineTo(_polar(center, radius, tip))
        head.lineTo(_polar(center, radius + 3, back))
        self.primer_paths.append((site_index, "head", head))
        first, last = runs[0][0], runs[-1][1]
        return 360 * ((first + last) / 2) / length

    def _add_feature(
        self, index: int, feature: Feature, r0: float, r1: float, flare: float
    ) -> tuple[float, float, float]:
        """Add the shape of one feature; returns from where to where its longest part
        runs, in degrees, and the length of its head in pixels."""
        length = self.length
        center = self.center
        r_mid = (r0 + r1) / 2
        strand = feature.location.strand
        pointed = has_direction(feature.type, strand)
        runs = _runs(feature.location.on_top_strand().segments, length)
        min_sweep = math.degrees(_MIN_FEATURE / r_mid)
        head_length = (r1 - r0) / 2 + flare + 2
        max_head = math.degrees(head_length / r_mid)

        path = QPainterPath()
        path.setFillRule(Qt.FillRule.WindingFill)
        for position, (start, end) in enumerate(runs):
            a0 = 360 * start / length
            a1 = 360 * end / length
            if a1 - a0 < min_sweep:
                middle = (a0 + a1) / 2
                a0, a1 = middle - min_sweep / 2, middle + min_sweep / 2
            head = 0
            if end > start and pointed:
                if strand is Strand.FORWARD and position == len(runs) - 1:
                    head = 1
                elif strand is Strand.REVERSE and position == 0:
                    head = -1
            head_angle = min(max_head, (a1 - a0) * 0.8)
            stand_out = flare * min(1.0, (a1 - a0) / max_head)
            path.addPath(_sector(center, r0, r1, a0, a1, head, head_angle, stand_out))

            if position + 1 < len(runs):
                gap_end = runs[position + 1][0]
                while gap_end < end:
                    gap_end += length  # the next part lies beyond the origin
                if 0 < gap_end - end < length:
                    gap = _arc(center, r_mid, 360 * end / length, 360 * gap_end / length)
                    self.connectors.append((index, gap))

        longest = max(runs, key=lambda run: run[1] - run[0])
        begin, finish = 360 * longest[0] / length, 360 * longest[1] / length
        anchor = _polar(center, r_mid, (begin + finish) / 2)
        self.shapes.append(_Shape(index, class_of(feature), path, anchor))
        return begin, finish, head_length if pointed else 0.0

    def _build_ticks(
        self,
        radius: float,
        edges: tuple[list[tuple[float, float, float]], float] | None,
    ) -> None:
        """Ticks pointing inwards from ``radius``, with the position written inside.

        ``edges`` lists where something is drawn, as ``(from, to, inner radius)``, and the
        radius of a tick where nothing is; with it the ticks move out as far as they can.

        On a small circle, or one whose rings of features and ORFs leave little space
        inside, only the ticks themselves are drawn.
        """
        length = self.length
        metrics = self.small_metrics
        show_numbers = radius > 55
        target = int(2 * math.pi * radius / 80)
        # A dozen at most round a circle seen whole. A larger one (zoom) is seen in
        # slices, each of which needs numbers of its own.
        if radius <= 400:
            target = max(4, min(12, target))
        for value in tick_values(length, nice_step(length, target), circular=True):
            angle = 360 * (value - 0.5) / length
            text = str(value)
            width = metrics.horizontalAdvance(text)
            outer = radius
            if edges is not None:
                spans, outermost = edges
                pad = math.degrees((width / 2 + 3) / max(radius, 1.0)) if show_numbers else 0.0
                outer = min(
                    (
                        inner
                        for start, end, inner in spans
                        if any(start - pad <= angle + turn <= end + pad for turn in (-360, 0, 360))
                    ),
                    default=outermost,
                )
            line = QLineF(_polar(self.center, outer, angle), _polar(self.center, outer - 5, angle))
            rect = None
            if show_numbers:
                height = metrics.height()
                radians = math.radians(angle)
                # Push the text inwards until its nearest edge clears the tick.
                reach = width / 2 * abs(math.sin(radians)) + height / 2 * abs(math.cos(radians))
                middle = _polar(self.center, outer - 9 - reach, angle)
                rect = QRectF(middle.x() - width / 2, middle.y() - height / 2, width, height)
            self.ticks.append(_Tick(line, text, rect))

    def _caption_clearance(self, line_height: float) -> float | None:
        """How far from the middle the nearest position number beside the caption is.

        Only the numbers that fall in the two lines of the caption get in its way; the
        ones above and below it do not, and then there is nothing to clear.
        """
        center = self.center
        band_top, band_bottom = center.y() - line_height, center.y() + line_height
        clearances = []
        for tick in self.ticks:
            rect = tick.rect
            if rect is None or rect.bottom() < band_top or rect.top() > band_bottom:
                continue
            if rect.center().x() < center.x():
                clearances.append(center.x() - rect.right())
            else:
                clearances.append(rect.left() - center.x())
        return min(clearances) if clearances else None

    def _build_title(self, radius: float) -> None:
        """Name and length in the middle of the circle, as far as they fit.

        Neither line is written cut short: half a name and half a length tell the
        reader nothing, and the header above the map carries both anyway.
        """
        center = self.center
        line_height = self.metrics.height()
        length = self.length_text()
        name = self.record.name
        # A line is written whole or not at all. Where only one fits it is the length,
        # which is short and always says something; the name stands in the header.
        for font in (self.title_font, self.bold_font):
            metrics = QFontMetricsF(font)
            height = metrics.height()
            width = caption_width(radius, height, clearance=self._caption_clearance(height))
            show_name = width >= metrics.horizontalAdvance(name)
            if show_name:
                name_font = font
                break
        show_length = width >= self.metrics.horizontalAdvance(length)
        left = center.x() - width / 2
        # One line alone sits in the middle; two share it.
        top = center.y() - ((height if show_name else 0) + (line_height if show_length else 0)) / 2
        if show_name:
            self.texts.append(_Text("title", QRectF(left, top, width, height), name, name_font))
            top += height
        if show_length:
            rect = QRectF(left, top, width, line_height)
            self.texts.append(_Text("length", rect, length, self.font))

    def _build_labels(
        self,
        area: QRectF,
        features: list[_LabelRequest],
        cuts_east: list[bool],
        primers: list[_LabelRequest],
        label_radius: float,
    ) -> None:
        """Place labels left and right of the circle, like the labels of a pie chart.

        The requests of the features and primer sites are given, and for each cut
        whether it lies on the right; a cut gets its request only when it is a candidate
        for a label (:meth:`_cut_request`).

        A crowd of labels moves apart both ways from the place it points at, and a label
        that ends up far from there moves outwards, so that its leader does not run
        through the circle.
        """
        line_height = self.metrics.height()
        center = self.center
        top = area.top() + line_height / 2 + 2
        bottom = area.bottom() - line_height / 2 - 2
        capacity = max(0, int((bottom - top) // line_height) + 1)

        def desired_y(request: _LabelRequest) -> float:
            y = center.y() - label_radius * math.cos(math.radians(request.angle))
            return min(max(y, top), bottom)

        counts = self._cut_counts
        cuts = self.cuts
        for side in (1, -1):
            east = side > 0
            # In the order features, cuts, primer sites, which decides between labels
            # that want the same line.
            group = [r for r in features if r.east == east]
            side_primers = [r for r in primers if r.east == east]
            side_cuts = [index for index, right in enumerate(cuts_east) if right == east]
            # A label that says next to nothing takes a free line or none: it moves nobody.
            extra = [r for r in (*group, *side_primers) if r.priority[0] >= LABEL_PLAIN]
            group = [r for r in group if r.priority[0] < LABEL_PLAIN]
            side_primers = [r for r in side_primers if r.priority[0] < LABEL_PLAIN]
            if len(group) + len(side_cuts) + len(side_primers) > capacity:
                # Not enough room: features keep their labels, the longest first, then
                # the enzymes that cut least often. The same as sorting all by priority
                # and taking the first ones; priorities differ, and only the first cuts
                # by their own order (that of cut_priority) can be among them.
                side_cuts = heapq.nsmallest(
                    capacity, side_cuts, key=lambda i: (counts[cuts[i].enzyme.name], i)
                )
                candidates = [*group, *map(self._cut_request, side_cuts), *side_primers]
                group = heapq.nsmallest(capacity, candidates, key=_PRIORITY)
            else:
                group = [*group, *map(self._cut_request, side_cuts), *side_primers]
            group.sort(key=desired_y)
            positions = spread_around([desired_y(r) for r in group], line_height, top, bottom)
            extra.sort(key=lambda r: r.priority)
            places = fill_gaps(positions, [desired_y(r) for r in extra], line_height)
            for request, y in (
                *zip(group, positions, strict=True),
                *zip(extra, places, strict=True),
            ):
                if y is not None:
                    self._place_label(area, request, side, y, label_radius)

    def _cut_request(self, cut_index: int) -> _LabelRequest:
        """The request of a cut for its label, at the end of its mark."""
        angle = 360 * self.cuts[cut_index].top / self.length
        return _LabelRequest(
            angle,
            _polar(self.center, self._tip_radius, angle),
            self.cut_text(self.cuts[cut_index]),
            self.cut_priority(cut_index),
            cut_index=cut_index,
        )

    def _place_label(
        self, area: QRectF, request: _LabelRequest, side: int, y: float, label_radius: float
    ) -> None:
        center = self.center
        line_height = self.metrics.height()
        dy = y - center.y()
        dx = math.sqrt(label_radius**2 - dy**2) if abs(dy) < label_radius else 0.0
        tip_x = abs(request.tip.x() - center.x())
        x = max(dx, tip_x + 8)
        # On the outer side of the tangent at the tip, a leader stays clear of the circle.
        sine = abs(math.sin(math.radians(request.angle)))
        if sine > 0.1:
            cosine = math.cos(math.radians(request.angle))
            clear = tip_x + (y - request.tip.y()) * cosine / sine
            x = max(x, min(clear, dx + 70, area.width() / 2 - 70))
        if side > 0:
            edge = center.x() + x + 5
            available = area.right() - 4 - edge
        else:
            edge = center.x() - x - 5
            available = edge - area.left() - 4
        if available < 28:
            return
        # Measured in bold, because the label of the selected item is bold.
        is_feature = request.feature_index is not None
        bold = self.bold_metrics if is_feature else self.cut_bold_metrics
        text = bold.elidedText(request.text, Qt.TextElideMode.ElideRight, available)
        width = bold.horizontalAdvance(text)
        left = edge if side > 0 else edge - width
        align = Qt.AlignmentFlag.AlignLeft if side > 0 else Qt.AlignmentFlag.AlignRight
        self.labels.append(
            _Label(
                request.feature_index,
                text,
                QRectF(left, y - line_height / 2, width, line_height),
                align | Qt.AlignmentFlag.AlignVCenter,
                leader=QLineF(request.tip, QPointF(edge - 3 * side, y)),
                cut_index=request.cut_index,
                primer_index=request.primer_index,
                stem=request.stem,
            )
        )

    def selection_path(self, location: Location) -> QPainterPath:
        path = QPainterPath()
        path.setFillRule(Qt.FillRule.WindingFill)
        r_in, r_out = self._r_inner - 5, self._r_outer + 5
        min_sweep = math.degrees(1.5 / ((r_in + r_out) / 2))
        for start, end in _runs(location.on_top_strand().segments, self.length):
            a0 = angle_at_base(start, self.length)
            a1 = angle_at_base(end, self.length)
            if a1 - a0 < min_sweep:
                middle = (a0 + a1) / 2
                a0, a1 = middle - min_sweep / 2, middle + min_sweep / 2
            path.addPath(_sector(self.center, r_in, r_out, a0, a1, 0, 0))
        return path

    def _middle_radius(self) -> float:
        return (self._r_inner + self._r_outer) / 2

    def point_at(self, position: int) -> QPointF:
        return _polar(self.center, self._middle_radius(), angle_at_base(position, self.length))

    def angle_at(self, point: QPointF) -> float | None:
        """Degrees clockwise from twelve o'clock, or ``None`` at the very middle."""
        dx, dy = point.x() - self.center.x(), point.y() - self.center.y()
        if math.hypot(dx, dy) < 4:
            return None
        return math.degrees(math.atan2(dx, -dy)) % 360

    def position_at(self, point: QPointF) -> int | None:
        angle = self.angle_at(point)
        return None if angle is None else base_at_angle(angle, self.length)

    def bases_per_pixel(self) -> float:
        return self.length / (2 * math.pi * max(self._middle_radius(), 1.0))


@dataclass
class _Piece:
    """A stretch of a feature on the linear map. A feature that runs across the origin
    has two: one at the right end of the map and one at the left."""

    feature_index: int
    feature: Feature
    boxes: list[tuple[float, float]]
    heads: list[int]
    label: str = ""

    @property
    def widest(self) -> tuple[float, float]:
        return max(self.boxes, key=lambda box: box[1] - box[0])


@dataclass
class _Flag:
    """A label that would like to stand above the linear map, on a pole at ``x``."""

    x: float
    foot: float  # where the pole begins, counted from the backbone
    text: str
    width: float
    priority: tuple
    feature_index: int | None = None
    cut_index: int | None = None


# How far beside the ends of a linear map a drag still counts, in pixels.
_LINEAR_REACH = 8


class _LinearScene(_Scene):
    """Features lie on the line, those that overlap them below it; the labels of what is
    too short to carry its own, and of the cut sites, stand like flags above it."""

    def _build(self, area: QRectF) -> None:
        length = self.length
        line_height = self.metrics.height()
        self._x0 = area.left() + 30
        self._scale = max(area.width() - 60, 10) / length
        lane_height = max(_LANE_WIDTH, line_height + 2)
        half_lane = lane_height / 2 + _FLARE
        pitch = lane_height + 2 * _FLARE + 2

        priorities = dict(
            zip((index for index, _ in self.items), self.feature_priorities(), strict=True)
        )
        pieces: list[_Piece] = []
        for index, feature in self.items:
            pieces += self._pieces(index, feature)
        lanes = pack_lanes(
            [(min(b[0] for b in p.boxes), max(b[1] for b in p.boxes)) for p in pieces],
            max_lanes=_MAX_LINEAR_LANES,
        )
        lane_count = max(lanes, default=0) + 1
        above = half_lane if pieces else 5.0  # what is drawn above the backbone, and below
        below = above + (lane_count - 1) * pitch

        # What finds no room for its label on itself asks for a flag.
        flags: list[_Flag] = []
        inside: list[_Piece] = []
        for piece, lane in zip(pieces, lanes, strict=True):
            priority = priorities[piece.feature_index]
            if not piece.label or priority is None:
                continue
            left, right = piece.widest
            head = half_lane if any(piece.heads) else 0.0
            if self.fill_bold_metrics.horizontalAdvance(piece.label) + 10 + head <= right - left:
                inside.append(piece)
                continue
            # Measured in bold, because the label of the selected feature is bold.
            bold = self.bold_metrics
            text = bold.elidedText(piece.label, Qt.TextElideMode.ElideRight, _MAX_FLAG_WIDTH)
            foot = lane * pitch - lane_height / 2
            flags.append(
                _Flag(
                    (left + right) / 2,
                    foot,
                    text,
                    bold.horizontalAdvance(text),
                    priority,
                    feature_index=piece.feature_index,
                )
            )
        # There may be thousands of cuts; no map has room for more labels than this.
        wanted = sorted(range(len(self.cuts)), key=self.cut_priority)[:_LABEL_TRIES]
        for cut_index in wanted:
            cut = self.cuts[cut_index]
            text = self.cut_text(cut)
            flags.append(
                _Flag(
                    self._x(cut.top),
                    -above - 4,
                    text,
                    self.cut_bold_metrics.horizontalAdvance(text),
                    self.cut_priority(cut_index),
                    cut_index=cut_index,
                )
            )

        tick_height = 5 + 3 + self.small_metrics.height()
        orf_lanes = self._orf_lanes(8.0 / self._scale)
        orf_band = self._orf_band(orf_lanes)
        # Primer sites run as arrows under the ORFs, each with its name to the right.
        primer_row = self.small_metrics.height() + 2
        primer_extents = []
        for mark in self.primer_sites:
            left, right = top_strand_extent(mark.location, length)
            label = self.small_metrics.horizontalAdvance(primer_site_label(mark)) + 4
            primer_extents.append((self._x(left), self._x(right) + label))
        primer_lanes = self._primer_lanes(primer_extents, 8.0)
        primer_count = max((lane for _, lane in primer_lanes), default=-1) + 1
        primer_band = primer_count * primer_row + (4 if primer_count else 0)
        title_height = self.title_metrics.height() + 10
        drawn = title_height + above + below + 6 + tick_height + orf_band + primer_band

        row_height = line_height
        rows = int(max(0.0, area.height() - 8 - drawn - 10) // row_height)
        places = flag_rows(
            [(flag.x, flag.width, flag.priority) for flag in flags],
            rows=min(rows, _MAX_FLAG_ROWS),
            right=area.right() - 2,
            tries=_LABEL_TRIES,
        )
        used_rows = max((place[0] for place in places if place is not None), default=-1) + 1
        flag_band = used_rows * row_height + (10 if used_rows else 0)

        top = max(area.top() + 4, area.center().y() - (drawn + flag_band) / 2)
        backbone_y = top + title_height + flag_band + above
        self._top = backbone_y - above
        self._bottom = backbone_y + below
        self._build_title(area, top)
        self.backbone.moveTo(self._x(0), backbone_y)
        self.backbone.lineTo(self._x(length), backbone_y)

        # ORFs run as thin lines under the position numbers.
        ruler_y = self._bottom + 6
        for orf_index, lane in orf_lanes:
            y = ruler_y + tick_height + 4 + lane * _ORF_LANE_STEP
            for segment in self.orfs[orf_index].location.on_top_strand().segments:
                path = QPainterPath()
                path.moveTo(self._x(segment.start), y)
                path.lineTo(self._x(segment.end), y)
                self.orf_paths.append((orf_index, path))
        primers_top = ruler_y + tick_height + orf_band + 4
        for site_index, lane in primer_lanes:
            y = primers_top + lane * primer_row + primer_row / 2
            self._add_primer_arrow(site_index, y, primer_extents[site_index][1], area)
        self._build_ticks(ruler_y)

        mark_top = self._top - 4
        for cut in self.cuts:
            x = self._x(cut.top)
            self.cut_marks.append(QLineF(x, backbone_y, x, mark_top))
        for piece, lane in zip(pieces, lanes, strict=True):
            y = backbone_y + lane * pitch
            self._add_piece(piece, y - lane_height / 2, y + lane_height / 2)
            if piece in inside:
                left, right = piece.widest
                # In the middle of the part behind the head.
                shift = half_lane / 2 * -sum(piece.heads)
                self.labels.append(
                    _Label(
                        piece.feature_index,
                        piece.label,
                        QRectF(left + shift, y - lane_height / 2, right - left, lane_height),
                        Qt.AlignmentFlag.AlignCenter,
                        on_fill=class_of(piece.feature),
                    )
                )
        for flag, place in zip(flags, places, strict=True):
            if place is None:
                continue
            row, side = place
            y = self._top - 10 - (row + 1) * row_height
            left = flag.x + 4 if side > 0 else flag.x - 4 - flag.width
            align = Qt.AlignmentFlag.AlignLeft if side > 0 else Qt.AlignmentFlag.AlignRight
            self.labels.append(
                _Label(
                    flag.feature_index,
                    flag.text,
                    QRectF(left, y, flag.width, row_height),
                    align | Qt.AlignmentFlag.AlignVCenter,
                    leader=QLineF(flag.x, backbone_y + flag.foot, flag.x, y + 2),
                    cut_index=flag.cut_index,
                )
            )

    def _add_primer_arrow(
        self, site_index: int, mark_y: float, label_right: float, area: QRectF
    ) -> None:
        mark = self.primer_sites[site_index]
        segments = mark.location.on_top_strand().segments
        for segment in segments:
            path = QPainterPath()
            path.moveTo(self._x(segment.start), mark_y)
            path.lineTo(self._x(segment.end), mark_y)
            self.primer_paths.append((site_index, "shaft", path))
        forward = mark.site.strand is Strand.FORWARD
        tip = self._x(segments[-1].end if forward else segments[0].start)
        back = tip - 5 if forward else tip + 5
        head = QPainterPath()
        head.moveTo(back, mark_y - 3)
        head.lineTo(tip, mark_y)
        head.lineTo(back, mark_y + 3)
        self.primer_paths.append((site_index, "head", head))
        # The name after the rightmost stretch (a site across the origin has two).
        right = max(self._x(segment.end) for segment in segments)
        width = label_right - right - 4
        height = self.small_metrics.height()
        if width > 0 and right + 4 + width <= area.right():
            self.labels.append(
                _Label(
                    None,
                    primer_site_label(mark),
                    QRectF(right + 4, mark_y - height / 2, width, height),
                    Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                    primer_index=site_index,
                )
            )

    def _x(self, position: float) -> float:
        return self._x0 + position * self._scale

    def _box(self, segment: Segment) -> tuple[float, float]:
        """Left and right edge of a segment, wide enough to be seen."""
        left, right = self._x(segment.start), self._x(segment.end)
        if right - left < _MIN_FEATURE:
            middle = (left + right) / 2
            left, right = middle - _MIN_FEATURE / 2, middle + _MIN_FEATURE / 2
        return left, right

    def _pieces(self, index: int, feature: Feature) -> list[_Piece]:
        """Split a feature where it passes the origin; the longest piece gets the label."""
        segments = feature.location.on_top_strand().segments
        strand = feature.location.strand
        groups: list[list[Segment]] = [[]]
        for segment in segments:
            if groups[-1] and segment.start < groups[-1][-1].start:
                groups.append([])
            groups[-1].append(segment)

        pieces = []
        for position, group in enumerate(groups):
            heads = [0] * len(group)
            if not has_direction(feature.type, strand):
                pass
            elif strand is Strand.FORWARD and position == len(groups) - 1 and group[-1].length:
                heads[-1] = 1
            elif strand is Strand.REVERSE and position == 0 and group[0].length:
                heads[0] = -1
            pieces.append(_Piece(index, feature, [self._box(s) for s in group], heads))
        longest = max(pieces, key=lambda piece: max(box[1] - box[0] for box in piece.boxes))
        longest.label = feature.label
        return pieces

    def _add_piece(self, piece: _Piece, y0: float, y1: float) -> None:
        y_mid = (y0 + y1) / 2
        path = QPainterPath()
        path.setFillRule(Qt.FillRule.WindingFill)
        for position, ((left, right), head) in enumerate(
            zip(piece.boxes, piece.heads, strict=True)
        ):
            path.addPath(_arrow_box(left, right, y0, y1, head))
            if position + 1 < len(piece.boxes):
                next_left = piece.boxes[position + 1][0]
                if next_left > right:
                    connector = QPainterPath()
                    connector.moveTo(right, y_mid)
                    connector.lineTo(next_left, y_mid)
                    self.connectors.append((piece.feature_index, connector))

        left, right = piece.widest
        anchor = QPointF((left + right) / 2, y_mid)
        self.shapes.append(_Shape(piece.feature_index, class_of(piece.feature), path, anchor))

    def _build_ticks(self, ruler_y: float) -> None:
        length = self.length
        metrics = self.small_metrics
        self.ruler = QLineF(self._x(0), ruler_y, self._x(length), ruler_y)
        target = max(2, int(length * self._scale / 100))  # one per 100 px or more
        last_right = -math.inf
        for value in tick_values(length, nice_step(length, target), circular=False):
            x = self._x(value - 0.5)
            text = str(value)
            width = metrics.horizontalAdvance(text)
            rect: QRectF | None = QRectF(x - width / 2, ruler_y + 8, width, metrics.height())
            if rect.left() < last_right + 6:
                rect = None
            else:
                last_right = rect.right()
            self.ticks.append(_Tick(QLineF(x, ruler_y, x, ruler_y + 5), text, rect))

    def _build_title(self, area: QRectF, top: float) -> None:
        height = self.title_metrics.height()
        length_text = self.length_text()
        length_width = self.metrics.horizontalAdvance(length_text)
        name = self.title_metrics.elidedText(
            self.record.name, Qt.TextElideMode.ElideMiddle, area.width() - 80 - length_width
        )
        name_width = self.title_metrics.horizontalAdvance(name)
        x = area.center().x() - (name_width + 10 + length_width) / 2
        name_rect = QRectF(x, top, name_width + 1, height)
        self.texts.append(_Text("title", name_rect, name, self.title_font))
        length_rect = QRectF(x + name_width + 10, top + 1, length_width + 1, height)
        self.texts.append(_Text("length", length_rect, length_text, self.font))

    def point_at(self, position: int) -> QPointF:
        return QPointF(self._x(position), (self._top + self._bottom) / 2)

    def position_at(self, point: QPointF) -> int | None:
        if not self._x(0) - _LINEAR_REACH <= point.x() <= self._x(self.length) + _LINEAR_REACH:
            return None
        return max(0, min(self.length, round((point.x() - self._x0) / self._scale)))

    def bases_per_pixel(self) -> float:
        return 1 / self._scale

    def selection_path(self, location: Location) -> QPainterPath:
        path = QPainterPath()
        path.setFillRule(Qt.FillRule.WindingFill)
        top = self._top - 4
        for segment in location.on_top_strand().segments:
            left, right = self._x(segment.start), self._x(segment.end)
            if right - left < 1.5:
                middle = (left + right) / 2
                left, right = middle - 0.75, middle + 0.75
            path.addRect(QRectF(left, top, right - left, self._bottom + 4 - top))
        return path


# --------------------------------------------------------------------------- geometry


def _polar(center: QPointF, radius: float, angle: float) -> QPointF:
    """Point at ``angle`` degrees clockwise from twelve o'clock."""
    radians = math.radians(angle)
    return QPointF(center.x() + radius * math.sin(radians), center.y() - radius * math.cos(radians))


def _circle_rect(center: QPointF, radius: float) -> QRectF:
    return QRectF(center.x() - radius, center.y() - radius, 2 * radius, 2 * radius)


def _sector(
    center: QPointF,
    r_in: float,
    r_out: float,
    a0: float,
    a1: float,
    head: int,
    head_angle: float,
    flare: float = 0.0,
) -> QPainterPath:
    """Ring segment from ``a0`` to ``a1`` (degrees clockwise from twelve o'clock).

    ``head`` puts an arrow head at the end (1) or at the start (-1), which stands out by
    ``flare`` on both sides. Qt measures angles anticlockwise from three o'clock, hence
    ``90 - angle`` and the negated sweeps.
    """
    outer = _circle_rect(center, r_out)
    inner = _circle_rect(center, r_in)
    r_mid = (r_in + r_out) / 2
    path = QPainterPath()
    if head > 0:
        body_end = a1 - head_angle
        path.moveTo(_polar(center, r_out, a0))
        path.arcTo(outer, 90 - a0, -(body_end - a0))
        path.lineTo(_polar(center, r_out + flare, body_end))
        path.lineTo(_polar(center, r_mid, a1))
        path.lineTo(_polar(center, r_in - flare, body_end))
        path.lineTo(_polar(center, r_in, body_end))
        path.arcTo(inner, 90 - body_end, body_end - a0)
    elif head < 0:
        body_start = a0 + head_angle
        path.moveTo(_polar(center, r_mid, a0))
        path.lineTo(_polar(center, r_out + flare, body_start))
        path.lineTo(_polar(center, r_out, body_start))
        path.arcTo(outer, 90 - body_start, -(a1 - body_start))
        path.lineTo(_polar(center, r_in, a1))
        path.arcTo(inner, 90 - a1, a1 - body_start)
        path.lineTo(_polar(center, r_in - flare, body_start))
    else:
        path.moveTo(_polar(center, r_out, a0))
        path.arcTo(outer, 90 - a0, -(a1 - a0))
        path.lineTo(_polar(center, r_in, a1))
        path.arcTo(inner, 90 - a1, a1 - a0)
    path.closeSubpath()
    return path


def _arc(center: QPointF, radius: float, a0: float, a1: float) -> QPainterPath:
    path = QPainterPath()
    path.moveTo(_polar(center, radius, a0))
    path.arcTo(_circle_rect(center, radius), 90 - a0, -(a1 - a0))
    return path


def _arrow_box(left: float, right: float, top: float, bottom: float, head: int) -> QPainterPath:
    path = QPainterPath()
    middle = (top + bottom) / 2
    full = (bottom - top) / 2 + _FLARE + 1
    tip = min(full, (right - left) * 0.8)
    flare = _FLARE * tip / full
    if head:
        # From the tip to the end of the body, for both directions.
        point, neck, end = (right, right - tip, left) if head > 0 else (left, left + tip, right)
        path.moveTo(point, middle)
        path.lineTo(neck, top - flare)
        path.lineTo(neck, top)
        path.lineTo(end, top)
        path.lineTo(end, bottom)
        path.lineTo(neck, bottom)
        path.lineTo(neck, bottom + flare)
        path.closeSubpath()
    else:
        radius = min(2.0, (right - left) / 2)
        path.addRoundedRect(QRectF(left, top, right - left, bottom - top), radius, radius)
    return path


def _runs(segments: tuple[Segment, ...], length: int) -> list[tuple[int, int]]:
    """Join segments that touch, including across the origin, into gap-free stretches.

    Returns ``(start, end)`` pairs in top-strand order; ``end`` exceeds ``length`` for a
    stretch that crosses the origin.
    """
    runs: list[tuple[int, int]] = []
    for segment in segments:
        if runs and segment.length > 0:
            start, end = runs[-1]
            if end > start and segment.start == end % length:
                runs[-1] = (start, end + segment.length)
                continue
        runs.append((segment.start, segment.end))
    return runs


# --------------------------------------------------------------------------- painting


def _build_scene(
    record: SequenceRecord,
    mode: MapMode,
    area: QRectF,
    font: QFont,
    cuts: tuple[CutSite, ...] = (),
    orfs: tuple[Orf, ...] = (),
    primer_sites: tuple[PrimerSite, ...] = (),
) -> _Scene:
    if mode is MapMode.CIRCULAR:
        return _CircularScene(record, area, font, cuts, orfs, primer_sites)
    return _LinearScene(record, area, font, cuts, orfs, primer_sites)


def _elements(scene: _Scene, theme: Theme, selection: Selection | None) -> tuple[MapElement, ...]:
    """What the map of a scene consists of, the first one at the bottom."""
    selected_index = selection.feature_index if selection else None
    selected_location = selection.location if selection else None
    # A site, an ORF or a cut counts as selected where its stretch is, unless a feature is.
    selected_stretch = selected_location if selected_index is None else None
    selected_cuts = scene.cuts_at(selected_stretch)

    key = _Keys()
    cut_groups = scene.cut_groups
    elements: list[MapElement] = []
    add = elements.append

    def label_group(label: _Label) -> tuple[MapRole, str]:
        if label.cut_index is not None:
            return MapRole.ENZYME, cut_groups[label.cut_index]
        if label.primer_index is not None:
            return MapRole.PRIMER, f"primer:{label.primer_index}"
        return MapRole.FEATURE, f"feature:{label.feature_index}"

    def color_of_line(label: _Label) -> QColor:
        if label.feature_index is None:
            return theme.muted
        return theme.leader(class_of(scene.record.features[label.feature_index]))

    if selected_location is not None:
        path = scene.selection_path(selected_location)
        # The faint fill alone gets lost in light mode; an opaque outline keeps the range.
        outline = QColor(theme.selection)
        outline.setAlphaF(1.0)
        add(
            PathElement("selection", MapRole.SELECTION, "selection", path, theme.selection, outline)
        )

    add(
        PathElement(
            "backbone", MapRole.BACKBONE, "backbone", scene.backbone, None, theme.muted, 2.4
        )
    )
    if scene.ruler is not None:
        add(LineElement("ruler", MapRole.SCALE, "ruler", scene.ruler, theme.axis))
    for tick in scene.ticks:
        group = f"tick:{tick.text}"
        add(LineElement(f"{group}:mark", MapRole.SCALE, group, tick.line, theme.axis))
    for tick in scene.ticks:
        if tick.rect is not None:
            group = f"tick:{tick.text}"
            add(
                TextElement(
                    f"{group}:number",
                    MapRole.SCALE,
                    group,
                    tick.text,
                    tick.rect,
                    Qt.AlignmentFlag.AlignCenter,
                    scene.small_font,
                    theme.muted,
                )
            )

    for index, path in scene.connectors:
        group = f"feature:{index}"
        name = key(f"{group}:connector")
        color = theme.leader(class_of(scene.record.features[index]))
        add(PathElement(name, MapRole.FEATURE, group, path, None, color, 1.3))

    for index, path in scene.orf_paths:
        selected = scene.orfs[index].location == selected_stretch
        group = f"orf:{index}"
        color, width = (theme.ink, 2.5) if selected else (theme.muted, 1.6)
        add(PathElement(key(f"{group}:line"), MapRole.ORF, group, path, None, color, width))
    # Everything that leads to a label lies under the features, so that it never hides one.
    pens = {
        True: (theme.muted, Qt.PenStyle.DashLine),  # blocked by methylation
        False: (theme.secondary_ink, Qt.PenStyle.SolidLine),
    }
    enzyme = MapRole.ENZYME
    for mark, cut, group in zip(scene.cut_marks, scene.cuts, cut_groups, strict=True):
        color, style = pens[cut.is_blocked]
        add(LineElement(f"{group}:mark", enzyme, group, mark, color, 1.0, style))
    for label in scene.labels:
        role, group = label_group(label)
        if label.stem is not None:
            color = color_of_line(label)
            add(LineElement(f"{group}:stem", role, group, label.stem, color, 1.0))
        if label.leader is not None:
            color = color_of_line(label)
            add(LineElement(f"{group}:leader", role, group, label.leader, color, 1.0))

    for index, part, path in scene.primer_paths:
        selected = scene.primer_sites[index].location == selected_stretch
        group = f"primer:{index}"
        name, width = key(f"{group}:{part}"), 2.4 if selected else 1.4
        add(PathElement(name, MapRole.PRIMER, group, path, None, theme.ink, width))

    for shape in scene.shapes:
        group = f"feature:{shape.feature_index}"
        name, fill = key(f"{group}:shape"), theme.fill(shape.feature_class)
        edge = theme.edge(shape.feature_class)
        add(PathElement(name, MapRole.FEATURE, group, shape.path, fill, edge, 1.0))
    for shape in scene.shapes:
        if shape.feature_index == selected_index:
            name = key(f"feature:{shape.feature_index}:selection")
            add(PathElement(name, MapRole.SELECTION, "selection", shape.path, None, theme.ink, 2.0))

    for label in scene.labels:
        role, group = label_group(label)
        fonts = (scene.cut_font, scene.cut_bold_font)
        if label.primer_index is not None:
            bold = scene.primer_sites[label.primer_index].location == selected_stretch
            color = theme.ink
        elif label.cut_index is not None:
            bold = label.cut_index in selected_cuts
            color = theme.ink if bold else theme.secondary_ink
            if scene.cuts[label.cut_index].is_blocked:
                color = theme.muted
        else:
            bold = label.feature_index is not None and label.feature_index == selected_index
            if label.on_fill:
                fonts, color = (
                    (scene.fill_font, scene.fill_bold_font),
                    theme.text_on_fill(label.on_fill),
                )
            else:
                fonts, color = (scene.font, scene.bold_font), theme.ink
        font = fonts[1] if bold else fonts[0]
        if label.arc is not None:
            radius, angle = label.arc
            center = scene.center
            add(
                ArcTextElement(
                    f"{group}:label", role, group, label.text, center, radius, angle, font, color
                )
            )
            continue
        add(
            TextElement(
                f"{group}:label",
                role,
                group,
                label.text,
                label.rect.adjusted(-1, 0, 1, 0),
                label.flags,
                font,
                color,
            )
        )

    for text in scene.texts:
        add(
            TextElement(
                text.key,
                MapRole.TITLE,
                text.key,
                text.text,
                text.rect,
                Qt.AlignmentFlag.AlignCenter,
                text.font,
                theme.ink if text.key == "title" else theme.secondary_ink,
            )
        )

    for entry in scene.legend:
        group = f"legend:{entry.feature_class.value}"
        swatch = QPainterPath()
        swatch.addRoundedRect(entry.swatch, 2, 2)
        fill = theme.fill(entry.feature_class)
        edge = theme.edge(entry.feature_class)
        add(PathElement(f"{group}:swatch", MapRole.LEGEND, group, swatch, fill, edge))
        add(
            TextElement(
                f"{group}:label",
                MapRole.LEGEND,
                group,
                entry.text,
                entry.rect,
                Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                scene.small_font,
                theme.secondary_ink,
            )
        )
    return tuple(elements)


def map_drawing(
    record: SequenceRecord,
    mode: MapMode,
    font: QFont,
    cuts: tuple[CutSite, ...] = (),
    orfs: tuple[Orf, ...] = (),
    primer_sites: tuple[PrimerSite, ...] = (),
    *,
    size: QSizeF | None = None,
    font_pixels: int | None = None,
) -> MapDrawing:
    """The map as it is exported and printed: nothing selected, and in the light theme on
    white, whatever the screen looks like.

    It is laid out for ``size`` with text of ``font_pixels``; without them it is what
    :func:`export_map` writes.
    """
    size = QSizeF(size if size is not None else _EXPORT_SIZES[mode.value])
    export_font = QFont(font)
    export_font.setPixelSize(font_pixels or _EXPORT_FONT_PIXELS)
    scene = _build_scene(
        record, mode, QRectF(QPointF(0, 0), size), export_font, cuts, orfs, primer_sites
    )
    theme = Theme.for_export()
    return MapDrawing(size, theme.surface, _elements(scene, theme, None))


def export_map(
    record: SequenceRecord,
    mode: MapMode,
    path: Path,
    font: QFont,
    cuts: tuple[CutSite, ...] = (),
    orfs: tuple[Orf, ...] = (),
    primer_sites: tuple[PrimerSite, ...] = (),
) -> None:
    """Write the map as PNG, SVG or PDF, chosen by the file suffix.

    Exports always use the light theme on white, whatever the screen looks like.

    Raises:
        ValueError: for an unknown suffix.
        OSError: if the file cannot be written.
    """
    if path.suffix.lower() not in EXPORT_SUFFIXES:
        raise ValueError(f"cannot export a map as {path.suffix.lower() or '(no suffix)'}")
    drawing = map_drawing(record, mode, font, cuts, orfs, primer_sites)
    export_drawing(
        path,
        drawing.size,
        record.name,
        drawing.background,
        lambda painter: paint_drawing(painter, drawing),
        what="a map",
    )


def print_map(
    record: SequenceRecord,
    mode: MapMode,
    printer: QPrinter,
    font: QFont,
    cuts: tuple[CutSite, ...] = (),
    orfs: tuple[Orf, ...] = (),
    primer_sites: tuple[PrimerSite, ...] = (),
) -> None:
    """Print the map on one page, as large as fits, in the light theme.

    Raises:
        OSError: if printing cannot be started.
    """
    drawing = map_drawing(record, mode, font, cuts, orfs, primer_sites)
    print_drawing(printer, drawing.size, lambda painter: paint_drawing(painter, drawing))


# --------------------------------------------------------------------------- widget


@dataclass
class _Drag:
    anchor: int
    sweep: float = 0.0
    last_angle: float | None = None


class MapWidget(QWidget):
    """Shows the map of a record and lets the user select features by clicking."""

    feature_activated = Signal(int)  # a feature was double-clicked
    #: A right-click asks for a menu at this global position, after it selected.
    context_requested = Signal(QPoint)

    def __init__(self, selection: Selection, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        keep_system_font(self)
        self._selection = selection
        self._record: SequenceRecord | None = None
        self._mode = MapMode.CIRCULAR
        self._cuts: tuple[CutSite, ...] = ()
        self._unlabelled_cuts = 0
        self._orfs: tuple[Orf, ...] = ()
        self._primer_sites: tuple[PrimerSite, ...] = ()
        self._scene: _Scene | None = None
        # The scene as it looks right now, and the colours it is drawn in.
        self._screen_drawing: MapDrawing | None = None
        self._screen_theme: Theme | None = None
        # A drag that selects bases: where it began, and for a circle how far it has
        # turned (degrees, clockwise positive) and the angle it was last at.
        self._drag: _Drag | None = None
        # The range the keyboard last made, as an anchor and a signed extent, with the
        # selection it gave; another selection starts over.
        self._key_span: tuple[int, int, Location] | None = None
        self.setMouseTracking(True)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self.setMinimumSize(220, 200)
        selection.changed.connect(self._repaint)

    # ------------------------------------------------------------------ public API

    @property
    def record(self) -> SequenceRecord | None:
        return self._record

    @property
    def mode(self) -> MapMode:
        return self._mode

    def set_record(
        self,
        record: SequenceRecord | None,
        *,
        cuts: Sequence[CutSite] = (),
        orfs: Sequence[Orf] = (),
        primer_sites: Sequence[PrimerSite] = (),
    ) -> None:
        """Show a record with the cut sites, ORFs and primer sites to draw on it (none if
        not given)."""
        self._record = record
        self._cuts = tuple(cuts)
        self._orfs = tuple(orfs)
        self._primer_sites = tuple(primer_sites)
        self._invalidate()

    def set_mode(self, mode: MapMode) -> None:
        if mode is not self._mode:
            self._mode = mode
            self._invalidate()

    @property
    def cut_sites(self) -> tuple[CutSite, ...]:
        return self._cuts

    def set_cut_sites(self, cuts: tuple[CutSite, ...] | list[CutSite]) -> None:
        """The cut sites to draw; they must belong to the record shown."""
        cuts = tuple(cuts)
        if cuts is not self._cuts and cuts != self._cuts:
            self._cuts = cuts
            self._invalidate()

    @property
    def orfs(self) -> tuple[Orf, ...]:
        return self._orfs

    def set_orfs(self, orfs: tuple[Orf, ...] | list[Orf]) -> None:
        """The ORFs to draw; they must belong to the record shown."""
        orfs = tuple(orfs)
        if orfs is not self._orfs and orfs != self._orfs:
            self._orfs = orfs
            self._invalidate()

    @property
    def primer_sites(self) -> tuple[PrimerSite, ...]:
        return self._primer_sites

    def set_primer_sites(self, sites: tuple[PrimerSite, ...] | list[PrimerSite]) -> None:
        """The primer binding sites to draw; they must belong to the record shown."""
        sites = tuple(sites)
        if sites != self._primer_sites:
            self._primer_sites = sites
            self._invalidate()

    def primer_site_at(self, point: QPointF) -> int | None:
        """Index into :attr:`primer_sites` of the arrow or name at a point, or ``None``."""
        scene = self._current_scene()
        if scene is None:
            return None
        for label in scene.labels:
            if label.primer_index is not None and label.rect.contains(point):
                return label.primer_index
        stroker = QPainterPathStroker()
        stroker.setWidth(7)
        for site_index, _, path in scene.primer_paths:
            if stroker.createStroke(path).contains(point):
                return site_index
        return None

    def primer_site_points(self) -> list[tuple[int, QPointF]]:
        """A point on each drawn primer arrow, for tests."""
        scene = self._current_scene()
        if scene is None:
            return []
        return [(i, path.pointAtPercent(0.5)) for i, _, path in scene.primer_paths]

    def orf_at(self, point: QPointF) -> int | None:
        """Index into :attr:`orfs` of the ORF drawn at a point, or ``None``."""
        scene = self._current_scene()
        if scene is None:
            return None
        stroker = QPainterPathStroker()
        stroker.setWidth(7)
        for orf_index, path in scene.orf_paths:
            if stroker.createStroke(path).contains(point):
                return orf_index
        return None

    def orf_points(self) -> list[tuple[int, QPointF]]:
        """A point on each drawn ORF line, for tests."""
        scene = self._current_scene()
        if scene is None:
            return []
        return [(i, path.pointAtPercent(0.5)) for i, path in scene.orf_paths]

    def feature_at(self, point: QPointF) -> int | None:
        """Index of the feature drawn at a point of the widget, or ``None``."""
        scene = self._current_scene()
        if scene is None:
            return None
        for shape in reversed(scene.shapes):
            if shape.path.contains(point):
                return shape.feature_index
        for label in scene.labels:
            if label.feature_index is not None and label.rect.contains(point):
                return label.feature_index
        return None

    def cut_at(self, point: QPointF) -> int | None:
        """Index into :attr:`cut_sites` of the cut label at a point, or ``None``."""
        scene = self._current_scene()
        if scene is None:
            return None
        for label in scene.labels:
            if label.cut_index is not None and label.rect.contains(point):
                return label.cut_index
        return None

    def cut_label_rect(self, cut_index: int) -> QRectF | None:
        """Where the label of a cut site is drawn, or ``None`` if it has no room."""
        scene = self._current_scene()
        if scene is None:
            return None
        for label in scene.labels:
            if label.cut_index == cut_index:
                return QRectF(label.rect)
        return None

    def feature_anchor(self, feature_index: int) -> QPointF | None:
        """A point inside the shape of a feature, or ``None`` if it is not drawn."""
        scene = self._current_scene()
        if scene is None:
            return None
        for shape in scene.shapes:
            if shape.feature_index == feature_index:
                return QPointF(shape.anchor)
        return None

    def base_at(self, point: QPointF) -> int | None:
        """The position between two bases a point of the widget stands for: by its angle
        on a circular map, by its x on a linear one; ``None`` where none does."""
        scene = self._current_scene()
        if scene is None or self._record is None:
            return None
        position = scene.position_at(point)
        return None if position is None else min(position, len(self._record))

    def point_at_base(self, position: int) -> QPointF | None:
        """A point of the widget that stands for a position between two bases."""
        scene = self._current_scene()
        return None if scene is None else scene.point_at(position)

    def bases_per_pixel_step(self) -> int:
        """How many bases one pixel of the map stands for, at least one: the step of
        Shift+arrow."""
        scene = self._current_scene()
        return 1 if scene is None else max(1, round(scene.bases_per_pixel()))

    def selection_anchor(self, *, labels: bool = True) -> QRectF | None:
        """Around the selection as the map marks it, in the coordinates of this widget;
        ``None`` without a selection of bases. The map draws no labels on a selection,
        so ``labels`` changes nothing."""
        scene = self._current_scene()
        location = self._selection.location
        if scene is None or location is None or location.length == 0:
            return None
        return scene.selection_path(location).boundingRect()

    def labelled_features(self) -> list[int]:
        """Indices of the features whose label is drawn at the current size."""
        scene = self._current_scene()
        if scene is None:
            return []
        return [label.feature_index for label in scene.labels if label.feature_index is not None]

    def drawing(self) -> MapDrawing:
        """The current map as :meth:`export` would write it; see :func:`map_drawing`."""
        if self._record is None:
            raise ValueError("there is no map to draw")
        return map_drawing(
            self._record,
            self._mode,
            self.font(),
            self._cuts,
            self._orfs,
            self._primer_sites,
        )

    def export(self, path: Path) -> None:
        """Write the current map to a file; see :func:`export_map`."""
        if self._record is None:
            raise ValueError("there is no map to export")
        export_map(
            self._record,
            self._mode,
            path,
            self.font(),
            self._cuts,
            self._orfs,
            self._primer_sites,
        )

    def print_to(self, printer: QPrinter) -> None:
        """Print the current map; see :func:`print_map`."""
        if self._record is None:
            raise ValueError("there is no map to print")
        print_map(
            self._record,
            self._mode,
            printer,
            self.font(),
            self._cuts,
            self._orfs,
            self._primer_sites,
        )

    # ------------------------------------------------------------------ internals

    def _invalidate(self) -> None:
        self._scene = None
        self._repaint()

    def _repaint(self) -> None:
        self._screen_drawing = None
        self.update()

    def _current_scene(self) -> _Scene | None:
        if self._record is None:
            return None
        if self._scene is None:
            self._scene = _build_scene(
                self._record,
                self._mode,
                QRectF(self.contentsRect()).adjusted(4, 4, -4, -4),
                self.font(),
                self._cuts,
                self._orfs,
                self._primer_sites,
            )
            labelled = {label.cut_index for label in self._scene.labels}
            self._unlabelled_cuts = sum(
                1 for index in range(len(self._cuts)) if index not in labelled
            )
        return self._scene

    def ring_angle(self, point: QPointF) -> float:
        """Where on the circle ``point`` lies, in degrees clockwise from the top; the top
        for points near the middle, from where no direction stands out."""
        scene = self._current_scene()
        if scene is None:
            return 0.0
        offset = point - scene.center
        if math.hypot(offset.x(), offset.y()) < scene.backbone.boundingRect().width() / 4:
            return 0.0
        return math.degrees(math.atan2(offset.x(), -offset.y()))

    def ring_point(self, angle: float) -> QPointF:
        """The point of the circle at ``angle``, see :meth:`ring_angle`."""
        scene = self._current_scene()
        if scene is None:
            return QPointF()
        return _polar(scene.center, scene.backbone.boundingRect().width() / 2, angle)

    def unlabelled_cuts(self) -> int:
        """Cut sites drawn without a label in the map as last laid out."""
        return self._unlabelled_cuts

    def _tooltip(self, feature_index: int) -> str:
        assert self._record is not None
        feature = self._record.features[feature_index]
        unit = "nt" if self._record.is_rna else "bp"
        return (
            f"{feature.label} ({feature.type})\n"
            f"{feature.location.to_insdc()}\n"
            f"{QLocale().toString(feature.location.length)} {unit}"
        )

    # ------------------------------------------------------------------ events

    def paintEvent(self, event: QPaintEvent) -> None:
        theme = Theme.from_palette(self.palette())
        painter = QPainter(self)
        painter.fillRect(self.rect(), theme.surface)
        scene = self._current_scene()
        if scene is not None:
            # The palette has other colours in a window that is not active.
            if self._screen_drawing is None or theme != self._screen_theme:
                elements = _elements(scene, theme, self._selection)
                self._screen_drawing = MapDrawing(QSizeF(self.size()), theme.surface, elements)
                self._screen_theme = theme
            paint_drawing(painter, self._screen_drawing)
            self._paint_unlabelled_note(painter, scene, theme)
        painter.end()

    def _paint_unlabelled_note(self, painter: QPainter, scene: _Scene, theme: Theme) -> None:
        """How many cut sites have no label for want of room, in the first free corner.
        On screen only, outside the drawing: an export or a print carries no such note."""
        count = self._unlabelled_cuts
        if not count:
            return
        text = (
            self.tr("+1 cut site without label")
            if count == 1
            else self.tr("+{0} cut sites without label").format(count)
        )
        metrics = QFontMetricsF(self.font())
        width, height = metrics.horizontalAdvance(text) + 2, metrics.height()
        taken = [
            *(label.rect for label in scene.labels),
            *(entry.rect for entry in scene.legend),
            *(caption.rect for caption in scene.texts),
            *(shape.path.boundingRect() for shape in scene.shapes),
            scene.backbone.boundingRect(),
        ]
        free = QRectF(self.contentsRect()).adjusted(6, 6, -6, -6)
        for x in (free.left(), free.right() - width):
            for y in (free.top(), free.bottom() - height):
                rect = QRectF(x, y, width, height)
                if not any(rect.intersects(other) for other in taken):
                    painter.setFont(self.font())
                    painter.setPen(theme.muted)
                    painter.drawText(rect, text)
                    return

    def resizeEvent(self, event: QResizeEvent) -> None:
        self._scene = None
        self._screen_drawing = None
        super().resizeEvent(event)

    def changeEvent(self, event: QEvent) -> None:
        if event.type() in (QEvent.Type.FontChange, QEvent.Type.PaletteChange):
            self._invalidate()
        super().changeEvent(event)

    def _select_at(self, point: QPointF) -> bool:
        """Select the feature, cut site, primer site or ORF drawn at a point; ``False``
        if there is none (the selection is left as it is)."""
        assert self._record is not None
        index = self.feature_at(point)
        if index is not None:
            self._selection.select_feature(index, self._record.features[index].location)
            return True
        cut_index = self.cut_at(point)
        if cut_index is not None:
            self._selection.select_location(self._cuts[cut_index].site)
            return True
        site_index = self.primer_site_at(point)
        if site_index is not None:
            self._selection.select_location(self._primer_sites[site_index].location)
            return True
        orf_index = self.orf_at(point)
        if orf_index is not None:
            self._selection.select_location(self._orfs[orf_index].location)
            return True
        return False

    def _inside_selection(self, point: QPointF) -> bool:
        scene = self._current_scene()
        location = self._selection.location
        if scene is None or location is None or location.length == 0:
            return False
        return scene.selection_path(location).contains(point)

    def mousePressEvent(self, event: QMouseEvent) -> None:
        if event.button() != Qt.MouseButton.LeftButton or self._record is None:
            return
        point = event.position()
        shift = bool(event.modifiers() & Qt.KeyboardModifier.ShiftModifier)
        if not shift and self._select_at(point):
            return
        self._selection.clear()
        # Where nothing is drawn, or with Shift anywhere, a drag selects bases.
        base = self.base_at(point)
        if base is not None:
            scene = self._current_scene()
            angle = scene.angle_at(point) if isinstance(scene, _CircularScene) else None
            self._drag = _Drag(base, 0.0, angle)

    def mouseReleaseEvent(self, event: QMouseEvent) -> None:
        if event.button() == Qt.MouseButton.LeftButton:
            self._drag = None

    def _drag_to(self, point: QPointF) -> None:
        """Select from where the drag began to a point; on a circle in the direction it
        turned, across the origin if it passed it."""
        drag, record, scene = self._drag, self._record, self._current_scene()
        assert drag is not None and record is not None and scene is not None
        base = self.base_at(point)
        if base is None:
            return
        length = len(record)
        extent = base - drag.anchor
        if isinstance(scene, _CircularScene) and drag.last_angle is not None:
            angle = scene.angle_at(point)
            if angle is None:
                return
            drag.sweep += (angle - drag.last_angle + 180) % 360 - 180
            drag.last_angle = angle
            if record.is_circular and length:
                # The turns the angle alone cannot tell: as many as the sweep has made.
                extent += round((drag.sweep * length / 360 - extent) / length) * length
        if extent == 0:
            self._selection.clear()
            return
        self._selection.select_location(
            span_location(drag.anchor, extent, length, circular=record.is_circular)
        )

    def keyPressEvent(self, event: QKeyEvent) -> None:
        """Shift+Left/Right moves the end of the selection by the bases of a pixel,
        anticlockwise and clockwise, ten times as far with Ctrl; Esc clears it."""
        key = event.key()
        modifiers = event.modifiers()
        location = self._selection.location
        if self._record is None:
            super().keyPressEvent(event)
            return
        if key == Qt.Key.Key_Escape and location is not None:
            self._selection.clear()
            return
        arrows = (Qt.Key.Key_Left, Qt.Key.Key_Right)
        if key not in arrows or not modifiers & Qt.KeyboardModifier.ShiftModifier:
            super().keyPressEvent(event)
            return
        if location is None:
            return
        length = len(self._record)
        if self._key_span is not None and self._key_span[2] == location:
            anchor, extent = self._key_span[:2]
        else:
            anchor, end = top_strand_extent(location, length)
            extent = end - anchor
        step = self.bases_per_pixel_step()
        if modifiers & Qt.KeyboardModifier.ControlModifier:
            step *= 10
        extent += step if key == Qt.Key.Key_Right else -step
        span = span_location(anchor, extent, length, circular=self._record.is_circular)
        self._key_span = (anchor, extent, span)
        self._selection.select_location(span)

    def contextMenuEvent(self, event: QContextMenuEvent) -> None:
        """Select what lies under the pointer, unless it is inside the selection, then
        ask for the menu; from the keyboard, the selection stays as it is."""
        if self._record is None:
            return
        point = QPointF(event.pos())
        from_mouse = event.reason() != QContextMenuEvent.Reason.Keyboard
        if from_mouse and not self._inside_selection(point) and not self._select_at(point):
            self._selection.clear()
        self.context_requested.emit(event.globalPos())

    def mouseDoubleClickEvent(self, event: QMouseEvent) -> None:
        if event.button() == Qt.MouseButton.LeftButton:
            index = self.feature_at(event.position())
            if index is not None:
                self.feature_activated.emit(index)

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        point = event.position()
        if self._drag is not None and event.buttons() & Qt.MouseButton.LeftButton:
            self._drag_to(point)
            return
        over_feature = (
            self.feature_at(point) is not None
            or self.cut_at(point) is not None
            or self.orf_at(point) is not None
            or self.primer_site_at(point) is not None
        )
        self.setCursor(
            Qt.CursorShape.PointingHandCursor if over_feature else Qt.CursorShape.ArrowCursor
        )

    def event(self, event: QEvent) -> bool:
        if event.type() == QEvent.Type.ToolTip:
            point = QPointF(event.pos())
            index = self.feature_at(point)
            cut_index = self.cut_at(point) if index is None else None
            if index is not None:
                QToolTip.showText(event.globalPos(), self._tooltip(index), self)
            elif cut_index is not None:
                QToolTip.showText(event.globalPos(), cut_tooltip(self._cuts[cut_index]), self)
            elif (site_index := self.primer_site_at(point)) is not None:
                QToolTip.showText(
                    event.globalPos(), primer_site_tooltip(self._primer_sites[site_index]), self
                )
            elif (orf_index := self.orf_at(point)) is not None:
                QToolTip.showText(event.globalPos(), orf_tooltip(self._orfs[orf_index]), self)
            else:
                QToolTip.hideText()
                event.ignore()
            return True
        return super().event(event)


MAX_MAP_ZOOM = 32.0


class MapScrollArea(QScrollArea):
    """Holds the map and zooms it. Zooming lays the map out anew on a larger area, so
    features grow and labels find room. The linear map grows in width only. On the
    circular map the view closes in on the ring, which looks flatter the nearer it comes,
    like the earth."""

    def __init__(self, map_widget: MapWidget, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._zoom = 1.0
        # Where on the circle the view was last pointed, and where in the viewport that
        # point of the ring came to lie.
        self._aim = 0.0
        self._landed = QPointF()
        self.setFrameShape(QFrame.Shape.NoFrame)
        self.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.setWidget(map_widget)

    @property
    def zoom(self) -> float:
        return self._zoom

    def set_zoom(self, zoom: float, around: QPointF | None = None) -> None:
        """Zoom between 1 (the map fits) and :data:`MAX_MAP_ZOOM`, keeping the point
        ``around`` (viewport coordinates, the centre if not given) where it is. On the
        circular map that is the point of the ring in its direction: the middle of the
        circle is empty."""
        zoom = min(MAX_MAP_ZOOM, max(1.0, zoom))
        if math.isclose(zoom, self._zoom):
            return
        widget = self.widget()
        pointed = around
        if around is None:
            around = QPointF(self.viewport().rect().center())
        inside = around - QPointF(widget.pos())
        circular = widget.mode is MapMode.CIRCULAR
        angle = 0.0
        if circular:
            angle = self._view_angle() if pointed is None else widget.ring_angle(inside)
        x = inside.x() / max(1, widget.width())
        y = inside.y() / max(1, widget.height())
        self._zoom = zoom
        self.fit()
        if pointed is None:  # scrollbars that came or went moved the centre
            around = QPointF(self.viewport().rect().center())
        if circular and widget.record is not None:
            self._point_at(angle, around)
        else:
            self._scroll_to(QPointF(x * widget.width(), y * widget.height()), around)

    def show_ring(self, angle: float = 0.0) -> None:
        """On a zoomed circular map, bring the ring at ``angle`` into the middle: laid
        out anew, the scrolled position may show nothing but the empty circle."""
        widget = self.widget()
        if self._zoom > 1 and widget.mode is MapMode.CIRCULAR and widget.record is not None:
            self._point_at(angle, QPointF(self.viewport().rect().center()))

    def _view_angle(self) -> float:
        """Where on the circle the view is: where it was last pointed, unless scrolled
        since. Asking the middle of the viewport every time would not do: on a wide, low
        panel it lies inside the ring, and a few pixels off grow with every step."""
        widget = self.widget()
        landed = widget.mapToParent(widget.ring_point(self._aim))
        if (landed - self._landed).manhattanLength() < 3:
            return self._aim
        return widget.ring_angle(widget.mapFromParent(QPointF(self.viewport().rect().center())))

    def _point_at(self, angle: float, at: QPointF) -> None:
        widget = self.widget()
        self._scroll_to(widget.ring_point(angle), at)
        self._aim, self._landed = angle, widget.mapToParent(widget.ring_point(angle))

    def _scroll_to(self, target: QPointF, at: QPointF) -> None:
        """Scroll so that ``target`` of the map lies ``at`` that point of the viewport."""
        self.horizontalScrollBar().setValue(round(target.x() - at.x()))
        self.verticalScrollBar().setValue(round(target.y() - at.y()))

    def fit(self) -> None:
        """Size the map to the viewport times the zoom; call after the map mode changed."""
        widget = self.widget()
        view = self.maximumViewportSize()
        width, height = view.width(), view.height()
        # Free room around a zoomed circle, so that every point of its ring can be scrolled
        # into the middle.
        side = top = 0
        if self._zoom > 1:
            width = round(width * self._zoom)
            if widget.mode is MapMode.LINEAR:
                height -= self.horizontalScrollBar().sizeHint().height()
            else:
                height = round(height * self._zoom)
                side, top = view.width() // 2, view.height() // 2
        widget.setContentsMargins(side, top, side, top)
        widget.resize(width + 2 * side, height + 2 * top)

    def resizeEvent(self, event: QResizeEvent) -> None:
        # Where on the ring the view is, asked before anything moves.
        zoomed_ring = self._zoom > 1 and self.widget().mode is MapMode.CIRCULAR
        angle = self._view_angle() if zoomed_ring else 0.0
        super().resizeEvent(event)
        self.fit()
        self.show_ring(angle)

    def wheelEvent(self, event: QWheelEvent) -> None:
        if event.modifiers() & Qt.KeyboardModifier.ControlModifier:
            self.set_zoom(self._zoom * 1.15 ** (event.angleDelta().y() / 120), event.position())
            event.accept()
        else:
            super().wheelEvent(event)
