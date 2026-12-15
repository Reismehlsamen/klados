"""Painting the rows of the sequence, shared by the sequence view and the printout.

Where things go is decided in gui/sequence_layout.py; this module only draws. What a
row shows comes from a :class:`SequenceContent`: the record, its layout, the fonts, the
reading frames to translate and the cut sites. The selection is not part of it. The
screen passes it as :class:`Marked`; a printout passes nothing, because a printout shows
the sequence, not what happened to be selected.

:func:`paint_row` paints a row in steps, from the back to the front: selection,
strands, cut sites, translations, feature bars. Something new to show in the rows gets a
field in :class:`SequenceContent` (with a default, so that existing callers stay valid)
and one more step there.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

from PySide6.QtCore import QLineF, QRectF, Qt
from PySide6.QtGui import QFont, QFontDatabase, QFontMetricsF, QPainter, QPainterPath, QPen

from core.analysis import CutSite
from core.analysis.gene_lines import TranslationLine
from core.analysis.orf import Orf
from core.model import Location, Segment, SequenceRecord, complement
from gui.feature_style import FeatureClass, Theme, class_of, is_displayed
from gui.orf_style import orf_label
from gui.primer_style import PrimerSite, primer_site_label
from gui.sequence_layout import BLOCK, CutMark, Metrics, SequenceLayout, bases_per_row

# Windows reports Courier New as its fixed-width font, which is thin and hard to read on
# screen. These faces come with Windows; elsewhere the system's own fixed font is used.
_PREFERRED_FIXED_FONTS = ("Cascadia Mono", "Consolas")

_ALIGN_LEFT = Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter
_ALIGN_RIGHT = Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter


def sequence_font() -> QFont:
    """The fixed-width font for bases and amino acids."""
    font = QFontDatabase.systemFont(QFontDatabase.SystemFont.FixedFont)
    available = set(QFontDatabase.families())
    preferred = [family for family in _PREFERRED_FIXED_FONTS if family in available]
    if preferred:
        font.setFamilies([*preferred, font.family()])
    font.setStyleHint(QFont.StyleHint.Monospace)
    return font


@dataclass(frozen=True)
class SequenceFonts:
    """The fonts of the rows: bases and residues, feature and enzyme names, and the bold
    name of the selected cut site."""

    sequence: QFont
    label: QFont
    bold_label: QFont

    @classmethod
    def for_screen(cls, widget_font: QFont) -> SequenceFonts:
        """The fixed font at its usual size, names a little smaller than the widget font."""
        label = QFont(widget_font)
        label.setPointSizeF(label.pointSizeF() * 0.9)
        return cls._make(sequence_font(), label)

    @classmethod
    def for_print(cls, widget_font: QFont, pixels: int) -> SequenceFonts:
        """Fonts with a size in pixels, which measure the same with or without a printer;
        the painter is scaled to the paper instead."""
        sequence = sequence_font()
        sequence.setPixelSize(pixels)
        label = QFont(widget_font)
        label.setPixelSize(max(1, round(pixels * 0.9)))
        return cls._make(sequence, label)

    @classmethod
    def _make(cls, sequence: QFont, label: QFont) -> SequenceFonts:
        bold = QFont(label)
        bold.setBold(True)
        return cls(sequence, label, bold)


def sequence_metrics(
    fonts: SequenceFonts, length: int, *, strands: int, translation_lines: int
) -> Metrics:
    """The sizes the layout needs, measured on the fonts."""
    sequence = QFontMetricsF(fonts.sequence)
    label = QFontMetricsF(fonts.label)
    # Averaged over a long run, so that it matches where the glyphs really end up.
    char_width = sequence.horizontalAdvance("A" * 100) / 100
    digits = len(str(max(length, 1)))
    return Metrics(
        char_width=char_width,
        line_height=sequence.height(),
        bar_height=label.height() + 2,
        gutter_width=(digits + 2) * char_width,
        strands=strands,
        translation_lines=translation_lines,
        cut_label_height=label.height(),
    )


@dataclass(frozen=True)
class PreviousLayout:
    """A layout made before, with the fonts and cut sites it was made from, so that
    :func:`lay_out` can take over what has not changed."""

    layout: SequenceLayout
    fonts: SequenceFonts
    cuts: tuple[CutSite, ...]


def cut_marks_for(
    cuts: Sequence[CutSite], fonts: SequenceFonts, previous: PreviousLayout | None = None
) -> list[CutMark]:
    """The cut sites as the layout takes them, numbered in the order given.

    From ``previous`` the mark of a cut site is taken over where it is the very same site
    at the same place in the list: after an edit, those in front of it (see
    ``CutSiteSearch``).
    """
    old_cuts: Sequence[CutSite] = ()
    old_marks: Sequence[CutMark] = ()
    if previous is not None and (previous.fonts is fonts or previous.fonts == fonts):
        old_cuts, old_marks = previous.cuts, previous.layout.cuts
    reusable = min(len(old_cuts), len(cuts))
    # Measured in bold, because the name of the selected site is bold.
    bold = QFontMetricsF(fonts.bold_label)
    widths: dict[str, float] = {}  # measuring text is slow; names repeat
    marks = []
    for index, cut in enumerate(cuts):
        if index < reusable and cut is old_cuts[index]:
            marks.append(old_marks[index])
            continue
        name = cut.enzyme.name
        width = widths.get(name)
        if width is None:
            width = widths[name] = bold.horizontalAdvance(name)
        marks.append(CutMark(index, cut.top, cut.bottom, len(cut.overhang), width))
    return marks


def lay_out(
    record: SequenceRecord,
    fonts: SequenceFonts,
    width: float,
    *,
    strands: int,
    translation_lines: int = 0,
    cuts: Sequence[CutSite] = (),
    orfs: Sequence[Orf] = (),
    primer_sites: Sequence[PrimerSite] = (),
    previous: PreviousLayout | None = None,
) -> SequenceLayout:
    """The layout of a record in rows that fit into ``width``.

    ORFs are laid out like features after them, numbered with :func:`orf_bar_index`,
    then primer binding sites, numbered with :func:`primer_bar_index`. What still holds
    of a ``previous`` layout is taken over, which after an edit is everything in front
    of it; the result is the same as without.
    """
    metrics = sequence_metrics(
        fonts, len(record), strands=strands, translation_lines=translation_lines
    )
    features = [
        (index, feature.location)
        for index, feature in enumerate(record.features)
        if is_displayed(feature)
    ]
    features += [(orf_bar_index(index), orf.location) for index, orf in enumerate(orfs)]
    features += [
        (primer_bar_index(index), mark.location) for index, mark in enumerate(primer_sites)
    ]
    return SequenceLayout(
        len(record),
        features,
        bases_per_row(width, metrics),
        metrics,
        cut_marks_for(cuts, fonts, previous),
        None if previous is None else previous.layout,
    )


@dataclass(frozen=True)
class SequenceContent:
    """What the rows show; the same for the screen and a printout.

    ``translations`` are the lines of protein, as many as in the layout; ``cuts`` are
    numbered as in the layout.
    """

    record: SequenceRecord
    layout: SequenceLayout
    fonts: SequenceFonts
    translations: tuple[TranslationLine, ...] = ()
    cuts: tuple[CutSite, ...] = ()
    orfs: tuple[Orf, ...] = ()
    primer_sites: tuple[PrimerSite, ...] = ()


# Bars of primer sites are numbered from here downwards, those of ORFs from -1 down to it.
_PRIMER_BARS = -(10**9)


def orf_bar_index(orf_index: int) -> int:
    """The bar index of an ORF: negative, so it never clashes with a feature index."""
    return -1 - orf_index


def orf_of_bar(bar_index: int) -> int | None:
    """The ORF a bar shows, or None for a feature bar or a primer site."""
    return -1 - bar_index if _PRIMER_BARS < bar_index < 0 else None


def primer_bar_index(site_index: int) -> int:
    """The bar index of a primer binding site, below those of ORFs."""
    return _PRIMER_BARS - site_index


def primer_site_of_bar(bar_index: int) -> int | None:
    """The primer binding site a bar shows, or None."""
    return _PRIMER_BARS - bar_index if bar_index <= _PRIMER_BARS else None


def is_feature_bar(bar_index: int) -> bool:
    return bar_index >= 0


@dataclass(frozen=True)
class Marked:
    """What is highlighted: the selected stretches on the top strand (a stretch without
    bases is the cursor), the selected feature, and the cut site whose enzyme name is
    bold."""

    segments: tuple[Segment, ...] = ()
    feature_index: int | None = None
    cut_site: Location | None = None


NOTHING_MARKED = Marked()


def paint_row(
    painter: QPainter,
    content: SequenceContent,
    theme: Theme,
    row: int,
    *,
    y_offset: float = 0.0,
    marked: Marked = NOTHING_MARKED,
) -> None:
    """Paint one row; ``y_offset`` is subtracted from the layout's vertical positions
    (the scroll position on screen, the top of the page's first row in a printout)."""
    _paint_selection(painter, content, theme, row, y_offset, marked)
    _paint_strands(painter, content, theme, row, y_offset)
    _paint_cuts(painter, content, theme, row, y_offset, marked)
    _paint_translations(painter, content, theme, row, y_offset)
    _paint_bars(painter, content, theme, row, y_offset, marked)


def _paint_selection(
    painter: QPainter,
    content: SequenceContent,
    theme: Theme,
    row: int,
    y_offset: float,
    marked: Marked,
) -> None:
    layout = content.layout
    metrics = layout.metrics
    start = layout.row_start(row)
    count = layout.row_length(row)
    top = layout.strands_top(row) - y_offset
    strands_height = metrics.strands * metrics.line_height
    for segment in marked.segments:
        if segment.length == 0:
            if layout.row_of(segment.start) == row:
                x = layout.x_of_boundary(row, segment.start - start)
                painter.fillRect(QRectF(x - 1, top, 2, strands_height), theme.ink)
            continue
        first = max(segment.start, start)
        last = min(segment.end, start + count)
        if first < last:
            left = layout.x_of(first - start)
            right = layout.x_of(last - 1 - start) + metrics.char_width
            painter.fillRect(
                QRectF(left - 1, top, right - left + 2, strands_height), theme.selection
            )


def _paint_strands(
    painter: QPainter, content: SequenceContent, theme: Theme, row: int, y_offset: float
) -> None:
    """The position of the first base, then the strands in blocks of ten."""
    layout = content.layout
    metrics = layout.metrics
    start = layout.row_start(row)
    count = layout.row_length(row)
    top = layout.strands_top(row) - y_offset
    bases = content.record.sequence[start : start + count]

    painter.setFont(content.fonts.sequence)
    painter.setPen(theme.muted)
    painter.drawText(
        QRectF(0, top, _gutter(metrics), metrics.line_height), _ALIGN_RIGHT, str(start + 1)
    )
    block_width = BLOCK * metrics.char_width + 2
    lines = [(bases, theme.ink)]
    if metrics.strands == 2:
        lines.append((complement(bases), theme.muted))
    for line_index, (text, colour) in enumerate(lines):
        painter.setPen(colour)
        y = top + line_index * metrics.line_height
        for offset in range(0, count, BLOCK):
            painter.drawText(
                QRectF(layout.x_of(offset), y, block_width, metrics.line_height),
                _ALIGN_LEFT,
                text[offset : offset + BLOCK],
            )


def _paint_cuts(
    painter: QPainter,
    content: SequenceContent,
    theme: Theme,
    row: int,
    y_offset: float,
    marked: Marked,
) -> None:
    """Each cut as a step through the strands, with the enzyme name above."""
    layout = content.layout
    metrics = layout.metrics
    if metrics.strands < 2:
        return
    top = layout.strands_top(row) - y_offset
    middle = top + metrics.line_height
    bottom = middle + metrics.line_height
    cut_pen = QPen(theme.ink, 1.2)
    blocked_pen = QPen(theme.muted, 1.2, Qt.PenStyle.DashLine)
    for mark in layout.cut_marks(row):
        painter.setPen(blocked_pen if content.cuts[mark.cut_index].is_blocked else cut_pen)
        x_top = layout.x_of_position(row, mark.top)
        x_bottom = layout.x_of_position(row, mark.bottom)
        if layout.row_of(mark.top) == row:
            painter.drawLine(QLineF(x_top, top, x_top, middle))
        if layout.row_of(mark.bottom) == row:
            painter.drawLine(QLineF(x_bottom, middle, x_bottom, bottom))
        if not mark.wraps and x_top != x_bottom:
            painter.drawLine(QLineF(x_top, middle, x_bottom, middle))

    align = Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignBottom
    for label in layout.cut_labels(row):
        cut = content.cuts[label.cut_index]
        bold = marked.cut_site is not None and cut.site == marked.cut_site
        left, label_top, right, label_bottom = layout.cut_label_rect(row, label)
        painter.setPen(QPen(theme.muted, 1))
        painter.drawLine(QLineF(left, label_top - y_offset + 2, left, top))
        painter.setFont(content.fonts.bold_label if bold else content.fonts.label)
        if cut.is_blocked:
            painter.setPen(theme.muted)
        else:
            painter.setPen(theme.ink if bold else theme.secondary_ink)
        painter.drawText(
            QRectF(left + 2, label_top - y_offset, right - left, label_bottom - label_top),
            align,
            cut.enzyme.name,
        )


def _paint_translations(
    painter: QPainter, content: SequenceContent, theme: Theme, row: int, y_offset: float
) -> None:
    """The lines of protein, each residue under the middle base of its codon, and the
    reading frame in front."""
    layout = content.layout
    metrics = layout.metrics
    start = layout.row_start(row)
    count = layout.row_length(row)
    stop_colour = theme.class_text(FeatureClass.TERMINATOR)
    painter.setFont(content.fonts.sequence)
    for line, translation in enumerate(content.translations):
        y = layout.translation_top(row, line) - y_offset
        painter.setPen(theme.muted)
        frames = "/".join(f"{f:+d}" for f in translation.frames_between(start, start + count))
        painter.drawText(QRectF(0, y, _gutter(metrics), metrics.line_height), _ALIGN_RIGHT, frames)
        for position, residue in translation.residues_between(start, start + count):
            painter.setPen(stop_colour if residue == "*" else theme.secondary_ink)
            painter.drawText(
                QRectF(
                    layout.x_of(position - start) - metrics.char_width,
                    y,
                    3 * metrics.char_width,
                    metrics.line_height,
                ),
                Qt.AlignmentFlag.AlignCenter,
                residue,
            )


def _paint_bars(
    painter: QPainter,
    content: SequenceContent,
    theme: Theme,
    row: int,
    y_offset: float,
    marked: Marked,
) -> None:
    """The feature bars under the strands, each with its name if there is room."""
    layout = content.layout
    painter.setFont(content.fonts.label)
    label_metrics = QFontMetricsF(content.fonts.label)
    for bar in layout.bars(row):
        left, bar_top, right, bar_bottom = layout.bar_rect(row, bar)
        bar_top -= y_offset
        bar_bottom -= y_offset
        path = bar_path(left, bar_top, right, bar_bottom, bar.tip)
        orf_index = orf_of_bar(bar.feature_index)
        if orf_index is not None:
            _paint_orf_bar(
                painter,
                content.orfs[orf_index],
                theme,
                path,
                label_metrics,
                (left, bar_top, right, bar_bottom),
            )
            continue
        site_index = primer_site_of_bar(bar.feature_index)
        if site_index is not None:
            _paint_primer_bar(
                painter,
                content.primer_sites[site_index],
                theme,
                path,
                label_metrics,
                (left, bar_top, right, bar_bottom),
                selected=marked.cut_site == content.primer_sites[site_index].location,
            )
            continue
        feature = content.record.features[bar.feature_index]
        cls = class_of(feature)
        painter.setPen(QPen(theme.surface, 1))
        painter.setBrush(theme.fill(cls))
        painter.drawPath(path)
        if bar.feature_index == marked.feature_index:
            painter.setPen(QPen(theme.ink, 1.5))
            painter.setBrush(Qt.BrushStyle.NoBrush)
            painter.drawPath(path)

        room = right - left - 12
        if room >= 24:
            painter.setPen(theme.text_on_fill(cls))
            painter.drawText(
                QRectF(left + 6, bar_top, room, bar_bottom - bar_top),
                _ALIGN_LEFT,
                label_metrics.elidedText(feature.label, Qt.TextElideMode.ElideRight, room),
            )


def _paint_orf_bar(
    painter: QPainter,
    orf: Orf,
    theme: Theme,
    path: QPainterPath,
    label_metrics: QFontMetricsF,
    rect: tuple[float, float, float, float],
) -> None:
    """An ORF: only outlined, in a muted colour, so that it never looks like a feature."""
    left, top, right, bottom = rect
    painter.setPen(QPen(theme.muted, 1.2))
    painter.setBrush(Qt.BrushStyle.NoBrush)
    painter.drawPath(path)
    room = right - left - 12
    if room >= 24:
        painter.setPen(theme.secondary_ink)
        painter.drawText(
            QRectF(left + 6, top, room, bottom - top),
            _ALIGN_LEFT,
            label_metrics.elidedText(orf_label(orf), Qt.TextElideMode.ElideRight, room),
        )


def _paint_primer_bar(
    painter: QPainter,
    mark: PrimerSite,
    theme: Theme,
    path: QPainterPath,
    label_metrics: QFontMetricsF,
    rect: tuple[float, float, float, float],
    *,
    selected: bool,
) -> None:
    """A primer binding site: outlined in the text colour, never filled, so that it is
    not taken for an annotated feature."""
    left, top, right, bottom = rect
    painter.setPen(QPen(theme.ink, 2.0 if selected else 1.2))
    painter.setBrush(Qt.BrushStyle.NoBrush)
    painter.drawPath(path)
    room = right - left - 12
    if room >= 24:
        painter.setPen(theme.ink)
        painter.drawText(
            QRectF(left + 6, top, room, bottom - top),
            _ALIGN_LEFT,
            label_metrics.elidedText(primer_site_label(mark), Qt.TextElideMode.ElideRight, room),
        )


def _gutter(metrics: Metrics) -> float:
    """Width of the column the position numbers are right-aligned in."""
    return metrics.gutter_width - metrics.char_width


def bar_path(left: float, top: float, right: float, bottom: float, tip: int) -> QPainterPath:
    """The outline of a feature bar: pointed at the feature's 3' end (``tip`` 1 on the
    right, -1 on the left), with rounded corners otherwise."""
    path = QPainterPath()
    middle = (top + bottom) / 2
    point = min((bottom - top) * 0.6, (right - left) * 0.5)
    if tip > 0:
        path.moveTo(left, top)
        path.lineTo(right - point, top)
        path.lineTo(right, middle)
        path.lineTo(right - point, bottom)
        path.lineTo(left, bottom)
        path.closeSubpath()
    elif tip < 0:
        path.moveTo(right, top)
        path.lineTo(left + point, top)
        path.lineTo(left, middle)
        path.lineTo(left + point, bottom)
        path.lineTo(right, bottom)
        path.closeSubpath()
    else:
        radius = min(3.0, (right - left) / 2)
        path.addRoundedRect(QRectF(left, top, right - left, bottom - top), radius, radius)
    return path
