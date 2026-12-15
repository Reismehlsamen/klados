"""Sequence view: both strands in blocks of ten, with the features drawn underneath and
the cut sites of restriction enzymes marked in the strands.

Only the rows that are visible are painted, so the view stays fast for long sequences.
The rows are painted by gui/sequence_paint.py, which the printout uses as well.

The view shows and changes the selection, including the cursor (a selection without
bases, between two bases). It never changes the sequence itself: typing or pressing
Delete only reports what the user asked for, and the main window carries it out.
"""

from __future__ import annotations

import math
from collections.abc import Sequence

from PySide6.QtCore import QEvent, QLocale, QPoint, QPointF, QRect, QRectF, Qt, QTimer, Signal
from PySide6.QtGui import (
    QContextMenuEvent,
    QKeyEvent,
    QMouseEvent,
    QPainter,
    QPaintEvent,
    QPalette,
    QResizeEvent,
)
from PySide6.QtPrintSupport import QPrinter
from PySide6.QtWidgets import QAbstractScrollArea, QLabel, QToolTip, QWidget

from core.analysis import CutSite, FrameTranslation, translate_frame
from core.analysis.gene_lines import GeneLine, TranslationLine
from core.analysis.orf import Orf
from core.model import IUPAC_DNA, IUPAC_RNA, SequenceRecord
from gui.cut_text import cut_tooltip
from gui.feature_style import Theme
from gui.fonts import keep_system_font
from gui.orf_style import orf_tooltip
from gui.primer_style import PrimerSite, primer_site_tooltip
from gui.printing import print_sequence
from gui.selection import Selection
from gui.sequence_layout import Bar, SequenceLayout
from gui.sequence_paint import (
    Marked,
    PreviousLayout,
    SequenceContent,
    SequenceFonts,
    is_feature_bar,
    lay_out,
    orf_of_bar,
    paint_row,
    primer_site_of_bar,
    sequence_font,
)
from gui.spacing import SPACE_XS

__all__ = ["SequenceView", "sequence_font"]

_BASE_KEYS = IUPAC_DNA | IUPAC_RNA

#: How long the left button is held until the position under the pointer is shown.
HOLD_MS = 400


class SequenceView(QAbstractScrollArea):
    feature_activated = Signal(int)  # a feature bar was double-clicked
    bases_typed = Signal(str)  # a base letter was typed
    delete_requested = Signal(bool)  # Delete (True) or Backspace (False) was pressed
    #: A right-click asks for a menu at this global position, after it selected.
    context_requested = Signal(QPoint)

    def __init__(self, selection: Selection, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        keep_system_font(self)
        self._selection = selection
        self._record: SequenceRecord | None = None
        self._layout: SequenceLayout | None = None
        # What the layout was made from, so that the next one can take over from it.
        self._laid_out: PreviousLayout | None = None
        self._frames: tuple[int, ...] = ()
        self._gene_lines: tuple[GeneLine, ...] = ()
        self._single_stranded = False
        self._translations: dict[int, FrameTranslation] = {}
        self._cuts: tuple[CutSite, ...] = ()
        self._orfs: tuple[Orf, ...] = ()
        self._primer_sites: tuple[PrimerSite, ...] = ()
        # The cursor and the end a selection is extended from, as positions between bases.
        self._caret: int | None = None
        self._anchor: int | None = None
        self._dragging = False
        self._selecting = False  # True while this view itself changes the selection

        # The position under the pointer, shown while the left button is held.
        self._pointer = QPointF()
        self._hold_timer = QTimer(self, singleShot=True, interval=HOLD_MS)
        self._hold_timer.timeout.connect(self._show_held_position)
        self._held_position = QLabel(self.viewport())
        self._held_position.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)
        self._held_position.setBackgroundRole(QPalette.ColorRole.ToolTipBase)
        self._held_position.setForegroundRole(QPalette.ColorRole.ToolTipText)
        self._held_position.setAutoFillBackground(True)
        self._held_position.setContentsMargins(SPACE_XS, 0, SPACE_XS, 0)
        self._held_position.hide()

        self._fonts = SequenceFonts.for_screen(self.font())

        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self.setMinimumSize(260, 160)
        self.viewport().setMouseTracking(True)
        selection.changed.connect(self._on_selection_changed)

    # ------------------------------------------------------------------ public API

    @property
    def record(self) -> SequenceRecord | None:
        return self._record

    @property
    def layout_(self) -> SequenceLayout | None:
        """The current layout, or ``None`` without a record."""
        return self._layout

    @property
    def bases_per_row(self) -> int:
        return self._layout.bases_per_row if self._layout else 0

    @property
    def translation_frames(self) -> tuple[int, ...]:
        return self._frames

    @property
    def gene_lines(self) -> tuple[GeneLine, ...]:
        return self._gene_lines

    @property
    def translations(self) -> tuple[TranslationLine, ...]:
        """The lines of protein under the strands: the frames, then those of genes."""
        return (*(self._translation(frame) for frame in self._frames), *self._gene_lines)

    def set_record(
        self,
        record: SequenceRecord | None,
        *,
        keep_position: bool = False,
        cuts: Sequence[CutSite] = (),
        orfs: Sequence[Orf] = (),
        primer_sites: Sequence[PrimerSite] = (),
        gene_lines: Sequence[GeneLine] = (),
    ) -> None:
        """Show a record. ``keep_position`` keeps the scroll position, for edits.

        Cut sites, ORFs, primer sites and gene lines belong to a record: those given here
        are shown with it, which lays the sequence out once instead of four times.
        """
        self._record = record
        self._cuts = tuple(cuts)
        self._orfs = tuple(orfs)
        self._primer_sites = tuple(primer_sites)
        self._gene_lines = tuple(gene_lines)
        self._translations = {}
        self._caret = None
        self._anchor = None
        self._stop_dragging()
        if not keep_position:
            self.verticalScrollBar().setValue(0)
        self._relayout()

    def set_single_stranded(self, single_stranded: bool) -> None:
        """Show one strand only, for example for a primer or a sequencing read."""
        if single_stranded != self._single_stranded:
            self._single_stranded = single_stranded
            self._relayout()

    @property
    def cut_sites(self) -> tuple[CutSite, ...]:
        return self._cuts

    def set_cut_sites(self, cuts: tuple[CutSite, ...] | list[CutSite]) -> None:
        """The cut sites to mark; they must belong to the record shown."""
        self.set_annotations(cuts, self._orfs, self._gene_lines)

    def set_annotations(
        self,
        cuts: Sequence[CutSite],
        orfs: Sequence[Orf],
        gene_lines: Sequence[GeneLine] = (),
    ) -> None:
        """The cut sites, the ORFs and the genes to translate, in one layout pass; they
        must belong to the record shown."""
        cuts, orfs, gene_lines = tuple(cuts), tuple(orfs), tuple(gene_lines)
        # Compared by identity first: an edit of a large construct gives new cut sites
        # anyway, and comparing ten thousand of them would cost more than it saves.
        if _same(cuts, self._cuts) and _same(orfs, self._orfs) and gene_lines == self._gene_lines:
            return
        self._cuts, self._orfs, self._gene_lines = cuts, orfs, gene_lines
        self._relayout()

    @property
    def orfs(self) -> tuple[Orf, ...]:
        return self._orfs

    def set_orfs(self, orfs: tuple[Orf, ...] | list[Orf]) -> None:
        """The ORFs to show under the strands; they must belong to the record shown."""
        self.set_annotations(self._cuts, orfs, self._gene_lines)

    @property
    def primer_sites(self) -> tuple[PrimerSite, ...]:
        return self._primer_sites

    def set_primer_sites(self, sites: tuple[PrimerSite, ...] | list[PrimerSite]) -> None:
        """The primer binding sites to show; they must belong to the record shown."""
        sites = tuple(sites)
        if sites != self._primer_sites:
            self._primer_sites = sites
            self._relayout()

    def set_translation_frames(self, frames: tuple[int, ...]) -> None:
        """Show the translation of the given reading frames under the strands."""
        if frames != self._frames:
            self._frames = tuple(frames)
            self._relayout()

    def first_visible_row(self) -> int:
        if self._layout is None:
            return 0
        return self._layout.row_at(self.verticalScrollBar().value())

    def top_base(self) -> int:
        """The first base of the row at the top of the view."""
        if self._layout is None:
            return 0
        return self._layout.row_start(self.first_visible_row())

    def scroll_to_base(self, position: int) -> None:
        """Scroll so that the row containing a base is at the top of the view."""
        if self._layout is not None:
            row = self._layout.row_of(min(max(position, 0), max(self._layout.length - 1, 0)))
            # Rounded up: rounded down, the row above would count as the top row.
            self.verticalScrollBar().setValue(math.ceil(self._layout.row_top(row)))

    def reveal(self, position: int) -> None:
        """Scroll so that the row containing a base is fully visible."""
        if self._layout is None:
            return
        bar = self.verticalScrollBar()
        row = self._layout.row_of(position)
        top = self._layout.row_top(row)
        bottom = top + self._layout.row_height(row)
        visible = self.viewport().height()
        if top < bar.value():
            bar.setValue(int(top))
        elif bottom > bar.value() + visible:
            # Rounded up, so that the last pixel row of the target is not cut off.
            bar.setValue(math.ceil(min(top, bottom - visible)) if visible > 0 else int(top))

    def caret_rect(self) -> QRect:
        """Where typed bases would go, in the coordinates of this widget: a thin
        rectangle over both strands at the cursor, or at the start of the selected
        bases. Empty without either, or when it is out of view."""
        layout = self._layout
        location = self._selection.location
        if layout is None or location is None:
            return QRect()
        position = self._caret if self._caret is not None and location.length == 0 else None
        if position is None:
            position = location.on_top_strand().segments[0].start
        row = layout.row_of(min(position, max(layout.length - 1, 0)))
        if position == layout.length and layout.length and layout.row_length(row):
            row = layout.row_of(layout.length - 1)
        scroll = self.verticalScrollBar().value()
        top = layout.strands_top(row) - scroll
        bottom = layout.strands_bottom(row) - scroll
        if bottom < 0 or top > self.viewport().height():
            return QRect()
        x = layout.x_of_position(row, position)
        origin = self.viewport().pos()
        return QRect(
            round(x) + origin.x() - 1, round(top) + origin.y(), 2, max(round(bottom - top), 1)
        )

    def selection_anchor(self, *, labels: bool = True) -> QRectF | None:
        """The bases of the selection that can be seen, as one rectangle around their
        strands and, with ``labels``, the cut labels over them, in the coordinates of
        this widget; ``None`` without bases in view."""
        layout = self._layout
        location = self._selection.location
        if layout is None or location is None or location.length == 0:
            return None
        scroll = self.verticalScrollBar().value()
        visible = self.viewport().height()
        first_row = layout.row_at(scroll)
        found = QRectF()
        for segment in location.on_top_strand().segments:
            last_row = layout.row_of(max(segment.end - 1, segment.start))
            for row in range(max(layout.row_of(segment.start), first_row), last_row + 1):
                # From above the cut labels of the row: the bar must not hide which
                # enzymes cut in the selection.
                strands = layout.strands_top(row)
                top = layout.row_top(row) + layout.metrics.top_padding if labels else strands
                top -= scroll
                if top > visible:
                    break
                row_start = layout.row_start(row)
                row_end = row_start + layout.row_length(row)
                left = layout.x_of_position(row, max(segment.start, row_start))
                right = layout.x_of_position(row, min(segment.end, row_end))
                bottom = layout.strands_bottom(row) - scroll
                found = found.united(QRectF(left, top, max(right - left, 1.0), bottom - top))
        if found.isNull():
            return None
        return found.translated(QPointF(self.viewport().pos()))

    def print_to(self, printer: QPrinter) -> int:
        """Print the sequence as shown, without the selection; see :func:`print_sequence`.

        Returns the number of pages printed.
        """
        if self._record is None:
            raise ValueError("there is no sequence to print")
        return print_sequence(
            self._record,
            printer,
            self.font(),
            translations=self.translations,
            cuts=self._cuts,
            orfs=self._orfs,
            primer_sites=self._primer_sites,
            single_stranded=self._shows_one_strand(),
        )

    # ------------------------------------------------------------------ layout

    def _shows_one_strand(self) -> bool:
        return self._single_stranded or (
            self._record is not None and self._record.is_single_stranded
        )

    def _relayout(self) -> None:
        bar = self.verticalScrollBar()
        if self._record is None:
            self._layout = None
            self._laid_out = None
            bar.setRange(0, 0)
            self.viewport().update()
            return

        # Keep the same part of the sequence at the top when the row length changes.
        top_base = None
        if self._layout is not None:
            top_base = self._layout.row_start(self._layout.row_at(bar.value()))

        self._layout = lay_out(
            self._record,
            self._fonts,
            self.viewport().width(),
            strands=1 if self._shows_one_strand() else 2,
            translation_lines=len(self._frames) + len(self._gene_lines),
            cuts=self._cuts,
            orfs=self._orfs,
            primer_sites=self._primer_sites,
            previous=self._laid_out,
        )
        self._laid_out = PreviousLayout(self._layout, self._fonts, self._cuts)
        metrics = self._layout.metrics
        visible = self.viewport().height()
        bar.setRange(0, max(0, math.ceil(self._layout.total_height - visible)))
        bar.setPageStep(max(visible, 1))
        bar.setSingleStep(max(int(metrics.line_height * 2), 1))
        if top_base is not None:
            bar.setValue(int(self._layout.row_top(self._layout.row_of(top_base))))
        self.viewport().update()

    def _translation(self, frame: int) -> FrameTranslation:
        assert self._record is not None
        if frame not in self._translations:
            self._translations[frame] = translate_frame(self._record.sequence, frame)
        return self._translations[frame]

    def resizeEvent(self, event: QResizeEvent) -> None:
        super().resizeEvent(event)
        self._relayout()

    def changeEvent(self, event: QEvent) -> None:
        if event.type() == QEvent.Type.PaletteChange:
            self.viewport().update()
        super().changeEvent(event)

    def scrollContentsBy(self, dx: int, dy: int) -> None:
        self.viewport().update()

    def _on_selection_changed(self) -> None:
        location = self._selection.location
        if not self._selecting:
            # Changed from elsewhere: take over cursor and anchor, and bring it into view.
            self._caret = None
            self._anchor = None
            if location is not None:
                segments = location.on_top_strand().segments
                if len(segments) == 1:
                    self._anchor, self._caret = segments[0].start, segments[0].end
                self.reveal(segments[0].start)
        self.viewport().update()

    # ------------------------------------------------------------------ painting

    def paintEvent(self, event: QPaintEvent) -> None:
        painter = QPainter(self.viewport())
        theme = Theme.from_palette(self.palette())
        painter.fillRect(self.viewport().rect(), theme.surface)
        layout = self._layout
        if layout is None or self._record is None:
            painter.end()
            return

        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        scroll = self.verticalScrollBar().value()
        visible = self.viewport().height()
        content = SequenceContent(
            self._record,
            layout,
            self._fonts,
            self.translations,
            self._cuts,
            self._orfs,
            self._primer_sites,
        )
        location = self._selection.location
        feature_index = self._selection.feature_index
        marked = Marked(
            location.on_top_strand().segments if location is not None else (),
            feature_index,
            location if feature_index is None else None,
        )
        for row in range(layout.row_at(scroll), layout.row_count):
            if layout.row_top(row) - scroll > visible:
                break
            paint_row(painter, content, theme, row, y_offset=scroll, marked=marked)
        painter.end()

    # ------------------------------------------------------------------ selecting

    def _select(self, anchor: int, caret: int) -> None:
        """Select from ``anchor`` to ``caret``; both are positions between bases."""
        self._anchor, self._caret = anchor, caret
        self._selecting = True
        try:
            self._selection.select_range(min(anchor, caret), max(anchor, caret))
        finally:
            self._selecting = False

    def _move_caret(self, position: int, *, extend: bool) -> None:
        assert self._record is not None
        position = min(max(position, 0), len(self._record))
        anchor = self._anchor if extend and self._anchor is not None else position
        self._select(anchor, position)
        self.reveal(min(position, max(len(self._record) - 1, 0)))

    def _content_point(self, event: QMouseEvent) -> tuple[float, float]:
        return event.position().x(), event.position().y() + self.verticalScrollBar().value()

    def _select_drawn_at(self, x: float, y: float) -> bool:
        """Select the feature, ORF, primer site or cut site drawn at a point of the
        content; ``False`` if there is none."""
        assert self._layout is not None and self._record is not None
        bar = self._layout.bar_at(x, y)
        if bar is not None:
            orf_index = orf_of_bar(bar.feature_index)
            if orf_index is not None:
                self._selection.select_location(self._orfs[orf_index].location)
                return True
            site_index = primer_site_of_bar(bar.feature_index)
            if site_index is not None:
                self._selection.select_location(self._primer_sites[site_index].location)
                return True
            feature = self._record.features[bar.feature_index]
            self._selection.select_feature(bar.feature_index, feature.location)
            return True
        cut_index = self._layout.cut_label_at(x, y)
        if cut_index is not None:
            self._selection.select_location(self._cuts[cut_index].site)
            return True
        return False

    def _inside_selection(self, x: float, y: float) -> bool:
        """Whether a point of the content lies on a base of the selection."""
        assert self._layout is not None
        location = self._selection.location
        if location is None or location.length == 0 or self._layout.bar_at(x, y) is not None:
            return False
        base = self._layout.base_at(x, y)
        return base is not None and any(
            segment.start <= base < segment.end for segment in location.on_top_strand().segments
        )

    def mousePressEvent(self, event: QMouseEvent) -> None:
        if event.button() != Qt.MouseButton.LeftButton or self._layout is None:
            return
        assert self._record is not None
        x, y = self._content_point(event)
        if self._select_drawn_at(x, y):
            return
        position = self._layout.boundary_at(x, y)
        if position is None:
            self._selection.clear()
            return
        extend = bool(event.modifiers() & Qt.KeyboardModifier.ShiftModifier)
        anchor = self._anchor if extend and self._anchor is not None else position
        self._dragging = True
        self._pointer = event.position()
        self._hold_timer.start()
        self._select(anchor, position)

    def contextMenuEvent(self, event: QContextMenuEvent) -> None:
        """Select what lies under the pointer, unless it is a base of the selection,
        then ask for the menu; on a base, the cursor goes there. From the keyboard, the
        selection stays as it is."""
        if self._layout is None:
            return
        if event.reason() != QContextMenuEvent.Reason.Keyboard:
            x = event.pos().x()
            y = event.pos().y() + self.verticalScrollBar().value()
            if not self._inside_selection(x, y) and not self._select_drawn_at(x, y):
                position = self._layout.boundary_at(x, y)
                if position is None:
                    self._selection.clear()
                else:
                    self._select(position, position)
        self.context_requested.emit(event.globalPos())

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        if self._layout is None:
            return
        x, y = self._content_point(event)
        if self._dragging and self._anchor is not None:
            self._select(self._anchor, self._layout.nearest_boundary(x, y))
            # Keep scrolling while the pointer is held above or below the view.
            bar = self.verticalScrollBar()
            if event.position().y() < 0:
                bar.setValue(bar.value() - bar.singleStep())
            elif event.position().y() > self.viewport().height():
                bar.setValue(bar.value() + bar.singleStep())
            self._pointer = event.position()
            if self._held_position.isVisible():
                self._show_held_position()
            return
        if self._layout.bar_at(x, y) is not None or self._layout.cut_label_at(x, y) is not None:
            self.viewport().setCursor(Qt.CursorShape.PointingHandCursor)
        elif self._layout.boundary_at(x, y) is not None:
            self.viewport().setCursor(Qt.CursorShape.IBeamCursor)
        else:
            self.viewport().setCursor(Qt.CursorShape.ArrowCursor)

    def mouseReleaseEvent(self, event: QMouseEvent) -> None:
        self._stop_dragging()

    def _stop_dragging(self) -> None:
        self._dragging = False
        self._hold_timer.stop()
        self._held_position.hide()

    def _show_held_position(self) -> None:
        """Show the number of the base under the pointer, small above its strands (below
        them where there is no room)."""
        layout = self._layout
        if layout is None or layout.length == 0:
            return
        scroll = self.verticalScrollBar().value()
        base = layout.nearest_base(self._pointer.x(), self._pointer.y() + scroll)
        row = layout.row_of(base)
        label = self._held_position
        label.setText(QLocale().toString(base + 1))
        label.adjustSize()
        middle = layout.x_of(base - layout.row_start(row)) + layout.metrics.char_width / 2
        x = min(max(round(middle - label.width() / 2), 0), self.viewport().width() - label.width())
        y = round(layout.strands_top(row)) - scroll - label.height() - SPACE_XS
        if y < 0:
            y = round(layout.strands_bottom(row)) - scroll + SPACE_XS
        label.move(x, min(max(y, 0), self.viewport().height() - label.height()))
        label.show()
        label.raise_()

    def mouseDoubleClickEvent(self, event: QMouseEvent) -> None:
        if event.button() != Qt.MouseButton.LeftButton or self._layout is None:
            return
        bar = self._layout.bar_at(*self._content_point(event))
        if bar is not None and is_feature_bar(bar.feature_index):
            self.feature_activated.emit(bar.feature_index)

    def keyPressEvent(self, event: QKeyEvent) -> None:
        if self._layout is None or self._record is None:
            super().keyPressEvent(event)
            return
        key = event.key()
        modifiers = event.modifiers()
        extend = bool(modifiers & Qt.KeyboardModifier.ShiftModifier)
        control = bool(modifiers & Qt.KeyboardModifier.ControlModifier)
        caret = self._caret if self._caret is not None else 0
        row_length = self._layout.bases_per_row

        if key == Qt.Key.Key_Left:
            self._move_caret(caret - 1, extend=extend)
        elif key == Qt.Key.Key_Right:
            self._move_caret(caret + 1, extend=extend)
        elif key == Qt.Key.Key_Up:
            self._move_caret(caret - row_length, extend=extend)
        elif key == Qt.Key.Key_Down:
            self._move_caret(caret + row_length, extend=extend)
        elif key == Qt.Key.Key_Home:
            self._move_caret(0 if control else caret - caret % row_length, extend=extend)
        elif key == Qt.Key.Key_End:
            row_end = min(caret - caret % row_length + row_length, len(self._record))
            self._move_caret(len(self._record) if control else row_end, extend=extend)
        elif key in (Qt.Key.Key_Delete, Qt.Key.Key_Backspace):
            self.delete_requested.emit(key == Qt.Key.Key_Delete)
        elif (
            len(event.text()) == 1
            and event.text().upper() in _BASE_KEYS
            and not modifiers
            & ~(Qt.KeyboardModifier.ShiftModifier | Qt.KeyboardModifier.KeypadModifier)
        ):
            self.bases_typed.emit(event.text().upper())
        else:
            super().keyPressEvent(event)

    def viewportEvent(self, event: QEvent) -> bool:
        if event.type() == QEvent.Type.ToolTip and self._layout is not None:
            assert self._record is not None
            y = event.pos().y() + self.verticalScrollBar().value()
            bar: Bar | None = self._layout.bar_at(event.pos().x(), y)
            cut_index = self._layout.cut_label_at(event.pos().x(), y) if bar is None else None
            if cut_index is not None:
                QToolTip.showText(
                    event.globalPos(), cut_tooltip(self._cuts[cut_index]), self.viewport()
                )
            elif bar is None:
                QToolTip.hideText()
                event.ignore()
            elif (orf_index := orf_of_bar(bar.feature_index)) is not None:
                QToolTip.showText(
                    event.globalPos(), orf_tooltip(self._orfs[orf_index]), self.viewport()
                )
            elif (site_index := primer_site_of_bar(bar.feature_index)) is not None:
                QToolTip.showText(
                    event.globalPos(),
                    primer_site_tooltip(self._primer_sites[site_index]),
                    self.viewport(),
                )
            else:
                feature = self._record.features[bar.feature_index]
                unit = "nt" if self._record.is_rna else "bp"
                QToolTip.showText(
                    event.globalPos(),
                    f"{feature.label} ({feature.type})\n{feature.location.to_insdc()}\n"
                    f"{QLocale().toString(feature.location.length)} {unit}",
                    self.viewport(),
                )
            return True
        return super().viewportEvent(event)


def _same(first: tuple, second: tuple) -> bool:
    return first is second or (len(first) == len(second) and first == second)
