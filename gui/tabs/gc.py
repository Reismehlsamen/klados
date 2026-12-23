"""The GC content tab: the sliding window curve along one record, with window and step.

The tab works on the record its source showed when it opened (``RecordTab``) and follows
its edits. Window and step start from the length of the molecule
(``core.analysis.gc.default_window``) and can be changed; the window never grows past the
molecule, so every point of the curve covers a whole window of bases.

Pointing at the curve names the window under the pointer and its GC, counted from those
bases themselves, so the number is exact even where ambiguous codes leave the fraction.
Clicking selects those bases: the selection is the one the source has, so map and sequence
view show the stretch when the file's tab comes back.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6.QtCore import QCoreApplication, QLocale, Qt
from PySide6.QtWidgets import QHBoxLayout, QLabel, QSpinBox, QWidget

from core.analysis.composition import gc_content
from core.analysis.gc import (
    MAX_WINDOW,
    MIN_WINDOW,
    GcProfile,
    default_step,
    default_window,
    gc_profile,
)
from core.model import Location, Segment
from gui.composition_text import gc_text, gc_tooltip
from gui.gc_view import GcCurveView
from gui.panel import secondary
from gui.spacing import SPACE_L, SPACE_S
from gui.tabs.linked import RecordTab

if TYPE_CHECKING:
    from gui.main_window import MainWindow
    from gui.open_files import OpenFile


def title() -> str:
    return QCoreApplication.translate("GcTab", "GC Content")


class GcTab(RecordTab):
    def __init__(
        self, window: MainWindow, source: OpenFile | None, parent: QWidget | None = None
    ) -> None:
        super().__init__(window, source, title, parent)
        self.profile: GcProfile | None = None
        self._settings_shown = False  # while the boxes are being set, not by the user

        self.window_box = QSpinBox()
        # Without this a typed "200" arrives as 20 first, and that refresh clamps the step
        # to 20 and rewrites the field under the hand that is still typing.
        self.window_box.setKeyboardTracking(False)
        self.window_box.setSuffix(self.tr(" bp"))
        self.window_box.setToolTip(
            self.tr(
                "How many bases each point of the curve covers. Starts at a hundredth of "
                "the molecule (50 to 1000 bases); below 50 a fraction is mostly sampling noise."
            )
        )
        self.window_box.valueChanged.connect(self._on_settings_changed)
        self.step_box = QSpinBox()
        self.step_box.setKeyboardTracking(False)
        self.step_box.setSuffix(self.tr(" bp"))
        self.step_box.setToolTip(
            self.tr(
                "How far the window moves from one point to the next. A fifth of the window "
                "by default, so neighbouring windows share four fifths of their bases."
            )
        )
        self.step_box.valueChanged.connect(self._on_settings_changed)

        self.readout = QLabel()
        self.readout.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.status_label = secondary(QLabel())
        self.status_label.setWordWrap(True)

        self.view = GcCurveView()
        self.view.setToolTip(self.tr("Point at the curve to read a window; click to select it"))
        self.view.hovered.connect(self._show_window)
        self.view.picked.connect(self._select_window)

        top = QHBoxLayout()
        top.addWidget(QLabel(self.tr("Window")))
        top.addWidget(self.window_box)
        top.addSpacing(SPACE_S)
        top.addWidget(QLabel(self.tr("Step")))
        top.addWidget(self.step_box)
        top.addSpacing(SPACE_L)
        top.addWidget(self.readout, stretch=1)
        layout = self.content_layout
        layout.setContentsMargins(SPACE_S, SPACE_S, SPACE_S, SPACE_S)
        top.setContentsMargins(0, 0, 0, 0)
        layout.addLayout(top)
        layout.addWidget(self.status_label)
        layout.addWidget(self.view, stretch=1)
        self.refresh()
        self.selection.changed.connect(self._show_selection)

    # --- the profile ---------------------------------------------------------------------

    def refresh(self) -> None:
        """Compute the curve from the source record as it is now."""
        record = self.source_record()
        length = len(record) if record is not None else 0
        if record is None or length < MIN_WINDOW:
            self.profile = None
            self.view.set_profile(None)
            if record is not None:
                self.status_label.setText(
                    self.tr("A curve needs at least {0} bases; this record has {1}.").format(
                        QLocale().toString(MIN_WINDOW), QLocale().toString(length)
                    )
                )
            self.status_label.setVisible(record is not None)
            self.readout.clear()
            return
        self._settings_shown = True
        window = self.window_box.value() or default_window(length)
        self.window_box.setRange(MIN_WINDOW, min(MAX_WINDOW, length))
        self.window_box.setValue(min(window, self.window_box.maximum()))
        window = self.window_box.value()
        step = self.step_box.value() or default_step(window)
        self.step_box.setRange(1, window)
        self.step_box.setValue(min(step, window))
        self._settings_shown = False
        self.status_label.setVisible(False)
        self.profile = gc_profile(
            record.sequence,
            circular=record.is_circular,
            window=self.window_box.value(),
            step=self.step_box.value(),
        )
        self.view.set_profile(self.profile)
        self._show_selection()
        self._show_window(-1)

    def _on_settings_changed(self) -> None:
        if not self._settings_shown:
            self.refresh()

    # --- reading and selecting ---------------------------------------------------------

    def window_location(self, index: int) -> Location | None:
        """Where the bases of one window lie, over the origin as two segments."""
        profile = self.profile
        if profile is None or not 0 <= index < len(profile.fractions):
            return None
        start = profile.start(index)
        end = start + profile.window
        if end <= profile.length:
            return Location.simple(start, end)
        return Location((Segment(start, profile.length), Segment(0, end - profile.length)))

    def window_bases(self, index: int) -> str:
        """The bases of one window, read from the record itself."""
        record = self.source_record()
        location = self.window_location(index)
        if record is None or location is None:
            return ""
        return record.extract(location)

    def _show_window(self, index: int) -> None:
        """Name the window under the pointer; without one, the whole molecule."""
        profile = self.profile
        if profile is None:
            return
        record = self.source_record()
        if index < 0:
            if record is None:
                return
            overall = gc_content(record.sequence)
            self.readout.setText(self.tr("Whole molecule: {0}").format(gc_text(overall)))
            self.readout.setToolTip(gc_tooltip(overall))
            return
        location = self.window_location(index)
        if location is None:
            return
        gc = gc_content(self.window_bases(index))
        self.readout.setText(f"{location.to_insdc()} \u00b7 {gc_text(gc)}")
        self.readout.setToolTip(gc_tooltip(gc))

    def _select_window(self, index: int) -> None:
        location = self.window_location(index)
        if location is not None:
            self.selection.select_location(location)

    def _show_selection(self) -> None:
        location = self.selection.location
        profile = self.profile
        if location is None or profile is None:
            self.view.set_selected(None)
            return
        segments = location.segments
        # A selection over the origin: one segment ends the molecule, another starts it.
        # Any other many-segment location (a join on the reverse strand) is spanned.
        over_origin = (
            len(segments) > 1
            and any(segment.end == profile.length for segment in segments)
            and any(segment.start == 0 for segment in segments)
        )
        if over_origin:
            start = min(s.start for s in segments if s.end == profile.length)
            end = max(s.end for s in segments if s.start == 0)
            self.view.set_selected((start, end))
        else:
            self.view.set_selected((location.start, location.end))

    # --- printing --------------------------------------------------------------------------

    def print_caption(self) -> str:
        """What the printed page says it shows: the record, the window and the step."""
        profile = self.profile
        if profile is None:
            return self.title()
        locale = QLocale()
        return self.tr("{0} \u00b7 window {1} bp, step {2} bp").format(
            self.title(), locale.toString(profile.window), locale.toString(profile.step)
        )

    def print_contents(self) -> None:
        """Print the curve (Ctrl+P while the tab is shown)."""
        if self.profile is not None:
            caption = self.print_caption()
            self.main_window._ask_and_print(
                self, lambda printer: self.view.print_to(printer, caption)
            )
