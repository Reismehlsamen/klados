"""The virtual digest as a task tab: the gel, its lanes and the fragments of a lane.

A digest tab cuts one record of its source file, the one shown when it opened, and keeps
its own lanes and ladder choice: two tabs on two files cut each their own way. It
computes the digests itself (``core.analysis.record_analysis.analyse``, without ORFs) and
follows edits of the source, a new kind of the record, the methylation and the ladders.

The products of a PCR run in lanes after the digests. A PCR lane is a pair of primers, not
its products: they are simulated again with every change of the source, as the digests are.
Agarose and run time are the tab's, like its ladder: with ``Fit to bands`` the scale follows
the bands, with a percentage it is that of a real run (``gui/gel_layout.py``).
A click on a band or a row marks the fragment here; a double click shows the source with
the bases of the fragment selected, since a selection in a hidden map would be unseen.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from typing import TYPE_CHECKING

from PySide6.QtCore import QCoreApplication, QItemSelectionModel, QLocale, Qt
from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QDoubleSpinBox,
    QLabel,
    QListWidget,
    QSpinBox,
    QSplitter,
    QTableView,
    QVBoxLayout,
    QWidget,
)

from core.analysis import (
    Digest,
    Enzyme,
    Fragment,
    Ladder,
    RecordKind,
    classify,
    rebase_enzymes,
)
from core.analysis.ladder import LADDER_AUTOMATIC, LADDER_NONE, chosen_ladder_names, ladder_key
from core.analysis.record_analysis import AnalysisSettings, RecordAnalysis, analyse
from core.cloning.pcr import PcrResult, simulate_pcr
from core.model import Primer, SequenceRecord
from gui.digest_dialogs import LaneDialog
from gui.fragment_table import FragmentTableModel
from gui.gel_layout import MAX_AGAROSE, MIN_AGAROSE, REFERENCE_MINUTES, GelRun
from gui.gel_view import GelLane, GelWidget
from gui.i18n import message_text
from gui.panel import Panel, secondary, tool_button
from gui.settings import ladder_defaults
from gui.spacing import SPACE_M, SPACE_S
from gui.table_style import style_table
from gui.tabs.base import TaskTab

if TYPE_CHECKING:
    from gui.main_window import MainWindow
    from gui.open_files import OpenFile


def digest_title() -> str:
    return QCoreApplication.translate("DigestTab", "Digest")


def ask_for_lanes(
    parent: QWidget,
    counts: Mapping[str, int],
    title: str,
    chosen: list[str],
    *,
    propose: bool,
    action: str,
) -> list[tuple[Enzyme, ...]] | None:
    """Run the enzyme dialog; the lanes asked for, or ``None`` if it was cancelled."""
    dialog = LaneDialog(
        rebase_enzymes().enzymes,
        counts,
        chosen=chosen,
        propose=propose,
        title=title,
        action=action,
        parent=parent,
    )
    accepted = dialog.exec() == QDialog.DialogCode.Accepted
    lanes = dialog.lanes()
    dialog.deleteLater()
    return lanes if accepted else None


class DigestTab(TaskTab):
    def __init__(self, window: MainWindow, source: OpenFile | None) -> None:
        super().__init__(window, source, digest_title)
        #: The record of the source that is cut, fixed when the tab opens.
        shown = source is None or source is window.open_files.current
        self.index = window.current_index if shown else source.record_index
        self._lanes: tuple[tuple[Enzyme, ...], ...] = ()
        #: ``LADDER_AUTOMATIC``, ``LADDER_NONE`` or :func:`ladder_key` of a ladder.
        self.ladder_choice = LADDER_AUTOMATIC
        self._result = RecordAnalysis(None, RecordKind.SEQUENCE, AnalysisSettings(orfs=None))
        self._ladders_before = 0  # ladder lanes left of the first sample lane
        #: The primer pair of each PCR lane and what they make on the record now.
        self._pcr: tuple[tuple[Primer, Primer], ...] = ()
        self._pcr_results: tuple[PcrResult, ...] = ()
        #: Percent of agarose of the gel, or ``None`` to fit the scale to the bands.
        self.agarose: float | None = None
        self.minutes = REFERENCE_MINUTES

        self.gel = GelWidget()
        self.gel.band_clicked.connect(self._on_band_clicked)
        self.gel.band_double_clicked.connect(
            lambda gel_lane, band: self._show_in_source(gel_lane - self._ladders_before, band)
        )
        self.ladder_combo = QComboBox()
        self.ladder_combo.setToolTip(self.tr("Which ladder runs next to the digests"))
        self.ladder_combo.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToContents)
        self.ladder_combo.activated.connect(
            lambda row: self.set_ladder_choice(self.ladder_combo.itemData(row))
        )
        # Below the least agarose there is data for stands "Fit to bands".
        self.agarose_box = QDoubleSpinBox()
        self.agarose_box.setDecimals(1)
        self.agarose_box.setSingleStep(0.1)
        self.agarose_box.setRange(round(MIN_AGAROSE - 0.1, 1), MAX_AGAROSE)
        self.agarose_box.setSuffix(" %")
        self.agarose_box.setSpecialValueText(self.tr("Fit to bands"))
        self.agarose_box.setToolTip(
            self.tr("Agarose of the gel; the scale then follows a real run, not the bands")
        )
        self.minutes_box = QSpinBox()
        self.minutes_box.setRange(10, 240)
        self.minutes_box.setSingleStep(5)
        self.minutes_box.setSuffix(self.tr(" min"))
        self.minutes_box.setValue(round(REFERENCE_MINUTES))
        self.minutes_box.setEnabled(False)
        self.minutes_box.setToolTip(
            self.tr(
                "Run time: after {0} minutes the smallest fragment the agarose separates "
                "has reached the end of the gel"
            ).format(round(REFERENCE_MINUTES))
        )
        self.agarose_box.valueChanged.connect(self._on_run_changed)
        self.minutes_box.valueChanged.connect(self._on_run_changed)
        self.gel_panel = Panel(self.tr("Gel"), self.gel)
        self.gel_panel.add_tool(self.ladder_combo)
        self.gel_panel.add_tool(self.agarose_box)
        self.gel_panel.add_tool(self.minutes_box)
        self.gel_panel.add_tool_separator()
        for action in (window.export_gel_action, window.print_gel_action, window.ladders_action):
            self.gel_panel.add_tool(tool_button(action))

        self.lane_list = QListWidget()
        self.lane_list.setSpacing(2)
        self.lane_list.currentRowChanged.connect(self._on_lane_changed)
        self.lane_list.itemDoubleClicked.connect(lambda _: self.edit_current_lane())
        self.lanes_panel = Panel(self.tr("Lanes"), self.lane_list)
        # The lane commands are the window's, for the palette; they act on the tab in front.
        self.lanes_panel.add_tool(tool_button(window.digest_enzymes_action, text=True))
        self.lanes_panel.add_tool_separator()
        for action in (window.add_lane_action, window.edit_lane_action, window.remove_lane_action):
            self.lanes_panel.add_tool(tool_button(action))

        self.fragment_model = FragmentTableModel(self)
        self.fragment_view = QTableView()
        self.fragment_view.setModel(self.fragment_model)
        style_table(self.fragment_view)
        self.fragment_view.selectionModel().currentRowChanged.connect(self._on_row_changed)
        self.fragment_view.doubleClicked.connect(
            lambda index: self._show_in_source(
                self.current_lane(), self.fragment_model.fragment_index(index.row())
            )
        )
        # A PCR lane has no fragments: its products, in words, take the table's place.
        self.pcr_label = QLabel()
        self.pcr_label.setWordWrap(True)
        self.pcr_label.setAlignment(Qt.AlignmentFlag.AlignTop | Qt.AlignmentFlag.AlignLeft)
        self.pcr_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.pcr_label.setContentsMargins(SPACE_M + 2, SPACE_S, SPACE_S, SPACE_S)
        self.pcr_label.hide()
        fragments_body = QWidget()
        fragments_layout = QVBoxLayout(fragments_body)
        fragments_layout.setContentsMargins(0, 0, 0, 0)
        fragments_layout.setSpacing(0)
        fragments_layout.addWidget(self.fragment_view)
        fragments_layout.addWidget(self.pcr_label, stretch=1)
        self.fragments_panel = Panel(self.tr("Fragments"), fragments_body)

        # Lanes on the left, the gel in the middle with the fragments of the chosen lane
        # under it: the gel gets the most room, and a band and its row sit near each other.
        centre = QSplitter(Qt.Orientation.Vertical)
        centre.addWidget(self.gel_panel)
        centre.addWidget(self.fragments_panel)
        centre.setStretchFactor(0, 3)
        centre.setStretchFactor(1, 1)
        centre.setSizes([470, 170])
        body = QSplitter(Qt.Orientation.Horizontal)
        body.addWidget(self.lanes_panel)
        body.addWidget(centre)
        body.setStretchFactor(0, 0)
        body.setStretchFactor(1, 1)
        body.setSizes([300, 680])
        for splitter in (centre, body):
            splitter.setHandleWidth(SPACE_S)
            splitter.setChildrenCollapsible(False)
        self.blocked_label = secondary(QLabel())
        self.blocked_label.setWordWrap(True)
        self.blocked_label.hide()
        self.content_layout.setContentsMargins(SPACE_S, SPACE_S, SPACE_S, SPACE_S)
        self.content_layout.addWidget(body)
        self.content_layout.addWidget(self.blocked_label)

        window.ladders.changed.connect(self._on_ladders_changed)
        self._fill_ladder_choices()
        self.refresh()

    # ------------------------------------------------------------------ the digests

    @property
    def record(self) -> SequenceRecord | None:
        """The record as it was cut last."""
        return self._result.record

    @property
    def cuts_apply(self) -> bool:
        """Whether restriction enzymes cut the record (double-stranded DNA)."""
        return self._result.cuts_apply

    @property
    def lanes(self) -> list[tuple[Enzyme, ...]]:
        """The enzymes of each lane, none for the uncut molecule."""
        return list(self._lanes)

    @property
    def digests(self) -> tuple[Digest, ...]:
        """The record cut as each lane says; empty if it cannot be cut."""
        return self._result.digests

    def set_lanes(self, lanes: Iterable[Iterable[Enzyme]]) -> None:
        self._lanes = tuple(tuple(lane) for lane in lanes)
        self._cut(self._result.record, self._result.kind)

    def add_lane(self, enzymes: Iterable[Enzyme]) -> None:
        self.set_lanes([*self._lanes, tuple(enzymes)])
        self.set_current_lane(len(self._lanes) - 1)

    def change_lane(self, index: int, enzymes: Iterable[Enzyme]) -> None:
        lanes = self.lanes
        lanes[index] = tuple(enzymes)
        self.set_lanes(lanes)

    def remove_lane(self, index: int) -> None:
        lanes = self.lanes
        del lanes[index]
        self.set_lanes(lanes)

    def lane_title(self, enzymes: tuple[Enzyme, ...]) -> str:
        """What a lane is called: its enzymes, or that nothing cut."""
        return " + ".join(enzyme.name for enzyme in enzymes) or self.tr("Uncut")

    # ------------------------------------------------------------------ PCR lanes

    @property
    def pcr_lanes(self) -> list[tuple[Primer, Primer]]:
        """The primers of each PCR lane, which run after the digests."""
        return list(self._pcr)

    @property
    def pcr_results(self) -> tuple[PcrResult, ...]:
        """What each PCR lane makes on the record now; empty if it cannot be a template."""
        return self._pcr_results

    def add_pcr_lane(self, first: Primer, second: Primer) -> None:
        """Add a lane with the products of two primers and show it chosen."""
        self._pcr = (*self._pcr, (first, second))
        self._cut(self._result.record, self._result.kind)
        self.set_current_lane(len(self.digests) + len(self._pcr) - 1)

    def remove_pcr_lane(self, index: int) -> None:
        self._pcr = self._pcr[:index] + self._pcr[index + 1 :]
        self._cut(self._result.record, self._result.kind)

    def pcr_title(self, pair: tuple[Primer, Primer]) -> str:
        return self.tr("PCR {0} + {1}").format(pair[0].name, pair[1].name)

    def current_pcr_lane(self) -> int | None:
        """The PCR lane that is chosen, or ``None`` if a digest or nothing is."""
        row = self.lane_list.currentRow() - len(self.digests)
        return row if 0 <= row < len(self._pcr) else None

    def pcr_text(self, result: PcrResult | None) -> str:
        """What a PCR lane holds in words: each product with its overhangs, then why
        there is none, or what is wrong."""
        if result is None:
            return ""
        lines = [
            self.tr("{0} bp, with overhangs of {1} bases ({2}) and {3} ({4})").format(
                QLocale().toString(product.size),
                QLocale().toString(len(product.forward_overhang)),
                product.forward.name,
                QLocale().toString(len(product.reverse_overhang)),
                product.reverse.name,
            )
            for product in result.products
        ]
        return "\n".join([*lines, *map(message_text, result.problems)])

    # ------------------------------------------------------------------ agarose and run time

    def run(self) -> GelRun | None:
        """The gel as cast and run, or ``None`` if its scale follows the bands."""
        return None if self.agarose is None else GelRun(self.agarose, self.minutes)

    def set_run(self, agarose: float | None, minutes: float | None = None) -> None:
        """Cast the gel with ``agarose`` percent (``None`` to fit the scale to the bands) and
        run it ``minutes``, or as long as before."""
        self.agarose = agarose
        if minutes is not None:
            self.minutes = minutes
        for box, value in (
            (
                self.agarose_box,
                round(self.agarose_box.minimum(), 1) if agarose is None else agarose,
            ),
            (self.minutes_box, round(self.minutes)),
        ):
            box.blockSignals(True)
            box.setValue(value)
            box.blockSignals(False)
        self.minutes_box.setEnabled(agarose is not None)
        self.show_gel()

    def _on_run_changed(self) -> None:
        percent = round(self.agarose_box.value(), 1)
        self.set_run(percent if percent >= MIN_AGAROSE else None, self.minutes_box.value())

    def refresh(self) -> None:
        """Cut the record of the source as it is now, taken as the kind it is now."""
        source = self.source
        if source is None:
            return
        record = source.document.records[self.index]
        overrides = source.kind_overrides
        if self.index in overrides:
            kind = overrides[self.index]
        else:
            kind = classify(record, source.path.name).kind
        self._cut(record, kind)

    def _cut(self, record: SequenceRecord | None, kind: RecordKind) -> None:
        # A detached tab keeps the methylation it was cut with.
        methylation = (
            self._result.settings.methylation
            if self._detached
            else self.main_window.analysis.methylation
        )
        settings = AnalysisSettings(
            methylation=methylation,
            orfs=None,
            lanes=self._lanes,
        )
        self._result = analyse(record, kind, settings, self._result)
        rules = self.main_window.binding_rules
        self._pcr_results = (
            tuple(simulate_pcr(record, *pair, rules=rules) for pair in self._pcr)
            if record is not None and self._result.cuts_apply
            else ()
        )
        self.show_gel()

    # ------------------------------------------------------------------ ladders

    def set_ladder_choice(self, key: str) -> None:
        """Load another ladder next to the digests, or leave the choice to the settings."""
        self.ladder_choice = key
        index = self.ladder_combo.findData(key)
        if index >= 0:
            self.ladder_combo.setCurrentIndex(index)
        self.show_gel()

    def gel_ladders(self) -> list[Ladder]:
        """The ladders on the gel: the one picked, or those the settings name for the
        sizes of the fragments on it. The one for long fragments comes first."""
        sizes = [fragment.length for cut in self.digests for fragment in cut.fragments]
        sizes += [product.size for result in self._pcr_results for product in result.products]
        names = chosen_ladder_names(self.ladder_choice, sizes, ladder_defaults())
        found = [self.main_window.ladders.get(name) for name in names]
        return [ladder for ladder in found if ladder is not None]

    def _on_ladders_changed(self) -> None:
        self._fill_ladder_choices()
        self.show_gel()

    def _fill_ladder_choices(self) -> None:
        """Fill the ladder chooser with the ladders there are now; keep the choice, or
        go back to automatic if its ladder is gone."""
        combo = self.ladder_combo
        combo.clear()
        combo.addItem(self.tr("Automatic"), LADDER_AUTOMATIC)
        combo.setItemData(
            0,
            self.tr("The ladders named in the settings for the fragment sizes on the gel"),
            Qt.ItemDataRole.ToolTipRole,
        )
        combo.addItem(self.tr("No ladder"), LADDER_NONE)
        ladders = self.main_window.ladders
        for group in (ladders.built_in(), ladders.own()):
            if group:
                combo.insertSeparator(combo.count())
            for ladder in group:
                combo.addItem(ladder.name, ladder_key(ladder.name))
                combo.setItemData(
                    combo.count() - 1, ladder.description, Qt.ItemDataRole.ToolTipRole
                )
        if combo.findData(self.ladder_choice) < 0:
            self.ladder_choice = LADDER_AUTOMATIC
        combo.setCurrentIndex(combo.findData(self.ladder_choice))

    # ------------------------------------------------------------------ what to show

    def show_gel(self) -> None:
        """Draw the gel, the lanes and the fragments of the chosen lane anew."""
        record = self._result.record
        if record is None:
            self._draw("", "", [], [], "")
        elif not self._result.cuts_apply:
            self._draw(
                record.name,
                "",
                [],
                [],
                self.tr("Restriction enzymes cut double-stranded DNA; this record is not."),
            )
        else:
            topology = self.tr("circular") if record.is_circular else self.tr("linear")
            # The methylation the digests were cut with: a detached tab keeps its own.
            methylases = self._result.settings.methylation
            methylated = (
                self.tr("{0} methylated").format("/".join(sorted(methylases)))
                if methylases
                else self.tr("unmethylated")
            )
            lanes = [
                (self.lane_title(enzymes), cut)
                for enzymes, cut in zip(self._lanes, self.digests, strict=True)
            ]
            pcr = [
                (self.pcr_title(pair), [product.size for product in result.products])
                for pair, result in zip(self._pcr, self._pcr_results, strict=True)
            ]
            subtitle = (
                f"{self.main_window.length_text(len(record))}  ·  {topology}  ·  {methylated}"
            )
            if self.agarose is not None:
                subtitle += "  ·  " + self.tr("{0} % agarose, {1} min").format(
                    QLocale().toString(self.agarose, "f", 1), QLocale().toString(self.minutes)
                )
            self._draw(record.name, subtitle, self.gel_ladders(), lanes, pcr=pcr)
        self.main_window.update_digest_actions()

    def _draw(
        self,
        title: str,
        subtitle: str,
        ladders: Sequence[Ladder],
        lanes: Sequence[tuple[str, Digest]],
        message: str = "",
        pcr: Sequence[tuple[str, Sequence[int]]] = (),
    ) -> None:
        """Show the digests of one molecule and the products of PCRs next to the ladders.

        The first ladder runs left of the lanes, any further one right of them. With
        ``message`` there is no gel; the text says why.
        """
        kept = self.lane_list.currentRow()
        self._ladders_before = 1 if ladders else 0

        shown = [GelLane.for_digest(name, digest) for name, digest in lanes]
        shown += [GelLane.for_sizes(name, sizes) for name, sizes in pcr]
        gel_lanes = [GelLane.for_ladder(ladder) for ladder in ladders[:1]]
        gel_lanes += shown
        gel_lanes += [GelLane.for_ladder(ladder) for ladder in ladders[1:]]
        if message or not gel_lanes:
            self.gel.set_message(message or self.tr("Choose enzymes to see their digests."))
        else:
            self.gel.set_gel(title, subtitle, gel_lanes, self.run())

        self.lane_list.blockSignals(True)
        self.lane_list.clear()
        names = [name for name, _ in lanes] + [name for name, _ in pcr]
        for number, (name, lane) in enumerate(zip(names, shown, strict=True), start=1):
            self.lane_list.addItem(f"{number}   {name}")
            self.lane_list.item(number - 1).setToolTip(lane.summary())
        self.lane_list.blockSignals(False)
        self.lanes_panel.set_info(QLocale().toString(len(shown)) if shown else "")
        row = min(kept, len(shown) - 1) if kept >= 0 else (0 if shown else -1)
        self.lane_list.setCurrentRow(row)
        # The row may be the same as before with other fragments in it.
        self._show_fragments(self.lane_list.currentRow())

    def current_lane(self) -> int | None:
        """The digest lane that is chosen, or ``None`` if a PCR lane or nothing is."""
        row = self.lane_list.currentRow()
        return row if 0 <= row < len(self.digests) else None

    def set_current_lane(self, lane: int) -> None:
        self.lane_list.setCurrentRow(lane)

    def select_fragment(self, lane: int, fragment: int) -> None:
        """Show a fragment as picked: its lane, its row in the table, its band."""
        if self._fragment(lane, fragment) is None:
            return
        self.lane_list.setCurrentRow(lane)
        row = self.fragment_model.row_of(fragment)
        if row is None:
            return
        selection = self.fragment_view.selectionModel()
        selection.blockSignals(True)
        index = self.fragment_model.index(row, 0)
        selection.setCurrentIndex(
            index,
            QItemSelectionModel.SelectionFlag.ClearAndSelect
            | QItemSelectionModel.SelectionFlag.Rows,
        )
        selection.blockSignals(False)
        self.fragment_view.scrollTo(index)
        self.fragment_view.viewport().update()
        self.gel.set_selected(lane + self._ladders_before, fragment)

    def selected_fragment(self) -> tuple[int, int] | None:
        """Lane and fragment that are picked, or ``None``."""
        lane = self.current_lane()
        index = self.fragment_view.selectionModel().currentIndex()
        if lane is None or not index.isValid():
            return None
        return lane, self.fragment_model.fragment_index(index.row())

    def gel_lane_of(self, lane: int) -> int:
        """The lane of the gel that a digest runs in; the ladders take lanes too."""
        return lane + self._ladders_before

    def print_contents(self) -> None:
        """Print the gel with its legend."""
        if self.gel.lanes:
            self.main_window._ask_and_print(self, self.gel.print_to)

    # ------------------------------------------------------------------ internals

    def _show_fragments(self, row: int | None) -> None:
        """Show what the lane in this row of the list holds: the fragments of a digest, or
        the products of a PCR in words."""
        digests = self.digests
        digest = digests[row] if row is not None and 0 <= row < len(digests) else None
        pcr = row - len(digests) if row is not None else -1
        result = self._pcr_results[pcr] if 0 <= pcr < len(self._pcr_results) else None
        self.fragment_model.set_digest(digest)
        self.fragments_panel.set_info(
            QLocale().toString(len(digest.fragments)) if digest is not None else ""
        )
        self.blocked_label.setText(self.methylation_text(digest))
        self.blocked_label.setVisible(bool(self.blocked_label.text()))
        shows_pcr = result is not None
        self.pcr_label.setText(self.pcr_text(result))
        self.pcr_label.setVisible(shows_pcr)
        self.fragment_view.setVisible(not shows_pcr)
        self.fragments_panel.title_label.setText(
            self.tr("Products") if shows_pcr else self.tr("Fragments")
        )
        self.gel.set_selected(None, None)

    def methylation_text(self, digest: Digest | None) -> str:
        """What methylation did to a lane: sites left uncut, and cuts it may prevent."""
        if digest is None:
            return ""

        def sites(cuts) -> str:
            texts = []
            for cut in cuts:
                text = f"{cut.enzyme.name} {QLocale().toString(cut.top or digest.length)}"
                if cut.methylation.methylases:
                    text += f" ({'/'.join(cut.methylation.methylases)})"
                texts.append(text)
            return ", ".join(texts)

        parts = []
        if digest.blocked:
            parts.append(
                self.tr("Not cut because of methylation: {0}").format(sites(digest.blocked))
            )
        uncertain = digest.uncertain_cuts
        if uncertain:
            parts.append(
                self.tr("Cut, but methylation may prevent it: {0}").format(sites(uncertain))
            )
        return "\n".join(parts)

    def _on_lane_changed(self, row: int) -> None:
        self._show_fragments(row if row >= 0 else None)
        self.main_window.update_digest_actions()

    def _on_row_changed(self, current, previous) -> None:
        lane = self.current_lane()
        if lane is None or not current.isValid():
            return
        fragment = self.fragment_model.fragment_index(current.row())
        self.gel.set_selected(self.gel_lane_of(lane), fragment)

    def _on_band_clicked(self, gel_lane: int, band: int) -> None:
        self.select_fragment(gel_lane - self._ladders_before, band)  # a ladder's: nothing

    def _fragment(self, lane: int | None, fragment: int) -> Fragment | None:
        """A fragment of a lane, or ``None`` if there is no such (a ladder's band)."""
        digests = self.digests
        if lane is None or not 0 <= lane < len(digests):
            return None
        fragments = digests[lane].fragments
        return fragments[fragment] if 0 <= fragment < len(fragments) else None

    def _show_in_source(self, lane: int | None, fragment: int) -> None:
        """Show the source with the bases of the fragment selected."""
        found = self._fragment(lane, fragment)
        if found is None:
            return
        window = self.main_window
        window.show_source(self)
        if window.open_files.current is not self.source:
            return  # the source was closed
        window.header.record_combo.setCurrentIndex(self.index)
        window.selection.select_location(found.location())

    def _counts(self) -> dict[str, int]:
        return self.main_window.analysis.enzyme_cut_counts(self._result.record)

    def choose_enzymes(self) -> None:
        """Ask for enzymes and put the usual lanes for them on the gel."""
        chosen = list(dict.fromkeys(enzyme.name for lane in self._lanes for enzyme in lane))
        lanes = ask_for_lanes(
            self,
            self._counts(),
            self.tr("Choose Enzymes"),
            chosen,
            propose=True,
            action=self.tr("Digest"),
        )
        if lanes is not None:
            self.set_lanes(lanes)

    def ask_for_lane(self) -> None:
        """Ask for the enzymes of a new lane and add it."""
        lanes = ask_for_lanes(
            self, self._counts(), self.tr("Add Lane"), [], propose=False, action=self.tr("Add Lane")
        )
        if lanes is not None:
            self.add_lane(lanes[0])

    def edit_current_lane(self) -> None:
        """Ask for other enzymes for the lane chosen."""
        index = self.current_lane()
        if index is None or not self._result.cuts_apply:
            return
        chosen = [enzyme.name for enzyme in self._lanes[index]]
        lanes = ask_for_lanes(
            self,
            self._counts(),
            self.tr("Edit Lane"),
            chosen,
            propose=False,
            action=self.tr("Apply"),
        )
        if lanes is not None:
            self.change_lane(index, lanes[0])

    def remove_current_lane(self) -> None:
        index = self.current_lane()
        if index is not None:
            self.remove_lane(index)
            return
        index = self.current_pcr_lane()
        if index is not None:
            self.remove_pcr_lane(index)
