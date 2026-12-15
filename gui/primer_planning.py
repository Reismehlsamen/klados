"""Primer planning for the main window: primers checked on the whole sequence, pairs for
several regions at once, and sequencing primers along a construct.

The work is done in core (``core/analysis/primer_check.py``, ``primer_plan.py`` and
``sequencing_primers.py``); this object takes what it needs from the main window through
its public interface only: the record shown (``current_record``, ``record_kind()``), the
selection (``selection``, ``design_region()``), the reaction conditions and binding rules
(``primer_conditions``, ``binding_rules``, ``polymerase_profile``) and the primer list
(``primer_list``, ``add_primers``). It keeps the settings of its dialogs, in the session and,
through ``gui/settings.py``, for the next one; what one run chose (regions, enzymes, vector)
is not kept.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import replace
from typing import TYPE_CHECKING

from PySide6.QtCore import QLocale, QObject
from PySide6.QtGui import QAction
from PySide6.QtWidgets import QMenu, QWidget

from core.analysis import RecordKind
from core.analysis.polymerase import AnnealingSuggestion
from core.analysis.primer import Conditions, DesignSettings
from core.analysis.primer_check import PairCheck, SiteCheck, check_pair, check_primers
from core.analysis.primer_plan import BatchEntry, DesignTarget, design_batch, target_for
from core.analysis.restriction import Enzyme
from core.analysis.sequencing_primers import (
    SequencingPlan,
    WalkSettings,
    design_sequencing_primers,
)
from core.cloning.assembly import (
    AssemblyPrimerPair,
    design_assembly_primers,
    vector_backbone,
)
from core.cloning.construct import Part
from core.cloning.golden_gate import (
    GoldenGatePlan,
    GoldenGatePrimerPair,
    design_golden_gate_primers,
    golden_gate_vector,
    plan_golden_gate,
    type_iis,
)
from core.cloning.mutagenesis import (
    MAX_SOLUTIONS,
    MutagenesisDesign,
    SilentChange,
    SilentGoal,
    design_mutagenesis_primers,
    silent_changes,
)
from core.cloning.primers import TailedPair, template_part
from core.cloning.restriction_cloning import (
    EnzymeSuitability,
    RestrictionPrimerPair,
    design_restriction_primers,
    rate_enzymes,
)
from core.model import Location, Primer, SequenceRecord, Strand
from gui.primer_plan_dialogs import BatchDesignDialog, SequencingPrimersDialog, base_number
from gui.settings import (
    assembly_overlap,
    batch_design_settings,
    cloning_design_settings,
    restriction_extra_bases,
    save_assembly_overlap,
    save_batch_design_settings,
    save_cloning_design_settings,
    save_restriction_extra_bases,
    save_walk_settings,
    save_walk_uses_primer_list,
    walk_settings,
    walk_uses_primer_list,
)

try:
    from core.cloning.gateway import GatewayPrimerPair, design_gateway_primers
except ModuleNotFoundError:  # left out of the public release while its patent status is open
    design_gateway_primers = None

if TYPE_CHECKING:
    from gui.main_window import MainWindow

Progress = Callable[[int, int], bool]


class PrimerPlanner(QObject):
    """Batch design, sequencing primers and the check of primers on the shown record."""

    def __init__(self, window: MainWindow) -> None:
        super().__init__(window)
        self._window = window
        self.batch_settings, self.batch_exact_ends = batch_design_settings()
        self.walk_settings = walk_settings()
        self.walk_uses_primer_list = walk_uses_primer_list()
        self.cloning_settings = cloning_design_settings()
        self.overlap = assembly_overlap()
        self.restriction_extra = restriction_extra_bases()

    # ------------------------------------------------------------------ the record

    def record(self) -> SequenceRecord | None:
        """The record primers are planned on: the one shown, if it is a sequence (not a
        primer or a read)."""
        window = self._window
        record = window.current_record
        if record is None or window.record_kind().kind is not RecordKind.SEQUENCE:
            return None
        return record

    def can_plan(self) -> bool:
        return self.record() is not None

    def _require(self) -> SequenceRecord:
        record = self.record()
        if record is None:
            raise ValueError(self.tr("Open a sequence first."))
        return record

    # ------------------------------------------------------------------ check

    def check(self, first: str, second: str = "") -> SiteCheck | PairCheck | None:
        """Where a primer (or a pair, with ``second``) binds on the shown record, with
        the binding rules of the settings; None if no sequence is shown.

        Raises:
            ValueError: if a primer is not DNA.
        """
        record = self.record()
        if record is None or not first:
            return None
        rules = self._window.binding_rules
        if second:
            return check_pair(
                record.sequence, first, second, circular=record.is_circular, rules=rules
            )
        [result] = check_primers(record.sequence, [first], circular=record.is_circular, rules=rules)
        return result

    # ------------------------------------------------------------------ batch

    def batch_targets(self) -> list[tuple[DesignTarget, str]]:
        """Regions offered for a batch, with what each is: the selection, if there is one,
        then the features (:meth:`feature_targets`)."""
        targets: list[tuple[DesignTarget, str]] = []
        region = self._window.design_region()
        if region is not None and self.record() is not None:
            targets.append((DesignTarget(self.tr("selection"), *region), self.tr("selection")))
        return targets + self.feature_targets()

    def feature_targets(self) -> list[tuple[DesignTarget, str]]:
        """Every feature but ``source`` as a region with its type, in the order of the
        record; a feature with the same place and name as an earlier one is left out."""
        record = self.record()
        if record is None:
            return []
        targets: list[tuple[DesignTarget, str]] = []
        seen = set()
        for feature in record.features:
            if feature.type == "source" or feature.location.length == 0:
                continue
            target = target_for(feature.label, feature.location, record.is_circular)
            if target in seen:  # a gene and its CDS, say: one is enough
                continue
            seen.add(target)
            targets.append((target, feature.type))
        return targets

    def design_batch(
        self,
        targets: Sequence[DesignTarget],
        *,
        exact_ends: bool | None = None,
        settings: DesignSettings | None = None,
        progress: Progress | None = None,
    ) -> list[BatchEntry]:
        """The best checked pair for each target on the shown record. The settings given
        are kept for the next batch.

        Raises:
            ValueError: if no sequence is shown or the settings contradict each other.
        """
        record = self._require()
        if settings is not None:
            self.batch_settings = settings
        if exact_ends is not None:
            self.batch_exact_ends = exact_ends
        save_batch_design_settings(self.batch_settings, self.batch_exact_ends)
        return design_batch(
            record.sequence,
            targets,
            circular=record.is_circular,
            exact_ends=self.batch_exact_ends,
            settings=replace(self.batch_settings, pairs=1),
            conditions=self._window.primer_conditions,
            rules=self._window.binding_rules,
            progress=progress,
        )

    def batch_primers(self, entries: Sequence[BatchEntry]) -> list[Primer]:
        """The best pair of each entry as primers ``name-F`` and ``name-R``."""
        record = self.record()
        source = record.name if record is not None else ""
        primers = []
        for entry in entries:
            best = entry.best
            if best is None:
                continue
            pair, _ = best
            description = self.tr("designed for {0} on {1}, product {2} bp").format(
                entry.target.name, source, QLocale().toString(pair.product_size)
            )
            primers.append(Primer(f"{entry.target.name}-F", pair.forward.sequence, description))
            primers.append(Primer(f"{entry.target.name}-R", pair.reverse.sequence, description))
        return primers

    # ------------------------------------------------------------------ sequencing

    def sequencing_region(self) -> tuple[int, int] | None:
        """The selected region, or None for the whole record."""
        return self._window.design_region()

    def design_sequencing(
        self,
        region: tuple[int, int] | None = None,
        settings: WalkSettings | None = None,
        progress: Progress | None = None,
        *,
        use_primer_list: bool | None = None,
    ) -> SequencingPlan:
        """Sequencing primers along ``region`` of the shown record (None: all of it). The
        settings given are kept for the next walk, also for the next session. Their strands
        do not count: a region up to the read length gets forward primers only, a longer
        one forward primers from its start and reverse ones from its end.

        With ``use_primer_list`` (default: as the last time) the primers of the lab's
        list that bind in the right places are taken, and only the gaps are designed.

        Raises:
            ValueError: if no sequence is shown or the region does not fit.
        """
        record = self._require()
        if not len(record):
            raise ValueError(self.tr("The sequence is empty."))
        if settings is not None:
            self.walk_settings = settings
            save_walk_settings(settings)
        if use_primer_list is not None:
            self.walk_uses_primer_list = use_primer_list
            save_walk_uses_primer_list(use_primer_list)
        if region is None:
            region = (0, 0) if record.is_circular else (0, len(record))
        start, end = region
        size = ((end - start) % len(record) or len(record)) if record.is_circular else end - start
        # One read covers a region up to its length; longer ones are read from both ends,
        # the strands sharing it (WalkSettings.overlap).
        settings = replace(
            self.walk_settings, forward=True, reverse=size > self.walk_settings.read_length
        )
        return design_sequencing_primers(
            record.sequence,
            *region,
            circular=record.is_circular,
            settings=settings,
            conditions=self._window.primer_conditions,
            rules=self._window.binding_rules,
            existing=self._window.primer_list() if self.walk_uses_primer_list else (),
            progress=progress,
        )

    def has_primer_list(self) -> bool:
        """Whether the lab's primer list has any primer."""
        return bool(self._window.primer_list())

    def sequencing_names(self, plan: SequencingPlan, prefix: str) -> list[str]:
        """A name for each primer of a plan: a primer of the list keeps its own; a new one
        is ``prefix-F1``, ``prefix-F2`` ... or ``prefix-R1`` ..., counted per strand in
        reading order over the new primers only, so that the list gets no gaps."""
        counts = {Strand.FORWARD: 0, Strand.REVERSE: 0}
        names = []
        for primer in plan.primers:
            if primer.existing is not None:
                names.append(primer.existing.name)
                continue
            counts[primer.strand] += 1
            letter = "F" if primer.strand is Strand.FORWARD else "R"
            names.append(f"{prefix}-{letter}{counts[primer.strand]}")
        return names

    def sequencing_primers(self, plan: SequencingPlan, prefix: str) -> list[Primer]:
        """The primers of a plan that have to be ordered, named as in
        :meth:`sequencing_names`. Primers taken from the lab's list are not among them:
        they are what the user already has, and adding or ordering them again would
        duplicate them."""
        record = self.record()
        source = record.name if record is not None else ""
        primers = []
        for name, primer in zip(self.sequencing_names(plan, prefix), plan.primers, strict=True):
            if primer.existing is not None:
                continue
            base = primer.three_prime_end
            if record is not None:
                base = base_number(base, primer.strand, len(record), record.is_circular)
            description = self.tr("sequencing primer for {0}, 3' end at {1}").format(
                source, QLocale().toString(base)
            )
            primers.append(Primer(name, primer.primer.sequence, description))
        return primers

    # ------------------------------------------------------------------ cloning

    def enzymes(self) -> list[Enzyme]:
        """The enzymes of the chosen selection, as the enzyme table uses them."""
        return list(self._window.analysis.enzymes)

    def methylation(self) -> list[str]:
        return sorted(self._window.analysis.methylation)

    def vector_choices(self) -> list[tuple[str, SequenceRecord]]:
        """Every record of every open file, as a name to show and the record itself.

        The name tells the file and the record apart where that is needed, so that a
        vector can be picked from another tab as well.
        """
        choices: list[tuple[str, SequenceRecord]] = []
        for file in self._window.open_files.files:
            records = file.document.records
            for index, record in enumerate(records):
                label = record.name or self.tr("record {0}").format(index + 1)
                if len(records) > 1:
                    label = f"{file.document.path.name}: {label}"
                choices.append((label, record))
        return choices

    def rate_cloning_enzymes(
        self, insert: str, vector: SequenceRecord | None = None
    ) -> list[EnzymeSuitability]:
        """Judge the enzymes of the chosen selection for cloning this insert."""
        return rate_enzymes(
            insert,
            self.enzymes(),
            vector=vector.sequence if vector is not None else None,
            vector_circular=vector.is_circular if vector is not None else True,
            methylation=self.methylation(),
        )

    def insert_region(self) -> tuple[int, int] | None:
        """The region to clone: the selection, as for the PCR design."""
        return self._window.design_region()

    def insert_sequence(self, region: tuple[int, int]) -> str:
        """The bases of a region of the shown record, across the origin if need be."""
        record = self._require()
        start, end = region
        length = len(record)
        size = (end - start) % length if record.is_circular else end - start
        return template_part(record.sequence, start, size, record.is_circular)

    def design_restriction(
        self,
        region: tuple[int, int],
        forward: Enzyme,
        reverse: Enzyme,
        *,
        forward_extra: int | None = None,
        reverse_extra: int | None = None,
        settings: DesignSettings | None = None,
    ) -> list[RestrictionPrimerPair]:
        """Cloning primers with restriction tails for the region of the shown record.

        Raises:
            ValueError: if no sequence is shown or primer3 cannot work with the input.
        """
        record = self._require()
        if settings is not None:
            self.cloning_settings = settings
            save_cloning_design_settings(settings)
        if forward_extra is not None and reverse_extra is not None:
            self.restriction_extra = forward_extra, reverse_extra
            save_restriction_extra_bases(forward_extra, reverse_extra)
        return design_restriction_primers(
            record.sequence,
            *region,
            forward,
            reverse,
            circular=record.is_circular,
            forward_extra=forward_extra,
            reverse_extra=reverse_extra,
            settings=self.cloning_settings,
            conditions=self._window.primer_conditions,
            rules=self._window.binding_rules,
        )

    def backbone_of(self, vector: SequenceRecord, start: int, end: int) -> str:
        """What stays of a vector when ``vector[start:end]`` makes way.

        Raises:
            ValueError: if the stretch does not fit the vector.
        """
        return vector_backbone(vector.sequence, start, end, circular=vector.is_circular)

    def design_assembly(
        self,
        region: tuple[int, int],
        backbone: str,
        *,
        overlap: int | None = None,
        settings: DesignSettings | None = None,
    ) -> list[AssemblyPrimerPair]:
        """Gibson or HiFi primers for the region of the shown record.

        Raises:
            ValueError: if no sequence is shown, the overlap does not fit, or primer3
                cannot work with the input.
        """
        record = self._require()
        if settings is not None:
            self.cloning_settings = settings
            save_cloning_design_settings(settings)
        if overlap is not None:
            self.overlap = overlap
            save_assembly_overlap(overlap)
        return design_assembly_primers(
            record.sequence,
            *region,
            backbone,
            circular=record.is_circular,
            overlap=self.overlap,
            settings=self.cloning_settings,
            conditions=self._window.primer_conditions,
            rules=self._window.binding_rules,
        )

    def design_gateway(
        self,
        region: tuple[int, int],
        *,
        settings: DesignSettings | None = None,
    ) -> list[GatewayPrimerPair]:
        """Primers with attB tails that amplify the region of the shown record for a BP.

        Raises:
            ValueError: if no sequence is shown or primer3 cannot work with the input.
        """
        record = self._require()
        if settings is not None:
            self.cloning_settings = settings
            save_cloning_design_settings(settings)
        return design_gateway_primers(
            record.sequence,
            *region,
            circular=record.is_circular,
            settings=self.cloning_settings,
            conditions=self._window.primer_conditions,
            rules=self._window.binding_rules,
        )

    def design_mutagenesis(
        self,
        start: int,
        end: int,
        replacement: str = "",
        *,
        settings: DesignSettings | None = None,
    ) -> MutagenesisDesign:
        """Back-to-back primers that change the shown record.

        Raises:
            ValueError: if no sequence is shown or the change cannot be made.
        """
        record = self._require()
        if settings is not None:
            self.cloning_settings = settings
            save_cloning_design_settings(settings)
        return self._mutagenesis(record, start, end, replacement)

    def _mutagenesis(
        self, record: SequenceRecord, start: int, end: int, replacement: str
    ) -> MutagenesisDesign:
        return design_mutagenesis_primers(
            record.sequence,
            start,
            end,
            replacement,
            circular=record.is_circular,
            settings=self.cloning_settings,
            conditions=self._window.primer_conditions,
            rules=self._window.binding_rules,
        )

    def design_silent(
        self,
        start: int,
        end: int,
        enzyme: Enzyme,
        goal: SilentGoal,
        *,
        settings: DesignSettings | None = None,
        limit: int = MAX_SOLUTIONS,
    ) -> list[tuple[SilentChange, MutagenesisDesign]]:
        """The silent ways to add or remove a site of ``enzyme``, each with its primers.

        Raises:
            ValueError: if no sequence is shown, the stretch has no reading frame, or no
                silent change reaches the goal.
        """
        record = self._require()
        if settings is not None:
            self.cloning_settings = settings
            save_cloning_design_settings(settings)
        return [
            (change, self._mutagenesis(record, change.start, change.end, change.replacement))
            for change in silent_changes(
                record, start, end, enzyme, goal, settings=self.cloning_settings, limit=limit
            )
        ]

    def golden_gate_enzymes(self) -> list[Enzyme]:
        """The enzymes of the chosen selection that can do Golden Gate."""
        usable = []
        for enzyme in self.enzymes():
            try:
                type_iis(enzyme)
            except ValueError:
                continue
            usable.append(enzyme)
        return usable

    def golden_gate_vector(self, vector: SequenceRecord, enzyme: Enzyme) -> Part:
        """The destination vector as a part, cut as DNA grown with the chosen methylation.

        Raises:
            ValueError: if it is not a ring that ``enzyme`` cuts to exactly one piece
                without its sites.
        """
        return golden_gate_vector(vector, enzyme, methylation=self.methylation())

    def design_golden_gate(
        self,
        source: SequenceRecord,
        start: int,
        end: int,
        enzyme: Enzyme,
        left: str,
        right: str,
        *,
        settings: DesignSettings | None = None,
    ) -> list[GoldenGatePrimerPair]:
        """Primers with Golden Gate tails for ``source[start:end]``, fewest problems first.

        Raises:
            ValueError: if primer3 cannot work with the input or an overhang does not fit.
        """
        if settings is not None:
            self.cloning_settings = settings
            save_cloning_design_settings(settings)
        return design_golden_gate_primers(
            source.sequence,
            start,
            end,
            enzyme,
            left,
            right,
            circular=source.is_circular,
            settings=self.cloning_settings,
            conditions=self._window.primer_conditions,
            rules=self._window.binding_rules,
        )

    def plan_golden_gate(self, enzyme: Enzyme, parts: list[Part], name: str) -> GoldenGatePlan:
        """The ring the parts make, the first being the vector (see ``plan_golden_gate``)."""
        return plan_golden_gate(enzyme, parts, name=name, methylation=self.methylation())

    def open_construct(self, record: SequenceRecord, parent: QWidget | None = None) -> bool:
        """Keep a constructed record in a file of its own and show it; see the window."""
        return self._window.open_new_file(record, parent)

    def cloning_primers(self, pair: TailedPair, name: str, what: str) -> list[Primer]:
        """A designed pair as primers ``name-F`` and ``name-R`` for the primer list."""
        record = self.record()
        source = record.name if record is not None else ""
        description = self.tr("{0} for {1}").format(what, source)
        return [
            Primer(f"{name}-F", pair.forward.sequence, description),
            Primer(f"{name}-R", pair.reverse.sequence, description),
        ]

    # ------------------------------------------------------------------ dialogs

    def add_to_primer_list(self, primers: list[Primer]) -> None:
        """Raises ``SequenceFileError`` if the list cannot be written."""
        self._window.add_primers(primers)

    def show_batch_dialog(self) -> None:
        dialog = BatchDesignDialog(self, self._window)
        dialog.exec()
        dialog.deleteLater()

    def show_sequencing_dialog(self) -> None:
        dialog = SequencingPrimersDialog(self, self._window)
        dialog.exec()
        dialog.deleteLater()

    def _show(self, dialog_class) -> None:
        dialog = dialog_class(self, self._window)
        dialog.exec()
        dialog.deleteLater()

    def show_golden_gate_dialog(self) -> None:
        from gui.golden_gate_dialog import GoldenGateDialog  # it imports this module

        self._show(GoldenGateDialog)

    def cloning_menu(self, parent: QWidget | None = None) -> QMenu:
        """The menu of the cloning primer dialogs, with its actions.

        The actions belong to this object, not to the main window: the window only puts
        the menu in its own and lets :meth:`update_actions` enable them.
        """
        menu = QMenu(self.tr("&Cloning Primers"), parent)
        self.restriction_action = QAction(self.tr("With &Restriction Sites..."), self)
        self.restriction_action.setToolTip(
            self.tr("Primers that add a restriction site and a few bases in front of it")
        )
        self.restriction_action.triggered.connect(
            lambda: self._show(_dialogs().RestrictionCloningDialog)
        )
        self.assembly_action = QAction(self.tr("With &Gibson/HiFi Overlaps..."), self)
        self.assembly_action.setToolTip(
            self.tr("Primers whose tails are the ends of a linearised vector")
        )
        self.assembly_action.triggered.connect(lambda: self._show(_dialogs().AssemblyPrimersDialog))
        self.gateway_action = QAction(self.tr("With att&B Tails (Gateway BP)..."), self)
        self.gateway_action.setToolTip(
            self.tr("Primers whose tails are the attB sites a BP reaction recombines")
        )
        self.gateway_action.triggered.connect(lambda: self._show(_dialogs().GatewayPrimersDialog))
        self.gateway_action.setVisible(design_gateway_primers is not None)
        self.mutagenesis_action = QAction(self.tr("For &Mutagenesis..."), self)
        self.mutagenesis_action.setToolTip(
            self.tr("Back-to-back primers that change, insert or delete bases")
        )
        self.mutagenesis_action.triggered.connect(lambda: self._show(_dialogs().MutagenesisDialog))
        self.golden_gate_action = QAction(self.tr("For Golden Gate &Assembly..."), self)
        self.golden_gate_action.setToolTip(
            self.tr("Primers with type IIS tails for several parts, and the ring they make")
        )
        self.golden_gate_action.triggered.connect(self.show_golden_gate_dialog)
        menu.addActions(
            [
                self.restriction_action,
                self.assembly_action,
                self.gateway_action,
                self.mutagenesis_action,
                self.golden_gate_action,
            ]
        )
        self.update_actions()
        return menu

    def update_actions(self) -> None:
        """Enable the cloning actions where they can work: a sequence must be shown, and
        the restriction and assembly dialogs need a region to amplify."""
        region = self.insert_region() is not None
        golden_gate = getattr(self, "golden_gate_action", None)
        if golden_gate is not None:
            golden_gate.setEnabled(self.can_plan())
        for action, needs_region in (
            (getattr(self, "restriction_action", None), True),
            (getattr(self, "assembly_action", None), True),
            (getattr(self, "gateway_action", None), True),
            (getattr(self, "mutagenesis_action", None), False),
        ):
            if action is not None:
                action.setEnabled(self.can_plan() and (region or not needs_region))

    @property
    def conditions(self) -> Conditions:
        return self._window.primer_conditions

    def select(self, location: Location) -> None:
        """Show a location in map and sequence, through the one selection."""
        self._window.selection.select_location(location)

    def annealing(self, entry: BatchEntry) -> AnnealingSuggestion | None:
        """The Ta the current polymerase profile suggests for an entry's best pair."""
        best = entry.best
        if best is None:
            return None
        pair, _ = best
        return self._window.polymerase_profile.suggest_annealing(pair.forward.tm, pair.reverse.tm)


def _dialogs():
    """The cloning dialogs, imported late: they import this module themselves."""
    from gui import cloning_dialogs

    return cloning_dialogs
