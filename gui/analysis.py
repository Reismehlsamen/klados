"""The analysis of the record on screen, and the choices it depends on.

:class:`Analysis` owns what used to be loose state of the main window: the enzyme
selection or set in use, the cut filter, the methylation of the DNA and the ORF settings.
The computing itself is Qt-free
(``core.analysis.record_analysis``); this object keeps the settings that last between
sessions in the INI file and says when something changed (:attr:`Analysis.changed`).

Every change is a plain method here; the main window forwards its own methods of the same
names and redraws its views when :attr:`changed` fires. The virtual digest keeps its own
lanes and ladder in its tab (``gui/tabs/digest.py``).
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import replace

from PySide6.QtCore import QObject, Signal

from core.analysis import (
    CutFilter,
    CutSite,
    Enzyme,
    RecordKind,
    cut_counts,
    find_cut_sites,
    rebase_enzymes,
)
from core.analysis.frames import FrameProblem
from core.analysis.orf import Orf, OrfSettings
from core.analysis.record_analysis import AnalysisSettings, RecordAnalysis, analyse
from core.model import SequenceRecord
from gui.enzymes import DEFAULT_CHOICE, EnzymeSets
from gui.settings import methylation, orf_settings, save_methylation, save_orf_settings


class Analysis(QObject):
    """Settings and results of the analyses of the current record."""

    # Fires after the results changed, for whatever reason.
    changed = Signal()

    def __init__(self, enzyme_sets: EnzymeSets, parent: QObject | None = None):
        super().__init__(parent)
        self._enzyme_sets = enzyme_sets
        self._enzyme_choice = DEFAULT_CHOICE
        self._settings = AnalysisSettings(
            enzymes=tuple(enzyme_sets.enzymes(DEFAULT_CHOICE)[0]),
            methylation=methylation(),
            orfs=orf_settings(),
        )
        self._result = RecordAnalysis(None, RecordKind.SEQUENCE, self._settings)

    # ------------------------------------------------------------------ the record

    @property
    def result(self) -> RecordAnalysis:
        return self._result

    @property
    def record(self) -> SequenceRecord | None:
        return self._result.record

    def set_record(
        self,
        record: SequenceRecord | None,
        kind: RecordKind,
        previous: RecordAnalysis | None = None,
    ) -> None:
        """Analyse another record, or the current one after an edit or a new kind.

        ``previous`` is an analysis of this record kept from before, for example when
        its file is shown again: what is still valid is taken from it instead of from
        the analysis of the record shown last.
        """
        self._update(record, kind, self._settings, previous)

    @property
    def cuts_apply(self) -> bool:
        """Whether restriction enzymes cut the current record (double-stranded DNA)."""
        return self._result.cuts_apply

    # ------------------------------------------------------------------ enzymes

    @property
    def enzyme_choice(self) -> str:
        """Key of the enzyme selection or set in use (see ``EnzymeSets.choices``)."""
        return self._enzyme_choice

    @property
    def enzymes(self) -> tuple[Enzyme, ...]:
        return self._settings.enzymes

    def set_enzyme_choice(self, key: str) -> list[str]:
        """Use another selection or set; returns the names the enzyme data do not know."""
        self._enzyme_choice = key
        enzymes, missing = self._enzyme_sets.enzymes(key)
        self._change(enzymes=tuple(enzymes))
        return missing

    @property
    def cut_filter(self) -> CutFilter:
        return self._settings.cut_filter

    def set_cut_filter(self, cut_filter: CutFilter) -> None:
        self._change(cut_filter=cut_filter)

    @property
    def methylation(self) -> frozenset[str]:
        """The methylases assumed to have modified the DNA (Dam, Dcm)."""
        return self._settings.methylation

    def set_methylation(self, methylases: Iterable[str]) -> None:
        """Kept for the next session."""
        methylases = frozenset(methylases)
        save_methylation(methylases)
        self._change(methylation=methylases)

    @property
    def cut_sites(self) -> tuple[CutSite, ...]:
        """Every cut of the chosen enzymes, blocked ones included, before filtering."""
        return self._result.cut_sites

    @property
    def listed(self) -> tuple[tuple[Enzyme, int], ...]:
        """The enzymes that pass the cut filter, with how often they cut."""
        return self._result.listed

    @property
    def shown_cuts(self) -> tuple[CutSite, ...]:
        """The cuts of the enzymes that pass the cut filter."""
        return self._result.shown_cuts

    def enzyme_cut_counts(self, record: SequenceRecord | None = None) -> dict[str, int]:
        """How often every enzyme of the enzyme data cuts a record, by default the current
        one, by name.

        Counted like the enzyme table and the digest: a site that methylation blocks is
        no cut. Searches all of REBASE, so it is meant for a dialog, not for every edit.
        """
        if record is None:
            record = self.record
        if record is None:
            return {}
        enzymes = rebase_enzymes().enzymes
        cuts = find_cut_sites(
            record.sequence, enzymes, circular=record.is_circular, methylation=self.methylation
        )
        return {enzyme.name: count for enzyme, count in cut_counts(enzymes, cuts).items()}

    # ------------------------------------------------------------------ ORFs

    @property
    def orf_settings(self) -> OrfSettings:
        return self._settings.orfs

    def set_orf_settings(self, settings_: OrfSettings) -> None:
        """Kept for the next session."""
        save_orf_settings(settings_)
        self._change(orfs=settings_)

    @property
    def orfs(self) -> tuple[Orf, ...]:
        return self._result.orfs

    @property
    def open_frames(self) -> tuple[int, ...]:
        """Frames of a circular record without any stop codon, which have no ORF."""
        return self._result.open_frames

    @property
    def frame_problems(self) -> tuple[FrameProblem, ...]:
        """CDS features of the record whose reading frame is broken."""
        return self._result.frame_problems

    # ------------------------------------------------------------------ computing

    def _change(self, **changes) -> None:
        self._update(self._result.record, self._result.kind, replace(self._settings, **changes))

    def _update(
        self,
        record: SequenceRecord | None,
        kind: RecordKind,
        settings: AnalysisSettings,
        previous: RecordAnalysis | None = None,
    ) -> None:
        self._settings = settings
        self._result = analyse(record, kind, settings, previous or self._result)
        self.changed.emit()
