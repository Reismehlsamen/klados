"""What the pairwise alignment window works with: the sequences one can choose, the
settings, and the last result.

The choices are offered afresh whenever they are looked at (``candidates``): the record
the main window shows, the stretch selected in it, each feature's bases and, for a CDS,
its protein, and the sequences read from files or pasted, which stay for the session.
The records of files open in other tabs are offered whole.
A choice is kept by its key, so that "the current record" still means the current one
after an edit. Nothing is written to any record; the result is only shown.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from PySide6.QtCore import QLocale, QObject, Signal

from core.align import (
    AlignSource,
    PairwiseRun,
    PairwiseSettings,
    SequenceKind,
    align_pair,
    source_from_feature,
    source_from_location,
    source_from_record,
    sources_from_file,
    sources_from_text,
)
from core.align.pairwise import orient_circular
from core.io import SequenceFileError
from core.model import Location, SequenceRecord

RECORD = "record"
SELECTION = "selection"


@dataclass(frozen=True, slots=True)
class Candidate:
    key: str  # stays the same while the choice means the same thing
    label: str
    source: AlignSource


class SourceCatalog(QObject):
    """The sequences one can choose: from the records open, and those read from files or
    pasted in this window, which stay for the session."""

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._extra: list[AlignSource] = []

    # ------------------------------------------------------------------ choices

    def candidates(
        self,
        record: SequenceRecord | None,
        selection: Location | None,
        others: Sequence[tuple[str, SequenceRecord]] = (),
    ) -> list[Candidate]:
        """What can be aligned now, in the order it is offered. ``others`` are the records
        of the files open in other tabs, with the name of their tab; they are offered whole."""
        found: list[Candidate] = []
        locale = QLocale()
        if record is not None and len(record):
            found.append(
                Candidate(
                    RECORD,
                    self.tr("{0} (whole record, {1} bp)").format(
                        record.name, locale.toString(len(record))
                    ),
                    source_from_record(record),
                )
            )
            if selection is not None and selection.length and selection.end <= len(record):
                found.append(
                    Candidate(
                        SELECTION,
                        self.tr("Selection {0} ({1} bp)").format(
                            selection.to_insdc(), locale.toString(selection.length)
                        ),
                        source_from_location(record, selection),
                    )
                )
            for index, feature in enumerate(record.features):
                if feature.type == "source" or not feature.location.length:
                    continue
                try:
                    found.append(
                        Candidate(
                            f"feature:{index}:bases",
                            self.tr("{0} ({1}, {2} bp)").format(
                                feature.label,
                                feature.type,
                                locale.toString(feature.location.length),
                            ),
                            source_from_feature(record, feature),
                        )
                    )
                    if feature.type == "CDS":
                        protein = source_from_feature(record, feature, protein=True)
                        found.append(
                            Candidate(
                                f"feature:{index}:protein",
                                self.tr("{0} (protein, {1} aa)").format(
                                    feature.label, locale.toString(len(protein))
                                ),
                                protein,
                            )
                        )
                except ValueError:
                    continue
        for number, (tab, other) in enumerate(others):
            if other is record or not len(other):
                continue
            found.append(
                Candidate(
                    f"open:{tab}:{number}",
                    self.tr("{0} (in {1}, {2} bp)").format(
                        other.name, tab, locale.toString(len(other))
                    ),
                    source_from_record(other),
                )
            )
        for number, source in enumerate(self._extra):
            unit = self.tr("bp") if source.kind is SequenceKind.DNA else self.tr("aa")
            found.append(
                Candidate(
                    f"extra:{number}",
                    self.tr("{0} ({1} {2})").format(
                        source.name, locale.toString(len(source)), unit
                    ),
                    source,
                )
            )
        return found

    def add_files(self, paths: list[Path]) -> tuple[list[str], list[str]]:
        """Read the sequences of files; returns the keys of the new choices and the
        messages to show."""
        keys: list[str] = []
        messages: list[str] = []
        for path in paths:
            try:
                sources, warnings = sources_from_file(path)
            except SequenceFileError as error:
                messages.append(str(error))
                continue
            messages.extend(warnings)
            keys.extend(self._add(sources))
        return keys, messages

    def add_text(self, text: str, name: str) -> tuple[list[str], list[str]]:
        """Take the sequences of typed or pasted text. Raises ``ValueError`` if there is
        none."""
        sources, notes = sources_from_text(text, name or self.tr("Pasted sequence"))
        return self._add(sources), notes

    def _add(self, sources: list[AlignSource]) -> list[str]:
        start = len(self._extra)
        self._extra.extend(sources)
        return [f"extra:{start + offset}" for offset in range(len(sources))]


class PairwiseSession(SourceCatalog):
    changed = Signal()  # a new result, or a new problem

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self.settings = PairwiseSettings()
        self.match_origins = True
        self._run: PairwiseRun | None = None
        self._problem = ""

    # ------------------------------------------------------------------ aligning

    @property
    def run(self) -> PairwiseRun | None:
        return self._run

    @property
    def problem(self) -> str:
        """Why the last request gave no alignment; empty after a good one."""
        return self._problem

    def show_run(self, run: PairwiseRun) -> None:
        """Show an alignment made before, as it was made."""
        self._run = run
        self._problem = ""
        self.changed.emit()

    def clear(self) -> None:
        self._run = None
        self._problem = ""
        self.changed.emit()

    def align(self, first: AlignSource | None, second: AlignSource | None) -> PairwiseRun | None:
        """Align two sources with the settings; the result (or the problem) is kept and
        ``changed`` is emitted."""
        self._run = None
        self._problem = ""
        try:
            self._run = self._align(first, second)
        except ValueError as error:  # AlignmentTooLarge is one
            self._problem = str(error)
        self.changed.emit()
        return self._run

    def _align(self, first: AlignSource | None, second: AlignSource | None) -> PairwiseRun:
        if first is None or second is None:
            raise ValueError(self.tr("Choose two sequences to align."))
        kind = self.settings.kind
        for source in (first, second):
            if source.kind is not kind:
                if kind is SequenceKind.PROTEIN:
                    raise ValueError(
                        self.tr(
                            "{0} is DNA. To compare proteins, choose the protein of a CDS "
                            "or a protein sequence."
                        ).format(source.name)
                    )
                raise ValueError(
                    self.tr("{0} is a protein; it cannot be aligned as DNA.").format(source.name)
                )
        notes: list[str] = []
        if self.match_origins and kind is SequenceKind.DNA and first.circular and second.circular:
            orientation = orient_circular(first.sequence, second.original)
            if orientation.votes:
                second = second.oriented(orientation.rotation, orientation.reverse)
                if orientation.reverse:
                    notes.append(
                        self.tr(
                            "{0} is read on its other strand, from base {1}, to match {2}."
                        ).format(
                            second.name,
                            QLocale().toString(second.original_index(0) + 1),
                            first.name,
                        )
                    )
                elif orientation.rotation:
                    notes.append(
                        self.tr("{0} is read from base {1}, where {2} starts.").format(
                            second.name,
                            QLocale().toString(orientation.rotation + 1),
                            first.name,
                        )
                    )
            else:
                notes.append(
                    self.tr("No common stretch found to match the origins of the two circles.")
                )
        alignment = align_pair(first.sequence, second.sequence, self.settings)
        notes.extend(alignment.notes)
        if not len(alignment):
            raise ValueError(self.tr("The two sequences have no similar stretch."))
        return PairwiseRun(alignment, first, second, tuple(notes))

    def set_settings(self, settings: PairwiseSettings) -> None:
        self.settings = settings
