"""Provenance: how a construct came to be.

A history records where a sequence was imported from, which features were added from
libraries, and every edit of bases and features (``core.model.edit``). The cloning
operations append their own entries, so that every construct can be traced
back to its parents.

A step of an edit of bases carries a :class:`SequenceChange`: which stretch of the
sequence *before* the step was replaced by how many new bases. That says where and how
much, and it lets consecutive small edits at one place, such as typing or deleting base
by base, become one step (:func:`merge_steps`):

- Only edits of bases are merged, and only into the last step, if that is an edit of
  bases as well.
- The new edit must touch the bases the last step put in (or the gap it left): it lies
  inside them or right next to them. Typing on, deleting backwards or forwards and
  correcting a base just typed all qualify; an edit elsewhere starts a new step.
- At most :data:`MERGE_WINDOW` after the last step. A correction an hour later is a step
  of its own.
- A step that has been saved is never changed; the caller decides that (``gui.document``).
- If the merged edits cancel out (bases typed and deleted again), the step disappears, but
  only if the features are as they were before it: typing into a CDS removes its
  ``/translation``, and deleting the bases again does not bring it back, so that pair stays
  two steps. Whether the features are unchanged the caller says by passing the record from
  before the earlier step (:func:`core.model.edit.merge_last_step`).

Undo needs nothing of its own: the history belongs to the immutable record, so undoing an
edit brings back the record and with it the history as it was before.

GenBank files carry the history in a block of the COMMENT (``core.io.history_comment``);
opening such a file adds no import step unless the sequence was changed elsewhere. FASTA
cannot carry it, and saving as FASTA warns when steps other than the import are lost.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from datetime import UTC, datetime, timedelta

OPERATION_IMPORT = "import"
# The import of a sequence another program changed after Klados wrote its history
# (core.io.reader): an operation of its own, so that the view finds the step without
# reading its summary, which is free to be worded or translated differently.
OPERATION_IMPORT_CHANGED = "import-changed"
IMPORT_OPERATIONS = frozenset({OPERATION_IMPORT, OPERATION_IMPORT_CHANGED})
# Features added from feature libraries (core.annotation).
OPERATION_ANNOTATE = "annotate"
# Joining parts into a construct (core.cloning.construct).
OPERATION_ASSEMBLE = "assemble"
# A product of a PCR (core.cloning.pcr).
OPERATION_PCR = "pcr"
# A product of a recombination, Gateway BP or LR (core.cloning.gateway).
OPERATION_RECOMBINE = "recombine"

OPERATION_OPTIMISE = "optimise-codons"
# Edits of bases (core.model.edit).
OPERATION_INSERT = "insert"
OPERATION_DELETE = "delete"
OPERATION_REPLACE = "replace"
BASE_OPERATIONS = frozenset({OPERATION_INSERT, OPERATION_DELETE, OPERATION_REPLACE})
# Edits of features (core.model.edit).
OPERATION_ADD_FEATURE = "add-feature"
OPERATION_EDIT_FEATURE = "edit-feature"
OPERATION_REMOVE_FEATURE = "remove-feature"

# How long after the last step an edit at the same place still joins it.
MERGE_WINDOW = timedelta(minutes=5)

# Ends the summary of an import whose stored history no longer fits the sequence
# (core.io.reader): the steps before it describe an earlier sequence. Only the wording;
# the step is recognised by OPERATION_IMPORT_CHANGED.
CHANGED_OUTSIDE = "; the sequence had been changed outside Klados"


@dataclass(frozen=True, slots=True)
class SequenceChange:
    """The bases ``start..end`` (0-based, half-open, before the step) were replaced by
    ``inserted`` new bases. ``start == end`` is an insertion, ``inserted == 0`` a deletion.
    """

    start: int
    end: int
    inserted: int

    def __post_init__(self) -> None:
        if not 0 <= self.start <= self.end or self.inserted < 0:
            raise ValueError(f"not a change of a sequence: {self}")

    @property
    def operation(self) -> str:
        if self.start == self.end:
            return OPERATION_INSERT
        return OPERATION_DELETE if self.inserted == 0 else OPERATION_REPLACE

    @property
    def is_empty(self) -> bool:
        return self.start == self.end and self.inserted == 0

    def then(self, later: SequenceChange) -> SequenceChange | None:
        """This change followed by ``later`` as one change, or ``None`` if ``later`` does
        not touch the bases this one put in.

        ``later`` is in the coordinates after this change.
        """
        new_end = self.start + self.inserted  # the new bases, after this change
        if later.end < self.start or later.start > new_end:
            return None
        start = min(self.start, later.start)
        end = self.end + max(0, later.end - new_end)
        growth = (self.inserted - (self.end - self.start)) + (
            later.inserted - (later.end - later.start)
        )
        return SequenceChange(start, end, end - start + growth)

    def describe(self, length: int | None = None, circular: bool = False) -> str:
        """Where and how much, in 1-based GenBank notation, e.g. ``3 bp at 10^11``.

        ``length`` is that of the sequence before the change. An insertion at either end
        of a circle lies between its last and first base (``96^1``); at an end of a linear
        molecule there is no base on one side, so it says ``before 1`` or ``after 96``.
        Without ``length`` an insertion at position 0 still says ``before 1``.
        """
        if self.start == self.end:
            at_end = length is not None and self.start == length and length > 0
            if (self.start == 0 or at_end) and circular and length:
                return f"{_bp(self.inserted)} at {length}^1"
            if self.start == 0:
                return f"{_bp(self.inserted)} before 1"
            if at_end:
                return f"{_bp(self.inserted)} after {length}"
            return f"{_bp(self.inserted)} at {self.start}^{self.start + 1}"
        where = f"{self.start + 1}..{self.end}" if self.end - self.start > 1 else str(self.end)
        if self.inserted == 0:
            return f"{_bp(self.end - self.start)} at {where}"
        return f"{_bp(self.end - self.start)} at {where} by {_bp(self.inserted)}"


_REMOVED = "; removed "


def _bp(count: int) -> str:
    return f"{count:,} bp"


@dataclass(frozen=True, slots=True)
class HistoryEntry:
    """One step in the history of a construct.

    Attributes:
        operation: machine-readable kind of step, e.g. ``"import"``.
        summary: short human-readable description.
        inputs: what went into the step (file names or names of parent constructs).
        timestamp: when the step happened, timezone-aware.
        change: for an edit of bases, which bases were replaced by how many.
    """

    operation: str
    summary: str
    inputs: tuple[str, ...] = ()
    timestamp: datetime | None = None
    change: SequenceChange | None = None

    def __post_init__(self) -> None:
        if not self.operation:
            raise ValueError("a history entry needs an operation")
        object.__setattr__(self, "inputs", tuple(self.inputs))
        if self.timestamp is None:
            object.__setattr__(self, "timestamp", datetime.now(UTC))
        elif self.timestamp.tzinfo is None:
            raise ValueError("history timestamps must be timezone-aware")


def changed_outside(entry: HistoryEntry) -> bool:
    """Whether ``entry`` is the import of a sequence that another program changed after
    Klados wrote its history."""
    return entry.operation == OPERATION_IMPORT_CHANGED


def base_edit_entry(
    change: SequenceChange,
    removed_features: tuple[str, ...] = (),
    *,
    length: int | None = None,
    circular: bool = False,
) -> HistoryEntry:
    """The step for an edit of bases; ``removed_features`` names features it removed.
    ``length`` (before the edit) and ``circular`` place an insertion at an end."""
    summary = _base_summary(change, removed_features, length, circular)
    return HistoryEntry(change.operation, summary, change=change)


def _base_summary(
    change: SequenceChange,
    removed_features: tuple[str, ...],
    length: int | None = None,
    circular: bool = False,
) -> str:
    verb = {
        OPERATION_INSERT: "Inserted",
        OPERATION_DELETE: "Deleted",
        OPERATION_REPLACE: "Replaced",
    }[change.operation]
    summary = f"{verb} {change.describe(length, circular)}"
    if removed_features:
        summary += f"{_REMOVED}{feature_list(removed_features)}"
    return summary


def feature_list(names: tuple[str, ...], limit: int = 3) -> str:
    """``feature lacZ`` or ``features lacZ, bla, ori and 2 more``."""
    shown = ", ".join(names[:limit])
    if len(names) > limit:
        shown += f" and {len(names) - limit} more"
    return f"feature{'s' if len(names) != 1 else ''} {shown}"


def merge_steps(
    earlier: HistoryEntry,
    later: HistoryEntry,
    *,
    length: int | None = None,
    circular: bool = False,
) -> tuple[HistoryEntry, ...] | None:
    """``earlier`` and ``later`` as one step, ``()`` if their bases cancel out, ``None`` if
    they stay two steps. ``length`` is that of the sequence before ``earlier``. The rules
    are in the module docstring."""
    if earlier.change is None or later.change is None:
        return None
    if earlier.operation not in BASE_OPERATIONS or later.operation not in BASE_OPERATIONS:
        return None
    assert earlier.timestamp is not None and later.timestamp is not None
    if not timedelta(0) <= later.timestamp - earlier.timestamp <= MERGE_WINDOW:
        return None
    if _REMOVED in earlier.summary or _REMOVED in later.summary:
        # A step that removed features stays as it is, so that the removal stays visible.
        return None
    change = earlier.change.then(later.change)
    if change is None:
        return None
    if change.is_empty:
        return ()
    entry = base_edit_entry(change, length=length, circular=circular)
    return (replace(entry, timestamp=later.timestamp),)
