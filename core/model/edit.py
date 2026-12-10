"""Edits. Every function returns a new record and leaves the one it is given untouched.

What happens to the features when bases are inserted, deleted or replaced:

- A feature in front of the change stays as it is; a feature behind it moves along.
- A change inside a feature becomes part of the feature: it grows or shrinks. Bases
  inserted exactly at one of its ends do not belong to it.
- A feature that lies completely inside a deleted or replaced stretch is removed.
- A feature that loses one of its ends is kept and marked as partial there (``<`` or
  ``>`` in GenBank notation), because what is left no longer is the whole feature. That
  holds for a feature of several parts that loses its first or last part altogether.
- The ``/translation`` of a feature whose bases changed is dropped: it would no longer
  match the sequence.
- A ``source`` feature that spans the whole sequence keeps spanning all of it.

The same rules apply to each part of a feature made of several parts. On a circular
molecule, bases inserted at the origin belong to a feature that runs across it.

Every edit adds a step to the history of the record (``core.model.history``): what kind
of edit, where and how much, and for bases which features it removed. A deletion of
several stretches at once (``delete_location``) is one step. Whether a step joins the one
before it decides :func:`merge_last_step`, which the caller applies.
"""

from __future__ import annotations

import dataclasses
import itertools

from core.model.alphabet import normalize_nucleotides
from core.model.feature import Feature
from core.model.history import (
    OPERATION_ADD_FEATURE,
    OPERATION_DELETE,
    OPERATION_EDIT_FEATURE,
    OPERATION_REMOVE_FEATURE,
    HistoryEntry,
    SequenceChange,
    base_edit_entry,
    feature_list,
    merge_steps,
)
from core.model.location import Location, Segment, Strand
from core.model.record import Reference, SequenceRecord

# Qualifiers that are derived from the bases of a feature and go stale when they change.
_DERIVED_QUALIFIERS = frozenset({"translation"})


def insert_bases(record: SequenceRecord, position: int, bases: str) -> SequenceRecord:
    """Insert ``bases`` in front of the base at ``position`` (0-based; the length appends)."""
    return replace_bases(record, position, position, bases)


def delete_bases(record: SequenceRecord, start: int, end: int) -> SequenceRecord:
    """Delete the bases from ``start`` up to, not including, ``end``."""
    return replace_bases(record, start, end, "")


def replace_bases(record: SequenceRecord, start: int, end: int, bases: str) -> SequenceRecord:
    """Replace the bases from ``start`` up to, not including, ``end`` by ``bases``.

    Raises:
        ValueError: if the range lies outside the sequence or ``bases`` is not a
            nucleotide sequence that fits the molecule.
    """
    edited, _ = _replace(record, start, end, bases, step=True)
    return edited


def _replace(
    record: SequenceRecord, start: int, end: int, bases: str, *, step: bool
) -> tuple[SequenceRecord, tuple[str, ...]]:
    """The edited record, with its history step if ``step``, and the labels of the
    features the edit removed.

    The step goes into the same ``dataclasses.replace`` as the edit: every new record
    checks its whole sequence, which takes a millisecond at 200 kb.
    """
    length = len(record)
    if not 0 <= start <= end <= length:
        raise ValueError(f"cannot edit {start}..{end}: the sequence has {length} bases")
    bases = normalize_nucleotides(bases)
    inserted = len(bases)
    if start == end and inserted == 0:
        return record, ()

    features = []
    removed = []
    for feature in record.features:
        mapped = _map_feature(feature, start, end, inserted, length, record.is_circular)
        if mapped is not None:
            features.append(mapped)
        else:
            removed.append(feature.label)

    references = tuple(
        _map_reference(reference, start, end, inserted, length)
        for reference in record.metadata.references
    )
    history = record.history
    if step:
        entry = base_edit_entry(
            SequenceChange(start, end, inserted),
            tuple(removed),
            length=length,
            circular=record.is_circular,
        )
        history = (*history, entry)
    edited = dataclasses.replace(
        record,
        sequence=record.sequence[:start] + bases + record.sequence[end:],
        features=tuple(features),
        metadata=dataclasses.replace(record.metadata, references=references),
        history=history,
    )
    return edited, tuple(removed)


def delete_location(record: SequenceRecord, location: Location) -> SequenceRecord:
    """Delete every base a location covers, for example a feature across the origin.

    Parts that overlap each other, as in a ribosomal frameshift, share bases; those go
    once.
    """
    stretches = [segment for segment in location.segments if segment.length > 0]
    if len(stretches) <= 1:
        segment = (stretches or list(location.segments))[0]
        return delete_bases(record, segment.start, segment.end)
    original = record
    removed: list[str] = []
    # Overlapping parts (a ribosomal frameshift, 1..100 and 100..200) share bases, which
    # go only once.
    spans: list[list[int]] = []
    for segment in sorted(stretches, key=lambda segment: segment.start):
        if spans and segment.start <= spans[-1][1]:
            spans[-1][1] = max(spans[-1][1], segment.end)
        else:
            spans.append([segment.start, segment.end])
    # From the highest coordinates down, so that the remaining coordinates stay valid.
    for span_start, span_end in reversed(spans):
        record, gone = _replace(record, span_start, span_end, "", step=False)
        removed.extend(gone)
    # In the order of the location, which is 5'->3' (across the origin: end, then start).
    where = Location(tuple(Segment(s.start, s.end) for s in stretches)).to_insdc()
    summary = f"Deleted {len(original) - len(record):,} bp at {where}"
    if removed:
        summary += f"; removed {feature_list(tuple(removed))}"
    return _with_step(record, HistoryEntry(OPERATION_DELETE, summary))


def add_feature(record: SequenceRecord, feature: Feature) -> SequenceRecord:
    edited = dataclasses.replace(record, features=(*record.features, feature))
    return _with_step(
        edited, HistoryEntry(OPERATION_ADD_FEATURE, f"Added feature {_describe(feature)}")
    )


def replace_feature(record: SequenceRecord, index: int, feature: Feature) -> SequenceRecord:
    before = record.features[index]
    if feature == before:
        return record
    features = list(record.features)
    features[index] = feature
    edited = dataclasses.replace(record, features=tuple(features))
    summary = f"Changed feature {_describe(before)}: {_differences(before, feature)}"
    return _with_step(edited, HistoryEntry(OPERATION_EDIT_FEATURE, summary))


def remove_feature(record: SequenceRecord, index: int) -> SequenceRecord:
    features = list(record.features)
    removed = features.pop(index)
    edited = dataclasses.replace(record, features=tuple(features))
    return _with_step(
        edited, HistoryEntry(OPERATION_REMOVE_FEATURE, f"Removed feature {_describe(removed)}")
    )


def merge_last_step(
    before: SequenceRecord, after: SequenceRecord, origin: SequenceRecord | None = None
) -> SequenceRecord:
    """``after`` with its newest step joined to the step before, where the rules of
    ``core.model.history`` allow it.

    ``after`` must be ``before`` edited once; anything else is returned unchanged. The
    caller decides whether the last step of ``before`` may still change (it must not once
    it has been saved). ``origin`` is the record before the last step of ``before``: edits
    whose bases cancel out leave no step only if ``origin`` is given and has the features
    of ``after``; otherwise both steps stay.
    """
    history = after.history
    if len(history) != len(before.history) + 1 or len(history) < 2:
        return after
    if history[:-1] != before.history:
        return after
    change = history[-2].change
    later = history[-1].change
    growth = 0
    if change is not None and later is not None:
        growth = change.inserted - (change.end - change.start)
        growth += later.inserted - (later.end - later.start)
    merged = merge_steps(
        history[-2], history[-1], length=len(after) - growth, circular=after.is_circular
    )
    if merged is None:
        return after
    if merged == () and (origin is None or origin.features != after.features):
        return after
    return dataclasses.replace(after, history=(*history[:-2], *merged))


def _with_step(record: SequenceRecord, entry: HistoryEntry) -> SequenceRecord:
    return dataclasses.replace(record, history=(*record.history, entry))


def _describe(feature: Feature) -> str:
    """``lacZ (CDS, 101..400)``"""
    return f"{feature.label} ({feature.type}, {feature.location.to_insdc()})"


def _differences(before: Feature, after: Feature) -> str:
    """What changed between two versions of a feature, e.g. ``qualifiers note, label``."""
    parts = []
    if before.type != after.type:
        parts.append(f"type {before.type} -> {after.type}")
    if before.location != after.location:
        parts.append(f"location {before.location.to_insdc()} -> {after.location.to_insdc()}")
    keys = [q.key for q in (*before.qualifiers, *after.qualifiers)]
    changed = [
        key
        for key in dict.fromkeys(keys)
        if before.qualifier_values(key) != after.qualifier_values(key)
    ]
    if changed:
        parts.append(f"qualifier{'s' if len(changed) != 1 else ''} {', '.join(changed)}")
    return "; ".join(parts) or "order of qualifiers"


# --------------------------------------------------------------------------- mapping


def _map_feature(
    feature: Feature, start: int, end: int, inserted: int, length: int, circular: bool
) -> Feature | None:
    """The feature after the edit, or ``None`` if nothing of it is left."""
    location = feature.location
    whole = (Segment(0, length),)
    if feature.type == "source" and location.on_top_strand().segments == whole and length > 0:
        # The source feature describes the molecule as a whole and always spans all of it.
        new_length = length + inserted - (end - start)
        segment = dataclasses.replace(location.segments[0], end=new_length)
        return dataclasses.replace(feature, location=Location((segment,), location.operator))
    across_origin = (
        circular
        and start == end
        and start in (0, length)
        and length > 0
        and _runs_across_origin(location, length)
    )

    segments = []
    kept = []  # indices of the segments that are left
    touched = False
    for index, segment in enumerate(location.segments):
        if across_origin and segment.length > 0 and start == 0 and segment.start == 0:
            # Inserted at the origin, inside a feature that runs across it.
            mapped: Segment | None = dataclasses.replace(segment, end=segment.end + inserted)
            changed = True
        elif across_origin and segment.length > 0 and start == length and segment.end == length:
            mapped = dataclasses.replace(segment, end=length + inserted)
            changed = True
        else:
            mapped, changed = _map_segment(segment, start, end, inserted)
        touched = touched or changed
        if mapped is not None:
            segments.append(mapped)
            kept.append(index)

    if not segments:
        return None
    # A lost first or last part is a lost end of the feature.
    if kept[0] != 0:
        segments[0] = _mark_partial(segments[0], three_prime=False)
    if kept[-1] != len(location.segments) - 1:
        segments[-1] = _mark_partial(segments[-1], three_prime=True)
    if not touched:
        if tuple(segments) == location.segments:
            return feature
        return dataclasses.replace(feature, location=Location(tuple(segments), location.operator))
    return Feature(
        feature.type,
        Location(tuple(segments), location.operator),
        tuple(q for q in feature.qualifiers if q.key not in _DERIVED_QUALIFIERS),
    )


def _mark_partial(segment: Segment, *, three_prime: bool) -> Segment:
    """The segment with its 5' or 3' end marked as continuing beyond what is left."""
    if three_prime == (segment.strand is Strand.FORWARD):
        return dataclasses.replace(segment, fuzzy_end=True)
    return dataclasses.replace(segment, fuzzy_start=True)


def _runs_across_origin(location: Location, length: int) -> bool:
    """Whether the origin of a circular molecule lies inside the location."""
    segments = location.on_top_strand().segments
    if any((segment.start, segment.end) == (0, length) for segment in segments):
        return True  # goes all the way round
    return any(
        first.end == length and second.start == 0 and first.length > 0 and second.length > 0
        for first, second in itertools.pairwise(segments)
    )


def _map_segment(
    segment: Segment, start: int, end: int, inserted: int
) -> tuple[Segment | None, bool]:
    """Where a segment ends up when ``start..end`` is replaced by ``inserted`` bases.

    Returns the new segment (``None`` if it is gone) and whether its bases changed.
    """
    shift = inserted - (end - start)
    s, e = segment.start, segment.end

    if e <= start:  # in front of the change
        return segment, False
    if s >= end:  # behind it
        return dataclasses.replace(segment, start=s + shift, end=e + shift), False

    if s <= start and e >= end:  # the change lies inside the segment
        if e + shift == s:
            return None, True  # exactly this segment was deleted
        pure_deletion = inserted == 0
        return (
            dataclasses.replace(
                segment,
                end=e + shift,
                fuzzy_start=segment.fuzzy_start or (pure_deletion and s == start),
                fuzzy_end=segment.fuzzy_end or (pure_deletion and e == end),
            ),
            True,
        )
    if s < start:  # the segment loses its upper end
        return dataclasses.replace(segment, end=start, fuzzy_end=True), True
    if e > end:  # the segment loses its lower end; the new bases are not part of it
        return (
            dataclasses.replace(segment, start=start + inserted, end=e + shift, fuzzy_start=True),
            True,
        )
    return None, True  # completely inside the replaced stretch


def _map_reference(
    reference: Reference, start: int, end: int, inserted: int, length: int
) -> Reference:
    """Keep "bases 1 to N" of a literature reference in step with the sequence."""
    spans = []
    for span_start, span_end in reference.spans:
        if (span_start, span_end) == (0, length):
            spans.append((0, length + inserted - (end - start)))
            continue
        mapped, _ = _map_segment(Segment(span_start, span_end), start, end, inserted)
        if mapped is not None and mapped.length > 0:
            spans.append((mapped.start, mapped.end))
    if tuple(spans) == reference.spans:
        return reference
    return dataclasses.replace(reference, spans=tuple(spans))
