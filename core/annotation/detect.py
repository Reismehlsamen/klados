"""Finding the entries of feature libraries in a sequence.

How a hit is found:

1. Every word of :data:`WORD` bases in the sequence is indexed by position.
2. The words of an entry, and of its reverse complement for the bottom strand, are
   looked up. Hits that lie on (nearly) the same diagonal belong to one candidate.
3. A candidate with enough word hits is aligned locally with the stretch of sequence it
   hit (Biopython ``PairwiseAligner``). An exact copy is recognised without aligning.
4. It is reported if the alignment reaches the minimum identity and covers at least the
   minimum share of the entry.

*Identity* is the share of alignment columns, gaps included, in which the bases match.
*Coverage* is the share of the entry that takes part in the alignment. IUPAC codes in an
entry follow the rule of the pattern search (``core.analysis.search``): a code matches a
base it allows, but ``N`` in the sequence only matches ``N`` in the entry.

A hit ends where the alignment ends. Where the bases next to a copy happen to continue
the entry, a partial hit can therefore run a base or two longer than the copy.

Seeding with exact words limits how far a copy may differ: below about 85 % identity
too few words survive, so lower thresholds are not offered. Entries shorter than
``WORD`` are compared base by base instead, allowing as many substitutions as the
identity permits but no gaps.

Overlapping hits: of two hits of the same feature type sharing at least 80 % of the
shorter one, only the better is kept (higher identity times coverage, then the longer
entry). Hits of different types are all kept, since a promoter inside a gene is
information. A hit counts as ``already_annotated`` when a feature of the record shares
at least 80 % of the longer of the two and is of the same type or shares a word of its
name (``KanR`` and ``NeoR/KanR``, ``lacI repressor`` and ``lacI``), or shares at least
90 % whatever its type and name (a ``gene`` or ``misc_feature`` where the library has a
``CDS``). The 80 % catch shorter or longer versions of the same element (a 17 bp against
a 21 bp lac operator).
"""

from __future__ import annotations

import dataclasses
import re
from collections import defaultdict
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from functools import cache

from Bio.Align import PairwiseAligner, substitution_matrices

from core.analysis.search import MATCHED_BY, find_matches
from core.annotation.library import FeatureLibrary, LibraryEntry
from core.model import (
    Feature,
    HistoryEntry,
    Location,
    Qualifier,
    Segment,
    SequenceRecord,
    Strand,
    reverse_complement,
)
from core.model.history import OPERATION_ANNOTATE

WORD = 12
DEFAULT_MIN_IDENTITY = 0.95
DEFAULT_MIN_COVERAGE = 0.95
LOWEST_MIN_IDENTITY = 0.85

# Words that occur more often than this in the sequence (low complexity, repeats) are
# not used as seeds; the rest of an entry still is.
_MAX_WORD_OCCURRENCES = 64
_SAME_TYPE_OVERLAP = 0.8
_ALREADY_ANNOTATED_OVERLAP = 0.8
_SAME_PLACE_OVERLAP = 0.9
_MATCH_SCORE = 2.0
_MISMATCH_SCORE = -3.0


@dataclass(frozen=True, slots=True)
class Detection:
    """One place where a library entry was found."""

    library: str
    entry: LibraryEntry
    location: Location
    identity: float
    coverage: float
    already_annotated: bool = False

    @property
    def is_exact(self) -> bool:
        return self.identity == 1.0 and self.coverage == 1.0

    @property
    def score(self) -> float:
        return self.identity * self.coverage

    def to_feature(self) -> Feature:
        """The feature to add: the entry's name as label, then its qualifiers.

        A hit that is not an exact copy gets a note saying how well it matches.
        """
        qualifiers = [Qualifier("label", self.entry.name)]
        qualifiers.extend(q for q in self.entry.qualifiers if q.key != "label")
        if not self.is_exact:
            covered = round(self.coverage * len(self.entry))
            qualifiers.append(
                Qualifier(
                    "note",
                    f"{self.identity:.1%} identical to library entry {self.entry.name} "
                    f"({self.library}) over {covered} of {len(self.entry)} bases",
                )
            )
        return Feature(self.entry.type, self.location, tuple(qualifiers))


def detect_features(
    record: SequenceRecord,
    libraries: Sequence[FeatureLibrary],
    *,
    min_identity: float = DEFAULT_MIN_IDENTITY,
    min_coverage: float = DEFAULT_MIN_COVERAGE,
    cancelled: Callable[[], bool] | None = None,
) -> list[Detection]:
    """All places where entries of ``libraries`` occur in ``record``.

    Args:
        record: the sequence to annotate; both strands are searched, and across the
            origin if it is circular.
        libraries: the libraries to search with.
        min_identity: lowest identity to report, from ``LOWEST_MIN_IDENTITY`` to 1.
        min_coverage: lowest share of an entry that has to be found, above 0 up to 1.
        cancelled: called between entries; returning true stops the search early and
            returns what was found so far.

    Returns:
        The hits, ordered by position.
    """
    if not LOWEST_MIN_IDENTITY <= min_identity <= 1:
        raise ValueError(
            f"minimum identity must lie between {LOWEST_MIN_IDENTITY} and 1, got {min_identity}"
        )
    if not 0 < min_coverage <= 1:
        raise ValueError(f"minimum coverage must lie above 0 and up to 1, got {min_coverage}")

    target = record.sequence.replace("U", "T")
    length = len(target)
    entries = [(library.name, entry) for library in libraries for entry in library.entries]
    entries = [(name, entry) for name, entry in entries if len(entry) <= length]
    if not entries:
        return []

    if record.is_circular:
        # Enough of the start appended to find an entry that runs across the origin.
        longest = max(len(entry) for _, entry in entries)
        text = target + target[: min(longest, length) - 1]
    else:
        text = target
    index = _word_index(text)

    hits: dict[tuple, Detection] = {}
    for library_name, entry in entries:
        if cancelled is not None and cancelled():
            break
        if len(entry) < WORD:
            found = _find_short_entry(target, record.is_circular, library_name, entry, min_identity)
        else:
            found = _find_entry(
                text, length, index, library_name, entry, min_identity, min_coverage
            )
        for detection in found:
            key = (library_name, entry.key, detection.location)
            if key not in hits or hits[key].score < detection.score:
                hits[key] = detection

    kept = _drop_overlapping(list(hits.values()))
    kept = [_mark_if_annotated(detection, record) for detection in kept]
    kept.sort(key=lambda d: (d.location.on_top_strand().segments[0].start, -len(d.entry)))
    return kept


def annotate(record: SequenceRecord, detections: Sequence[Detection]) -> SequenceRecord:
    """The record with features added for ``detections``, and a note in its history."""
    if not detections:
        return record
    features = record.features + tuple(detection.to_feature() for detection in detections)
    libraries = tuple(dict.fromkeys(detection.library for detection in detections))
    count = len(detections)
    entry = HistoryEntry(
        OPERATION_ANNOTATE,
        f"Annotated {count} feature{'s' if count != 1 else ''} from {', '.join(libraries)}",
        inputs=libraries,
    )
    return dataclasses.replace(record, features=features, history=(*record.history, entry))


# ---------------------------------------------------------------------- search


def _word_index(text: str) -> dict[str, list[int]]:
    index: dict[str, list[int]] = defaultdict(list)
    for position in range(len(text) - WORD + 1):
        index[text[position : position + WORD]].append(position)
    return index


def _find_short_entry(
    target: str, circular: bool, library_name: str, entry: LibraryEntry, min_identity: float
) -> list[Detection]:
    size = len(entry)
    allowed = int(size * (1 - min_identity) + 1e-9)
    return [
        Detection(library_name, entry, match.location, (size - match.mismatches) / size, 1.0)
        for match in find_matches(target, entry.sequence, circular=circular, max_mismatches=allowed)
    ]


def _find_entry(
    text: str,
    length: int,
    index: dict[str, list[int]],
    library_name: str,
    entry: LibraryEntry,
    min_identity: float,
    min_coverage: float,
) -> list[Detection]:
    probe = entry.sequence
    size = len(probe)
    strands = [(Strand.FORWARD, probe)]
    bottom = reverse_complement(probe)
    if bottom != probe:
        # An entry that reads the same on both strands is reported once, forward.
        strands.append((Strand.REVERSE, bottom))

    words = size - WORD + 1
    expected = words * min_coverage * min_identity**WORD
    min_seeds = max(min(2, words), int(0.2 * expected))
    # How far the diagonal may drift within one copy: the gaps the identity allows.
    drift = int(size * (1 - min_identity)) + 8

    found = []
    for strand, query in strands:
        diagonals = []
        for offset in range(words):
            positions = index.get(query[offset : offset + WORD])
            if positions and len(positions) <= _MAX_WORD_OCCURRENCES:
                diagonals.extend(position - offset for position in positions)
        if len(diagonals) < min_seeds:
            continue
        diagonals.sort()
        for first, last, seeds in _clusters(diagonals, drift):
            if seeds < min_seeds:
                continue
            hit = _verify(text, query, first, last, drift, min_identity, min_coverage)
            if hit is None:
                continue
            start, end, identity, coverage = hit
            location = _location(start, end, length, strand)
            if location is not None:
                found.append(Detection(library_name, entry, location, identity, coverage))
    return found


def _clusters(diagonals: list[int], drift: int):
    """Yield ``(first, last, count)`` for runs of sorted diagonals close to each other."""
    first = last = diagonals[0]
    count = 1
    for diagonal in diagonals[1:]:
        if diagonal - last <= drift:
            last = diagonal
            count += 1
            continue
        yield first, last, count
        first = last = diagonal
        count = 1
    yield first, last, count


def _verify(
    text: str,
    query: str,
    first: int,
    last: int,
    drift: int,
    min_identity: float,
    min_coverage: float,
) -> tuple[int, int, float, float] | None:
    """Align a candidate; returns ``(start, end, identity, coverage)`` in ``text``."""
    size = len(query)
    if first == last and first >= 0 and text[first : first + size] == query:
        return first, first + size, 1.0, 1.0

    window_start = max(0, first - drift)
    window_end = min(len(text), last + size + drift)
    window = text[window_start:window_end]
    alignments = _aligner().align(window, query)
    try:
        alignment = alignments[0]
    except IndexError:
        return None
    coordinates = alignment.coordinates
    matches = 0
    columns = 0
    for column in range(coordinates.shape[1] - 1):
        t0, t1 = int(coordinates[0, column]), int(coordinates[0, column + 1])
        q0, q1 = int(coordinates[1, column]), int(coordinates[1, column + 1])
        if t1 > t0 and q1 > q0:
            columns += t1 - t0
            matches += sum(
                1
                for base, code in zip(window[t0:t1], query[q0:q1], strict=True)
                if base in MATCHED_BY[code]
            )
        else:
            columns += (t1 - t0) + (q1 - q0)
    if columns == 0:
        return None
    identity = matches / columns
    coverage = (int(coordinates[1, -1]) - int(coordinates[1, 0])) / size
    # Compare with a little slack, so that 19 of 20 bases count as 95 %.
    if identity + 1e-9 < min_identity or coverage + 1e-9 < min_coverage:
        return None
    start = window_start + int(coordinates[0, 0])
    end = window_start + int(coordinates[0, -1])
    return start, end, identity, coverage


@cache
def _aligner() -> PairwiseAligner:
    """Local alignment; the score of sequence base against entry code follows MATCHED_BY."""
    alphabet = "".join(sorted(MATCHED_BY))
    matrix = substitution_matrices.Array(alphabet, dims=2)
    for base in alphabet:
        for code in alphabet:
            matrix[base, code] = _MATCH_SCORE if base in MATCHED_BY[code] else _MISMATCH_SCORE
    return PairwiseAligner(
        mode="local",
        substitution_matrix=matrix,
        open_gap_score=-5.0,
        extend_gap_score=-2.0,
    )


def _location(start: int, end: int, length: int, strand: Strand) -> Location | None:
    """A hit in the (possibly extended) text as a location on the record."""
    if start >= length or end - start > length or end <= start:
        # Lies wholly in the appended start: the same hit is found at its real place.
        return None
    if end <= length:
        location = Location.simple(start, end)
    else:
        location = Location((Segment(start, length), Segment(0, end - length)))
    return location.on_strand(strand)


# ---------------------------------------------------------------------- overlaps


def _shared_bases(a: Location, b: Location) -> int:
    return sum(
        max(0, min(x.end, y.end) - max(x.start, y.start)) for x in a.segments for y in b.segments
    )


def _drop_overlapping(detections: list[Detection]) -> list[Detection]:
    ranked = sorted(
        detections,
        key=lambda d: (-d.score, -len(d.entry), d.location.start, d.library, d.entry.name),
    )
    kept: list[Detection] = []
    for detection in ranked:
        if any(
            other.entry.type == detection.entry.type
            and _shared_bases(other.location, detection.location)
            >= _SAME_TYPE_OVERLAP * min(other.location.length, detection.location.length)
            for other in kept
        ):
            continue
        kept.append(detection)
    return kept


def _mark_if_annotated(detection: Detection, record: SequenceRecord) -> Detection:
    words = _words(detection.entry.name)
    for feature in record.features:
        if feature.type == "source":
            continue
        related = feature.type == detection.entry.type or (
            feature.label_key is not None and not words.isdisjoint(_words(feature.label))
        )
        needed = _ALREADY_ANNOTATED_OVERLAP if related else _SAME_PLACE_OVERLAP
        longer = max(feature.location.length, detection.location.length)
        if _shared_bases(feature.location, detection.location) >= needed * longer:
            return dataclasses.replace(detection, already_annotated=True)
    return detection


def _words(name: str) -> set[str]:
    """The words of a feature name: ``NeoR/KanR`` gives ``neor`` and ``kanr``."""
    return set(re.findall(r"[0-9a-z]+", name.casefold()))
