"""Laying Sanger reads onto the sequence they should match, and listing where they differ.

This is the usual check of a clone: does the plasmid read what it should at the
sequenced stretch? The rules:

- **Trimming.** The ends of a read are poor. They are cut off after quality with
  Mott's algorithm, as in phred's ``-trim_alt`` and Biopython's ``abi-trim``: every
  base scores ``cutoff - 10^(-Q/10)`` (an error probability below the cutoff counts
  for, above against), and the stretch with the highest sum is kept. The cutoff is
  0.05, as in Biopython. Unlike Biopython's ``abi-trim``, the kept stretch is exactly
  the best-scoring one: Biopython starts it at the first base where the sum ever
  turned positive and ends it one base early. A read without quality values (from a
  text file) is not trimmed.
- **Placing.** Words of 16 bases from the trimmed read are looked up in the reference
  in both orientations; the place most words agree on wins. Words are taken every 48
  bases, and every 4 bases if fewer than three of those agree. On a circular reference
  the words are also looked up across the origin. A read that lies on the bottom
  strand is reverse-complemented, its curves with it, so that every read is shown as
  it lies on the top strand.
- **Aligning.** The trimmed read is aligned locally (Smith-Waterman, Biopython's
  ``PairwiseAligner``) against the stretch of the reference around that place, with a
  margin for insertions and deletions: match +2, mismatch -3, gap opening -5, gap
  extension -2. A read code that stands for several bases (N, R, ...) scores 0 against
  any base it may be, so that it neither pulls the alignment nor pushes it away.
- **Differences.** Every column of the alignment where read and reference disagree is
  reported, with runs of the same kind joined into one difference:
  ``SUBSTITUTION`` (another base), ``INSERTION`` (bases the reference does not have),
  ``DELETION`` (reference bases the read lacks), ``AMBIGUOUS`` (the read calls N or a
  code for several bases, as at a double peak). Matching bases whose quality is below
  20 are reported as ``LOW_QUALITY``: they agree, but do not confirm. Each difference
  carries the lowest quality of its read bases (for a deletion, of the two bases
  around it), so that a substitution at Q12 can be told from one at Q50.
- **Positions** are 0-based on the reference, half-open, as everywhere in ``core``. On
  a circular reference a read may run across the origin; positions are then taken
  modulo the length of the reference.

A read that cannot be placed (too short after trimming, no word found, too few
matching bases) gives an alignment without columns and a ``problem`` saying why.
"""

from __future__ import annotations

import enum
from collections.abc import Sequence
from dataclasses import dataclass, replace

from Bio.Align import PairwiseAligner, substitution_matrices

from core.align._columns import columns_from_coordinates, shift_gaps_left
from core.model import Location, Segment, Trace
from core.model.alphabet import IUPAC_BASES

TRIM_CUTOFF = 0.05
LOW_QUALITY = 20
WORD = 16
# Words are taken this far apart; the sparse step first, the dense one only if the
# sparse words do not agree on a place (a poor read). Each word is a search through the
# whole reference, so the sparse step keeps a read on 200 kb at some tens of ms.
_WORD_STEPS = (48, 4)
_ENOUGH_VOTES = 3
_MAX_HITS_PER_WORD = 20
_MIN_BASES = 20  # fewer trimmed bases than this are not aligned
_MIN_IDENTITY = 0.7
_MIN_ALIGNED_SHARE = 0.5  # of the trimmed read, below which the read counts as unplaced
_DIAGONAL_SPREAD = 40

MATCH = 2
MISMATCH = -3
GAP_OPEN = -5
GAP_EXTEND = -2

_DEFINITE = frozenset("ACGT")


class DifferenceKind(enum.Enum):
    SUBSTITUTION = "substitution"
    INSERTION = "insertion"
    DELETION = "deletion"
    AMBIGUOUS = "ambiguous"
    LOW_QUALITY = "low quality"


@dataclass(frozen=True, slots=True)
class Difference:
    """A run of alignment columns of one kind where the read does not confirm the
    reference.

    ``first_column`` and ``last_column`` (inclusive) index the columns of the
    alignment. ``reference_start`` and ``reference_length`` give the reference bases
    concerned; an insertion has none and lies before ``reference_start``.
    ``read_start``/``read_end`` are positions in the read as it lies on the top strand
    (:attr:`ReadAlignment.oriented`). ``quality`` is ``None`` for reads without
    quality values.
    """

    kind: DifferenceKind
    first_column: int
    last_column: int
    reference_start: int
    reference_length: int
    reference_bases: str
    read_start: int
    read_end: int
    read_bases: str
    quality: int | None

    @property
    def is_low_quality(self) -> bool:
        return self.quality is not None and self.quality < LOW_QUALITY


@dataclass(frozen=True, slots=True)
class ReadAlignment:
    """Where a read lies on the reference, column by column.

    ``read`` is the read as it was given; ``oriented`` the same read as it lies on the
    top strand (reverse-complemented with its curves if ``reverse``). ``trimmed`` is the
    stretch of ``oriented`` that was kept after trimming. Each column of the alignment
    has a reference position (``-1`` in an insertion) and a position in ``oriented``
    (``-1`` in a deletion).
    """

    read: Trace
    reference_length: int
    circular: bool
    reverse: bool = False
    trimmed: tuple[int, int] = (0, 0)
    reference_columns: tuple[int, ...] = ()
    read_columns: tuple[int, ...] = ()
    differences: tuple[Difference, ...] = ()
    problem: str = ""
    notes: tuple[str, ...] = ()
    oriented: Trace = None  # type: ignore[assignment]  # filled in from read and reverse

    def __post_init__(self) -> None:
        if self.oriented is None:
            oriented = self.read.reverse_complement() if self.reverse else self.read
            object.__setattr__(self, "oriented", oriented)

    @property
    def is_placed(self) -> bool:
        return bool(self.reference_columns)

    @property
    def reference_start(self) -> int:
        """The first reference base the alignment covers."""
        return next(position for position in self.reference_columns if position >= 0)

    @property
    def reference_span(self) -> int:
        """How many reference bases the alignment covers."""
        return sum(1 for position in self.reference_columns if position >= 0)

    @property
    def identity(self) -> float:
        """Share of columns in which read and reference agree on a definite base."""
        if not self.reference_columns:
            return 0.0
        mismatched = sum(
            d.last_column - d.first_column + 1
            for d in self.differences
            if d.kind is not DifferenceKind.LOW_QUALITY
        )
        return 1 - mismatched / len(self.reference_columns)

    @property
    def problems(self) -> tuple[Difference, ...]:
        """The differences other than merely low quality."""
        return tuple(d for d in self.differences if d.kind is not DifferenceKind.LOW_QUALITY)

    def covered_location(self) -> Location:
        return span_location(
            self.reference_start, self.reference_span, self.reference_length, self.circular
        )

    def location_of(self, difference: Difference) -> Location:
        """The reference bases a difference concerns; for an insertion, the two bases
        around it (one at the ends of a linear reference)."""
        start, length = difference.reference_start, difference.reference_length
        if difference.kind is DifferenceKind.INSERTION:
            start, length = start - 1, 2
            if not self.circular:
                end = min(start + length, self.reference_length)
                start = max(start, 0)
                length = end - start
        return span_location(start, length, self.reference_length, self.circular)


def span_location(start: int, length: int, reference_length: int, circular: bool) -> Location:
    """``length`` bases from ``start``; on a circular molecule across the origin if need be."""
    if circular:
        start %= reference_length
        if start + length > reference_length:
            return Location(
                (
                    Segment(start, reference_length),
                    Segment(0, start + length - reference_length),
                )
            )
    return Location.simple(start, start + length)


def quality_trim(qualities: Sequence[int], cutoff: float = TRIM_CUTOFF) -> tuple[int, int]:
    """The stretch of a read kept after Mott's trimming, as ``(start, end)``; ``(0, 0)``
    if no base is good enough. See the head of this module."""
    best = 0.0
    best_range = (0, 0)
    running = 0.0
    start = 0
    for index, quality in enumerate(qualities):
        running += cutoff - 10 ** (-quality / 10)
        if running <= 0:
            running = 0.0
            start = index + 1
        elif running > best:
            best = running
            best_range = (start, index + 1)
    return best_range


def align_read(
    read: Trace, reference: str, *, circular: bool, trim_cutoff: float = TRIM_CUTOFF
) -> ReadAlignment:
    """Lay a read onto a reference sequence. See the head of this module."""
    reference = reference.upper()
    length = len(reference)
    unplaced = ReadAlignment(read, length, circular)
    if read.has_qualities:
        start, end = quality_trim(read.qualities, trim_cutoff)
    else:
        start, end = 0, len(read)
    if end - start < _MIN_BASES:
        return replace(unplaced, problem="too few bases of good quality", trimmed=(start, end))
    if length == 0:
        return replace(unplaced, problem="the reference has no sequence", trimmed=(start, end))

    forward = read.bases[start:end]
    backward = read.reverse_complement().bases[len(read) - end : len(read) - start]
    for step in _WORD_STEPS:
        placements = [
            (votes, diagonal, reverse)
            for reverse, bases in ((False, forward), (True, backward))
            for votes, diagonal in [_place(bases, reference, circular, step)]
            if votes
        ]
        if max((votes for votes, _, _ in placements), default=0) >= _ENOUGH_VOTES:
            break
    if not placements:
        return replace(unplaced, problem="no match in the reference", trimmed=(start, end))
    placements.sort(key=lambda placement: -placement[0])
    votes, diagonal, reverse = placements[0]
    notes: list[str] = []
    if len(placements) > 1 and placements[1][0] >= 0.8 * votes:
        notes.append("the read matches both strands about equally well")

    oriented = read.reverse_complement() if reverse else read
    trimmed = (len(read) - end, len(read) - start) if reverse else (start, end)
    bases = oriented.bases[trimmed[0] : trimmed[1]]
    margin = 30 + len(bases) // 10
    window_start = diagonal - margin
    window_length = len(bases) + 2 * margin
    if circular:
        window_length = min(window_length, length)
        window_start %= length
        window = (reference * 3)[window_start : window_start + window_length]
    else:
        window_end = min(length, window_start + window_length)
        window_start = max(0, window_start)
        window = reference[window_start:window_end]

    reference_columns, read_columns = _local_alignment(window, bases)
    if not reference_columns:
        return replace(
            unplaced,
            problem="no match in the reference",
            trimmed=trimmed,
            reverse=reverse,
            oriented=oriented,
        )
    wrap = length if circular else window_start + len(window) + 1
    reference_columns = tuple(
        -1 if position < 0 else (window_start + position) % wrap for position in reference_columns
    )
    read_columns = tuple(-1 if index < 0 else trimmed[0] + index for index in read_columns)
    differences = _differences(reference, reference_columns, read_columns, oriented)
    alignment = ReadAlignment(
        read,
        length,
        circular,
        reverse,
        trimmed,
        reference_columns,
        read_columns,
        differences,
        oriented=oriented,
    )
    aligned = sum(1 for index in read_columns if index >= 0)
    if alignment.identity < _MIN_IDENTITY or aligned < _MIN_ALIGNED_SHARE * len(bases):
        return replace(
            unplaced,
            problem="too few bases match the reference",
            trimmed=trimmed,
            reverse=reverse,
            oriented=oriented,
        )
    first = next(index for index in read_columns if index >= 0)
    last = next(index for index in reversed(read_columns) if index >= 0) + 1
    if first > trimmed[0] or last < trimmed[1]:
        notes.append(
            f"only bases {first + 1}-{last} of the read match the reference "
            f"(kept after trimming: {trimmed[0] + 1}-{trimmed[1]})"
        )
    return replace(alignment, notes=tuple(notes))


def _place(bases: str, reference: str, circular: bool, step: int) -> tuple[int, int]:
    """How many words of ``bases`` agree on one place in the reference, and where the
    read would start there (``reference position - read position``)."""
    length = len(reference)
    haystack = reference + reference[: WORD - 1] if circular else reference
    diagonals: list[int] = []
    for offset in range(0, len(bases) - WORD + 1, step):
        word = bases[offset : offset + WORD]
        if not set(word) <= _DEFINITE:
            continue
        found = haystack.find(word)
        hits = 0
        while found >= 0 and hits < _MAX_HITS_PER_WORD:
            diagonal = found - offset
            diagonals.append(diagonal % length if circular else diagonal)
            hits += 1
            found = haystack.find(word, found + 1)
    if not diagonals:
        return 0, 0
    diagonals.sort()
    if circular:
        # A read near the origin has diagonals at both ends of the range.
        diagonals += [d + length for d in diagonals if d < _DIAGONAL_SPREAD]
    best_votes, best_diagonal = 0, 0
    low = 0
    for high, diagonal in enumerate(diagonals):
        while diagonal - diagonals[low] > _DIAGONAL_SPREAD:
            low += 1
        if high - low + 1 > best_votes:
            best_votes = high - low + 1
            best_diagonal = diagonals[(low + high) // 2]
    return best_votes, best_diagonal % length if circular else best_diagonal


_ALPHABET = "ACGTRYSWKMBDHVN"


def _substitution_matrix():
    matrix = substitution_matrices.Array(_ALPHABET, dims=2)
    for first in _ALPHABET:
        for second in _ALPHABET:
            if first == second and first in _DEFINITE:
                score = MATCH
            elif set(IUPAC_BASES[first]) & set(IUPAC_BASES[second]):
                score = 0
            else:
                score = MISMATCH
            matrix[first, second] = score
    return matrix


_ALIGNER: PairwiseAligner | None = None


def aligner() -> PairwiseAligner:
    """The aligner with the scores of this module; Biopython's ``PairwiseAligner``."""
    global _ALIGNER
    if _ALIGNER is None:
        _ALIGNER = PairwiseAligner(
            mode="local",
            substitution_matrix=_substitution_matrix(),
            open_gap_score=GAP_OPEN,
            extend_gap_score=GAP_EXTEND,
        )
    return _ALIGNER


def _local_alignment(target: str, query: str) -> tuple[tuple[int, ...], tuple[int, ...]]:
    """The columns of the best local alignment: target and query positions, -1 in gaps."""
    target = _clean(target)
    query = _clean(query)
    if not target or not query:
        return (), ()
    alignments = aligner().align(target, query)
    if alignments.score <= 0:
        return (), ()
    targets, queries = columns_from_coordinates(alignments[0].coordinates)
    shift_gaps_left(targets, queries, target, query)
    return tuple(targets), tuple(queries)


def _clean(bases: str) -> str:
    """Anything the aligner does not know (gaps, U) becomes N or T."""
    bases = bases.upper().replace("U", "T")
    return "".join(base if base in _ALPHABET else "N" for base in bases)


def _column_kind(reference_base: str, read_base: str) -> DifferenceKind | None:
    if read_base not in _DEFINITE:
        return DifferenceKind.AMBIGUOUS
    if read_base in IUPAC_BASES.get(reference_base, ""):
        return None
    return DifferenceKind.SUBSTITUTION


def _differences(
    reference: str,
    reference_columns: tuple[int, ...],
    read_columns: tuple[int, ...],
    read: Trace,
) -> tuple[Difference, ...]:
    qualities = read.qualities
    kinds: list[DifferenceKind | None] = []
    for position, index in zip(reference_columns, read_columns, strict=True):
        if position < 0:
            kinds.append(DifferenceKind.INSERTION)
        elif index < 0:
            kinds.append(DifferenceKind.DELETION)
        else:
            kind = _column_kind(reference[position], read.bases[index])
            if kind is None and qualities and qualities[index] < LOW_QUALITY:
                kind = DifferenceKind.LOW_QUALITY
            kinds.append(kind)

    differences: list[Difference] = []
    column = 0
    count = len(kinds)
    while column < count:
        kind = kinds[column]
        if kind is None:
            column += 1
            continue
        last = column
        while last + 1 < count and kinds[last + 1] is kind:
            last += 1
        differences.append(
            _difference(kind, column, last, reference, reference_columns, read_columns, read)
        )
        column = last + 1
    return tuple(differences)


def _difference(
    kind: DifferenceKind,
    first: int,
    last: int,
    reference: str,
    reference_columns: tuple[int, ...],
    read_columns: tuple[int, ...],
    read: Trace,
) -> Difference:
    positions = [p for p in reference_columns[first : last + 1] if p >= 0]
    indices = [i for i in read_columns[first : last + 1] if i >= 0]
    if positions:
        reference_start = positions[0]
    else:
        # An insertion lies after the reference base of the column before it.
        before = next(p for p in reversed(reference_columns[:first]) if p >= 0)
        reference_start = before + 1
    if indices:
        read_start, read_end = indices[0], indices[-1] + 1
    else:
        before = next(i for i in reversed(read_columns[:first]) if i >= 0)
        read_start = read_end = before + 1
    quality: int | None = None
    if read.qualities:
        around = indices or [read_start - 1, read_end]
        quality = min(read.qualities[i] for i in around if 0 <= i < len(read.qualities))
    return Difference(
        kind,
        first,
        last,
        reference_start,
        len(positions),
        "".join(reference[p] for p in positions),
        read_start,
        read_end,
        "".join(read.bases[i] for i in indices),
        quality,
    )
