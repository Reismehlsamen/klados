"""Aligning two sequences, DNA or protein, and listing where they differ.

The calculation is Biopython's ``PairwiseAligner`` (Needleman-Wunsch for a global
alignment, Smith-Waterman for a local one, Gotoh's affine gap scores), with the choices
made here:

- **Modes.** ``GLOBAL`` aligns both sequences end to end and scores the gaps at the ends
  like any other. ``ENDS_FREE`` also aligns end to end, but gaps at the ends cost nothing
  (EMBOSS ``needle -endweight`` off; the "overlap" or "semi-global" alignment): the right
  mode for a gene inside a longer sequence, or two reads that overlap. ``LOCAL`` finds the
  best-matching stretch only; the columns of the result start and end there, and the
  residues outside are not part of the alignment.
- **Scores.** A gap of ``n`` columns costs ``gap_open + (n - 1) * gap_extend``, as in
  EMBOSS and as the scores of ``PairwiseAligner`` (``open_gap_score`` is the score of
  the first gap column). Both are given as positive penalties. DNA scores come from
  ``EDNAFULL`` (match 5, mismatch -4, with the IUPAC codes scored by how many bases they
  share; EMBOSS's default; Biopython's ``NUC.4.4``) or from ``Simple`` with a score for a
  match and a penalty for a mismatch, where a code that may stand for the other base
  scores 0 as in ``core/align/sanger.py``. Protein scores come from a BLOSUM or PAM
  matrix of Biopython; ``BLOSUM62`` is the usual choice. Defaults: gap open 10, gap
  extension 0.5, as EMBOSS ``needle`` and ``water``.
- **Letters.** DNA and RNA are compared as one alphabet (U counts as T). Residues Biopython
  has no score for (U, O, J, anything not a letter of the matrix) are scored as ``X``, and
  ``notes`` says so.
- **Where a gap lies.** Many alignments score the same where a gap may slide along a run
  of equal residues. The result shows the leftmost (gaps at the ends of the alignment
  stay at the ends), as in the normalisation of VCF files
  and in ``sanger.py``, so that the same pair always reports the same positions.
- **Columns.** Every column of the alignment says which residue of each sequence it holds
  (``-1`` in a gap). A column is ``IDENTICAL`` if both residues are the same and certain
  (not N, not X), ``SIMILAR`` if they differ but one may stand for the other (a DNA code
  such as R against A) or if the matrix scores them above 0 (protein, as Clustal's ``:``),
  ``MISMATCH`` otherwise, and ``GAP_IN_FIRST``/``GAP_IN_SECOND`` where that sequence has
  none.
- **Identity** is the share of columns that are ``IDENTICAL``, of all columns of the
  alignment including the gaps, as EMBOSS reports it; similarity adds the ``SIMILAR``
  ones.
- **Consensus.** One letter per column: the residue where both agree; for DNA the IUPAC
  code of the two bases where they differ (R for A and G); ``X`` for two different
  residues of a protein; ``-`` where either sequence has a gap. It is what the two
  sequences share, not a guess about which is right.
- **Differences** are the runs of columns of one kind that are not ``IDENTICAL``,
  with positions on both sequences (0-based, half-open, as everywhere in ``core``). A run
  of gaps in a sequence has no residues of its own there and lies before ``first_start``
  (``second_start``) like an insertion in ``sanger.py``.
- **Circular DNA.** Two circular molecules may be written from different origins, or one
  as the other's bottom strand (pUC19 and pUC19c). ``orient_circular`` finds the
  rotation, and whether to take the reverse complement, that brings the second onto the
  first: words of 16 bases of the first (every 16th base) are looked up in the second
  read around its origin, on both strands, and the shift most words agree on (within 40
  bases) wins. ``AlignSource.oriented`` (``sources.py``) applies it and keeps the original
  positions, so the result still names them.
- **Size.** The work grows with the product of the two lengths. Above ``MAX_CELLS``
  (100 million, 10 kb against 10 kb, which takes some seconds) no alignment is attempted:
  ``AlignmentTooLarge`` says so instead of running for minutes or running out of memory.
"""

from __future__ import annotations

import enum
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Final

from Bio.Align import PairwiseAligner, substitution_matrices

from core.align._columns import columns_from_coordinates, shift_gaps_left
from core.model.alphabet import IUPAC_BASES

MAX_CELLS: Final = 100_000_000
DEFAULT_GAP_OPEN: Final = 10.0
DEFAULT_GAP_EXTEND: Final = 0.5
DEFAULT_MATCH: Final = 2.0
DEFAULT_MISMATCH: Final = 3.0


class SequenceKind(enum.Enum):
    DNA = "DNA"
    PROTEIN = "protein"


class AlignMode(enum.Enum):
    GLOBAL = "global"
    ENDS_FREE = "global, free end gaps"
    LOCAL = "local"


class ColumnKind(enum.Enum):
    IDENTICAL = "identical"
    SIMILAR = "similar"
    MISMATCH = "mismatch"
    GAP_IN_FIRST = "gap in first"
    GAP_IN_SECOND = "gap in second"

    @property
    def is_gap(self) -> bool:
        return self in (ColumnKind.GAP_IN_FIRST, ColumnKind.GAP_IN_SECOND)


SIMPLE_DNA: Final = "Simple"
EDNAFULL: Final = "EDNAFULL"
DNA_MATRICES: Final = (EDNAFULL, SIMPLE_DNA)
PROTEIN_MATRICES: Final = (
    "BLOSUM45",
    "BLOSUM50",
    "BLOSUM62",
    "BLOSUM80",
    "BLOSUM90",
    "PAM30",
    "PAM70",
    "PAM250",
)
DEFAULT_MATRIX: Final = {SequenceKind.DNA: EDNAFULL, SequenceKind.PROTEIN: "BLOSUM62"}
_BIOPYTHON_NAMES: Final = {EDNAFULL: "NUC.4.4"}

_DNA_ALPHABET: Final = "ACGTRYSWKMBDHVN"
_DEFINITE_DNA: Final = frozenset("ACGT")
_UNSURE_PROTEIN: Final = frozenset("X")
_INVERSE_IUPAC: Final = {frozenset(bases): code for code, bases in IUPAC_BASES.items()}


class AlignmentTooLarge(ValueError):
    """The two sequences are too long to align exactly."""


@dataclass(frozen=True, slots=True)
class PairwiseSettings:
    """How to align. ``match`` and ``mismatch`` (a penalty, positive) apply to DNA with the
    matrix ``Simple`` only; ``gap_open`` and ``gap_extend`` are penalties, positive."""

    kind: SequenceKind = SequenceKind.DNA
    mode: AlignMode = AlignMode.GLOBAL
    matrix: str = ""
    gap_open: float = DEFAULT_GAP_OPEN
    gap_extend: float = DEFAULT_GAP_EXTEND
    match: float = DEFAULT_MATCH
    mismatch: float = DEFAULT_MISMATCH

    @property
    def matrix_name(self) -> str:
        return self.matrix or DEFAULT_MATRIX[self.kind]

    def check(self) -> None:
        """Raise ``ValueError`` if the settings make no sense."""
        known = DNA_MATRICES if self.kind is SequenceKind.DNA else PROTEIN_MATRICES
        if self.matrix_name not in known:
            raise ValueError(f"{self.matrix_name!r} is no matrix for {self.kind.value}")
        if self.gap_open < 0 or self.gap_extend < 0:
            raise ValueError("gap penalties are given as positive numbers")
        if self.matrix_name == SIMPLE_DNA and (self.match <= 0 or self.mismatch < 0):
            raise ValueError("a match must score above 0 and a mismatch must not")


@dataclass(frozen=True, slots=True)
class PairwiseDifference:
    """A run of columns of one kind in which the sequences do not agree.

    ``first_column`` and ``last_column`` (inclusive) index the columns of the alignment.
    ``first_start``/``first_length`` give the residues of the first sequence concerned (none
    for a run of ``GAP_IN_FIRST``, which lies before ``first_start``); likewise for the
    second sequence.
    """

    kind: ColumnKind
    first_column: int
    last_column: int
    first_start: int
    first_length: int
    first_residues: str
    second_start: int
    second_length: int
    second_residues: str


@dataclass(frozen=True, slots=True)
class PairwiseAlignment:
    """Two sequences laid against each other, column by column. See the head of this module.

    ``first`` and ``second`` are the sequences as given (upper case); the columns of a
    local alignment cover only the best-matching stretch of each.
    """

    first: str
    second: str
    settings: PairwiseSettings
    score: float
    first_columns: tuple[int, ...]
    second_columns: tuple[int, ...]
    kinds: tuple[ColumnKind, ...]
    differences: tuple[PairwiseDifference, ...]
    notes: tuple[str, ...] = field(default=())

    def __len__(self) -> int:
        return len(self.first_columns)

    @property
    def first_range(self) -> tuple[int, int]:
        """The residues of the first sequence the alignment covers, 0-based half-open."""
        return _covered(self.first_columns)

    @property
    def second_range(self) -> tuple[int, int]:
        return _covered(self.second_columns)

    def aligned_first(self) -> str:
        return "".join(self.first[i] if i >= 0 else "-" for i in self.first_columns)

    def aligned_second(self) -> str:
        return "".join(self.second[i] if i >= 0 else "-" for i in self.second_columns)

    def count(self, kind: ColumnKind) -> int:
        return sum(1 for k in self.kinds if k is kind)

    @property
    def identities(self) -> int:
        return self.count(ColumnKind.IDENTICAL)

    @property
    def similarities(self) -> int:
        """Columns that are identical or similar."""
        return self.identities + self.count(ColumnKind.SIMILAR)

    @property
    def gaps(self) -> int:
        """Columns in which one sequence has a gap."""
        return self.count(ColumnKind.GAP_IN_FIRST) + self.count(ColumnKind.GAP_IN_SECOND)

    @property
    def identity(self) -> float:
        """Identical columns of all columns; 0 for an empty alignment."""
        return self.identities / len(self) if len(self) else 0.0

    @property
    def similarity(self) -> float:
        return self.similarities / len(self) if len(self) else 0.0

    def match_line(self) -> str:
        """One character per column as Clustal writes it: ``*`` identical, ``:`` similar,
        a blank otherwise."""
        marks = {ColumnKind.IDENTICAL: "*", ColumnKind.SIMILAR: ":"}
        return "".join(marks.get(kind, " ") for kind in self.kinds)

    def consensus(self) -> str:
        """The consensus, one character per column; see the head of this module."""
        first, second = self.aligned_first(), self.aligned_second()
        dna = self.settings.kind is SequenceKind.DNA
        return "".join(_consensus_letter(a, b, dna) for a, b in zip(first, second, strict=True))


def _covered(columns: tuple[int, ...]) -> tuple[int, int]:
    present = [i for i in columns if i >= 0]
    return (present[0], present[-1] + 1) if present else (0, 0)


def _consensus_letter(first: str, second: str, dna: bool) -> str:
    if first == "-" or second == "-":
        return "-"
    first, second = _canonical(first), _canonical(second)
    if first == second:
        return first
    if dna:
        union = frozenset(IUPAC_BASES[first]) | frozenset(IUPAC_BASES[second])
        return _INVERSE_IUPAC[union]
    return "X"


def _canonical(letter: str) -> str:
    return "T" if letter == "U" else letter


def guess_kind(sequence: str) -> SequenceKind:
    """DNA if every letter is a nucleotide code (U counts) and at least half of them are
    A, C, G, T, U or N; protein otherwise.

    The share keeps peptides of code letters only (a His tag, HHHHHH) from passing for
    DNA. A peptide of A, C, G and T alone is still read as DNA; the user can say otherwise.
    """
    letters = [c for c in sequence.upper() if c.isalpha()]
    if not letters or not set(letters) <= set(_DNA_ALPHABET + "U"):
        return SequenceKind.PROTEIN if letters else SequenceKind.DNA
    plain = sum(1 for c in letters if c in "ACGTUN")
    return SequenceKind.DNA if 2 * plain >= len(letters) else SequenceKind.PROTEIN


# ---------------------------------------------------------------------- aligning

_MATRICES: dict[tuple[str, float, float], object] = {}


def _matrix(settings: PairwiseSettings):
    name = settings.matrix_name
    key = (name, settings.match, settings.mismatch) if name == SIMPLE_DNA else (name, 0, 0)
    if key not in _MATRICES:
        if name == SIMPLE_DNA:
            _MATRICES[key] = _simple_matrix(settings.match, settings.mismatch)
        else:
            _MATRICES[key] = substitution_matrices.load(_BIOPYTHON_NAMES.get(name, name))
    return _MATRICES[key]


def _simple_matrix(match: float, mismatch: float):
    matrix = substitution_matrices.Array(_DNA_ALPHABET, dims=2)
    for first in _DNA_ALPHABET:
        for second in _DNA_ALPHABET:
            if first == second and first in _DEFINITE_DNA:
                score = match
            elif set(IUPAC_BASES[first]) & set(IUPAC_BASES[second]):
                score = 0.0
            else:
                score = -mismatch
            matrix[first, second] = score
    return matrix


def _prepare(sequence: str, settings: PairwiseSettings, which: str) -> tuple[str, list[str]]:
    """The sequence as the aligner takes it, and the notes about what was changed."""
    sequence = sequence.upper()
    if not sequence:
        raise ValueError(f"the {which} sequence is empty")
    notes: list[str] = []
    if settings.kind is SequenceKind.DNA:
        text = sequence.replace("U", "T")
        invalid = sorted(set(text) - set(_DNA_ALPHABET))
        if invalid:
            raise ValueError(
                f"the {which} sequence is no DNA: unexpected "
                + ", ".join(repr(letter) for letter in invalid)
            )
        return text, notes
    alphabet = set(_matrix(settings).alphabet)
    changed = sorted(set(sequence) - alphabet)
    invalid = [letter for letter in changed if not letter.isalpha()]
    if invalid:
        raise ValueError(
            f"the {which} sequence is no protein: unexpected "
            + ", ".join(repr(letter) for letter in invalid)
        )
    if changed:
        notes.append(
            f"{', '.join(changed)} in the {which} sequence "
            f"{'is' if len(changed) == 1 else 'are'} scored as X"
        )
        sequence = "".join(letter if letter in alphabet else "X" for letter in sequence)
    return sequence, notes


def align_pair(
    first: str, second: str, settings: PairwiseSettings | None = None
) -> PairwiseAlignment:
    """Align two sequences. See the head of this module.

    Raises:
        ValueError: if a sequence is empty or not DNA (protein) as the settings say, or if
            the settings make no sense.
        AlignmentTooLarge: if the two sequences are too long to align exactly.
    """
    settings = settings or PairwiseSettings()
    settings.check()
    a, first_notes = _prepare(first, settings, "first")
    b, second_notes = _prepare(second, settings, "second")
    if len(a) * len(b) > MAX_CELLS:
        raise AlignmentTooLarge(
            f"{len(a):,} against {len(b):,} residues is too much to align exactly "
            f"(limit {MAX_CELLS:,} cells); align a stretch or a feature instead"
        )
    aligner = PairwiseAligner(
        mode="local" if settings.mode is AlignMode.LOCAL else "global",
        substitution_matrix=_matrix(settings),
        open_gap_score=-settings.gap_open,
        extend_gap_score=-settings.gap_extend,
    )
    if settings.mode is AlignMode.ENDS_FREE:
        aligner.end_gap_score = 0.0
    alignments = aligner.align(a, b)
    score = float(alignments.score)
    # ``len(alignments)`` can overflow: two long similar sequences have more optimal
    # alignments than a 64-bit number holds. Only the first is needed.
    best = (
        next(iter(alignments), None) if score > 0 or settings.mode is not AlignMode.LOCAL else None
    )
    first_columns: list[int] = []
    second_columns: list[int] = []
    if best is not None:
        first_columns, second_columns = columns_from_coordinates(best.coordinates)
        _shift_inner_gaps_left(first_columns, second_columns, a, b)
    return _built(
        first,
        second,
        a,
        b,
        settings,
        score,
        first_columns,
        second_columns,
        first_notes + second_notes,
    )


def pairwise_from_columns(
    first: str,
    second: str,
    settings: PairwiseSettings,
    score: float,
    first_columns: Sequence[int],
    second_columns: Sequence[int],
) -> PairwiseAlignment:
    """An alignment :func:`align_pair` made, from its columns, as when read back from a file.

    Raises:
        ValueError: if the sequences or settings are not as :func:`align_pair` takes them,
            or the columns are no alignment of the two sequences.
    """
    settings.check()
    a, first_notes = _prepare(first, settings, "first")
    b, second_notes = _prepare(second, settings, "second")
    if len(first_columns) != len(second_columns):
        raise ValueError("the two rows of an alignment must be equally long")
    if any(x == -1 and y == -1 for x, y in zip(first_columns, second_columns, strict=True)):
        raise ValueError("a column of an alignment holds no letter")
    for columns, length in ((first_columns, len(a)), (second_columns, len(b))):
        residues = [column for column in columns if column != -1]
        # One unbroken stretch; all of the sequence unless only the best stretch is aligned.
        start, end = (residues[0], residues[-1] + 1) if residues else (0, 0)
        whole = settings.mode is not AlignMode.LOCAL
        if (
            residues != list(range(start, end))
            or not 0 <= start <= end <= length
            or (whole and (start, end) != (0, length))
        ):
            raise ValueError("the columns of an alignment must run through the sequence")
    return _built(
        first,
        second,
        a,
        b,
        settings,
        score,
        list(first_columns),
        list(second_columns),
        first_notes + second_notes,
    )


def _built(
    first: str,
    second: str,
    a: str,
    b: str,
    settings: PairwiseSettings,
    score: float,
    first_columns: list[int],
    second_columns: list[int],
    notes: list[str],
) -> PairwiseAlignment:
    kinds = _kinds(a, b, first_columns, second_columns, settings)
    shown_first = first.upper()
    shown_second = second.upper()
    return PairwiseAlignment(
        shown_first,
        shown_second,
        settings,
        score,
        tuple(first_columns),
        tuple(second_columns),
        kinds,
        _differences(shown_first, shown_second, first_columns, second_columns, kinds),
        tuple(notes),
    )


def _shift_inner_gaps_left(
    first_columns: list[int], second_columns: list[int], first: str, second: str
) -> None:
    """Move the gaps inside the alignment leftmost; gaps at its ends stay where they are,
    since with free end gaps moving one inside would change the score."""
    count = len(first_columns)
    lead = 0
    while lead < count and (first_columns[lead] < 0 or second_columns[lead] < 0):
        lead += 1
    end = count
    while end > lead and (first_columns[end - 1] < 0 or second_columns[end - 1] < 0):
        end -= 1
    inner_first, inner_second = first_columns[lead:end], second_columns[lead:end]
    shift_gaps_left(inner_first, inner_second, first, second)
    first_columns[lead:end] = inner_first
    second_columns[lead:end] = inner_second


def _kinds(
    first: str,
    second: str,
    first_columns: list[int],
    second_columns: list[int],
    settings: PairwiseSettings,
) -> tuple[ColumnKind, ...]:
    matrix = _matrix(settings)
    dna = settings.kind is SequenceKind.DNA
    kinds: list[ColumnKind] = []
    for i, j in zip(first_columns, second_columns, strict=True):
        if i < 0:
            kinds.append(ColumnKind.GAP_IN_FIRST)
        elif j < 0:
            kinds.append(ColumnKind.GAP_IN_SECOND)
        else:
            x, y = first[i], second[j]
            kinds.append(_pair_kind(x, y, dna, matrix))
    return tuple(kinds)


def _pair_kind(x: str, y: str, dna: bool, matrix) -> ColumnKind:
    if dna:
        if x == y and x in _DEFINITE_DNA:
            return ColumnKind.IDENTICAL
        if set(IUPAC_BASES[x]) & set(IUPAC_BASES[y]):
            return ColumnKind.SIMILAR
        return ColumnKind.MISMATCH
    if x == y and x not in _UNSURE_PROTEIN:
        return ColumnKind.IDENTICAL
    return ColumnKind.SIMILAR if matrix[x, y] > 0 else ColumnKind.MISMATCH


def _differences(
    first: str,
    second: str,
    first_columns: list[int],
    second_columns: list[int],
    kinds: tuple[ColumnKind, ...],
) -> tuple[PairwiseDifference, ...]:
    differences: list[PairwiseDifference] = []
    count = len(kinds)
    column = 0
    while column < count:
        kind = kinds[column]
        if kind is ColumnKind.IDENTICAL:
            column += 1
            continue
        last = column
        while last + 1 < count and kinds[last + 1] is kind:
            last += 1
        firsts = [i for i in first_columns[column : last + 1] if i >= 0]
        seconds = [j for j in second_columns[column : last + 1] if j >= 0]
        differences.append(
            PairwiseDifference(
                kind,
                column,
                last,
                firsts[0] if firsts else _after(first_columns, column),
                len(firsts),
                "".join(first[i] for i in firsts),
                seconds[0] if seconds else _after(second_columns, column),
                len(seconds),
                "".join(second[j] for j in seconds),
            )
        )
        column = last + 1
    return tuple(differences)


def _after(columns: list[int], column: int) -> int:
    """Where a run of gaps starting at ``column`` lies: after the last residue before it,
    or at the first one after it when the run opens the alignment."""
    before = next((i for i in reversed(columns[:column]) if i >= 0), None)
    if before is not None:
        return before + 1
    return next((i for i in columns[column:] if i >= 0), 0)


# ---------------------------------------------------------------------- circular DNA

ORIENT_WORD: Final = 16
_ORIENT_SPREAD: Final = 40
_ORIENT_HITS_PER_WORD: Final = 8


@dataclass(frozen=True, slots=True)
class Orientation:
    """How to turn a circular second sequence onto the first: start it at ``rotation``,
    then, with ``reverse``, take the reverse complement. ``votes`` is the number of words
    that agree; 0 if none was found, and the sequence is then left as it is."""

    rotation: int = 0
    reverse: bool = False
    votes: int = 0


def orient_circular(first: str, second: str) -> Orientation:
    """The rotation and strand of ``second`` that best match ``first``; see the head of
    this module. Both are circular DNA."""
    from core.model.alphabet import reverse_complement

    first = first.upper().replace("U", "T")
    second = second.upper().replace("U", "T")
    best = Orientation()
    if not first or not second:
        return best
    for reverse in (False, True):
        target = reverse_complement(second) if reverse else second
        votes, shift = _vote(first, target)
        if votes > best.votes:
            # first[i] lies at target[i + shift]; the target rotated by ``shift`` starts
            # where the first does. For the reverse strand, rotate the original so that
            # its reverse complement starts there.
            rotation = shift if not reverse else (len(second) - shift) % len(second)
            best = Orientation(rotation, reverse, votes)
    return best


def _vote(first: str, target: str) -> tuple[int, int]:
    length = len(target)
    haystack = target + target[: ORIENT_WORD - 1]
    shifts: list[int] = []
    for offset in range(0, len(first) - ORIENT_WORD + 1, ORIENT_WORD):
        word = first[offset : offset + ORIENT_WORD]
        if not set(word) <= _DEFINITE_DNA:
            continue
        found = haystack.find(word)
        hits = 0
        while 0 <= found < length and hits < _ORIENT_HITS_PER_WORD:
            shifts.append((found - offset) % length)
            hits += 1
            found = haystack.find(word, found + 1)
    if not shifts:
        return 0, 0
    shifts.sort()
    shifts += [s + length for s in shifts if s < _ORIENT_SPREAD]
    best_votes, best_shift, low = 0, 0, 0
    for high, shift in enumerate(shifts):
        while shift - shifts[low] > _ORIENT_SPREAD:
            low += 1
        if high - low + 1 > best_votes:
            best_votes = high - low + 1
            best_shift = shifts[(low + high) // 2]
    return best_votes, best_shift % length
