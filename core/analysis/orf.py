"""Open reading frames (ORFs).

ORFs are candidates for coding regions, not genes. The rules:

- An ORF runs from a start codon to the first stop codon in the same frame. Each stop
  codon ends at most one ORF, and that ORF begins at the start codon furthest upstream,
  so it is the longest one. Start codons further inside the same frame are not reported
  on their own; ORFs in other frames or on the other strand are, even when they lie
  inside a longer ORF.
- Start codons (``starts``): ``"atg"`` (the default) accepts ATG only. ``"alternative"``
  also accepts the alternative initiation codons of the genetic code (Biopython's
  ``CodonTable.start_codons``; table 11: ATA ATC ATG ATT CTG GTG TTG); the first residue
  is then given as M, as a ribosome reads it. ``"any"`` reads from stop to stop: the ORF
  begins with the first codon after the previous stop.
- Stop codons come from the NCBI genetic code, table 1 by default (11 for bacteria and
  plastids). With ATG as the only start both tables give the same ORFs.
- Ambiguous bases: a codon ends an ORF only if every reading of it is a stop (TAR and TRA
  in table 1). A codon that only may be a stop (TAN) does not end it. A start codon must
  be unambiguous. An ORF with a residue that is not certain (X, or B, Z, J for two
  possible amino acids) is flagged ``ambiguous``.
- Length is counted in codons without the stop: the start codon counts, the stop does
  not, so an ORF of ``codons`` codons covers ``3 * codons + 3`` bases. The minimum is
  ``DEFAULT_MIN_CODONS`` unless given, never below ``MIN_CODONS_FLOOR``.
- Circular molecules: ORFs run across the origin and are then stored as two segments in
  biological order. An ORF never covers more than the whole molecule. When the length
  is not a multiple of three, a frame continues in another frame after one turn; if a
  stop has no other stop upstream within one turn, its ORF begins at the furthest start
  codon within one turn. A frame that has no stop all round has no ORF;
  ``frames_without_stop`` names such frames so that the caller can say so.
- Linear molecules: an ORF that runs off the 3' end without a stop is reported only
  with ``include_open_ends``. Its open end is fuzzy (``>`` on the forward strand, ``<``
  on the reverse strand) and its length counts the complete codons only. With
  ``starts="any"`` the same holds for the stretch before the first stop of a frame,
  whose beginning lies outside the sequence: it is reported only with
  ``include_open_ends``, with a fuzzy 5' end.
- Frames are numbered as in ``core.analysis.translation`` and taken at the 5'-most
  codon: a forward ORF starting at top-strand position ``p`` (0-based) is in frame
  ``p % 3 + 1``; a reverse ORF whose first codon ends ``d`` bases before the end of the
  top strand is in frame ``-(d % 3 + 1)``.

The search scans each strand with regular expressions for stop and start codons and
pairs them by bisection, so that a 200 kb molecule takes a fraction of a second.
"""

from __future__ import annotations

import itertools
import re
from bisect import bisect_left
from dataclasses import dataclass
from functools import cache
from typing import Final, Literal

from Bio.Data import CodonTable
from Bio.Seq import translate as _bio_translate

from core.model.alphabet import IUPAC_DNA, normalize_nucleotides, reverse_complement
from core.model.location import Location, Segment, Strand

StartMode = Literal["atg", "alternative", "any"]
START_MODES: Final = ("atg", "alternative", "any")
DEFAULT_TABLE: Final = 1
DEFAULT_MIN_CODONS: Final = 100
MIN_CODONS_FLOOR: Final = 10

# Residues of a translation that stand for more than one amino acid (or a possible stop).
_UNCERTAIN: Final = frozenset("XBZJ")


@dataclass(frozen=True, slots=True)
class OrfSettings:
    """How ORFs are searched: the arguments of :func:`find_orfs` after the sequence."""

    min_codons: int = DEFAULT_MIN_CODONS
    starts: StartMode = "atg"
    table: int = DEFAULT_TABLE
    include_open_ends: bool = False


@dataclass(frozen=True, slots=True)
class Orf:
    """One open reading frame.

    Attributes:
        location: where it lies, including the stop codon; on one strand, two segments
            if it runs across the origin, fuzzy at an end that is open.
        frame: +1..+3 or -1..-3, of the 5'-most codon (see the module docstring).
        codons: length in codons without the stop, equal to ``len(protein)``.
        start_codon: the first codon as written in the sequence.
        protein: the translation without the stop; with alternative starts the first
            residue is M.
        table: the NCBI genetic code used.
        has_stop: False for an ORF that runs off the 3' end of a linear sequence.
        ambiguous: the protein has residues that are not certain because of ambiguous
            bases.
    """

    location: Location
    frame: int
    codons: int
    start_codon: str
    protein: str
    table: int
    has_stop: bool = True
    ambiguous: bool = False

    @property
    def strand(self) -> Strand:
        strand = self.location.strand
        assert strand is not None  # an ORF lies on one strand
        return strand

    @property
    def open_start(self) -> bool:
        """True if the beginning lies outside a linear sequence (``starts="any"`` only)."""
        first = self.location.segments[0]
        return first.fuzzy_end if self.strand is Strand.REVERSE else first.fuzzy_start


@dataclass(frozen=True, slots=True)
class _Code:
    residues: dict[str, str]  # every codon of IUPAC DNA letters -> residue
    stop: re.Pattern[str]
    starts: dict[str, re.Pattern[str]]
    alternative_starts: frozenset[str]


def _lookahead(codons: frozenset[str]) -> re.Pattern[str]:
    """A pattern that finds every position where one of ``codons`` begins.

    The rest of each codon is a lookahead, so that overlapping codons, those in every
    frame, are found. Grouped by the first base, which lets the expression engine skip
    quickly over positions where no codon can begin.
    """
    by_first: dict[str, list[str]] = {}
    for codon in sorted(codons):
        by_first.setdefault(codon[0], []).append(codon[1:])
    return re.compile(
        "|".join(f"{first}(?={'|'.join(rests)})" for first, rests in sorted(by_first.items()))
    )


@cache
def _code(table: int) -> _Code:
    if table not in CodonTable.unambiguous_dna_by_id:
        known = ", ".join(str(t) for t in sorted(CodonTable.unambiguous_dna_by_id))
        raise ValueError(f"there is no genetic code {table}; known are {known}")
    letters = sorted(IUPAC_DNA)
    residues = {
        codon: str(_bio_translate(codon, table=table))
        for codon in ("".join(c) for c in itertools.product(letters, repeat=3))
    }
    stops = frozenset(codon for codon, residue in residues.items() if residue == "*")
    alternative = frozenset(CodonTable.unambiguous_dna_by_id[table].start_codons) | {"ATG"}
    return _Code(
        residues=residues,
        stop=_lookahead(stops),
        starts={"atg": _lookahead(frozenset({"ATG"})), "alternative": _lookahead(alternative)},
        alternative_starts=alternative,
    )


def _by_phase(pattern: re.Pattern[str], text: str, turn: int | None = None) -> list[list[int]]:
    """Where ``pattern`` matches in ``text``, by position modulo 3.

    ``turn``: ``text`` is a circular strand of this length followed by itself, so the
    matches are searched in the first turn only and repeated one turn later.
    """
    if turn is None:
        positions = [match.start() for match in pattern.finditer(text)]
    else:
        once = [
            match.start() for match in pattern.finditer(text, 0, turn + 2) if match.start() < turn
        ]
        positions = once + [position + turn for position in once]
    phases: list[list[int]] = [[], [], []]
    for position in positions:
        phases[position % 3].append(position)
    return phases


def _first_begin(phase: int, begins: list[int] | None, low: int, before: int) -> int | None:
    """The first start codon of a frame at or after ``low`` that begins before ``before``.

    ``begins`` are the start codons of the frame in ascending order; ``None`` means that
    every codon counts as a start (stop to stop), so the first codon of the frame at or
    after ``low`` is taken.
    """
    if begins is None:
        begin = low + (phase - low) % 3
    else:
        index = bisect_left(begins, low)
        if index == len(begins):
            return None
        begin = begins[index]
    return begin if begin < before else None


def _strand_spans(
    strand: str,
    circular: bool,
    code: _Code,
    starts: StartMode,
    min_codons: int,
    include_open_ends: bool,
) -> tuple[list[tuple[str, int, int, bool, bool]], list[list[int]]]:
    """ORFs of one strand as ``(text, begin, end, has_stop, open_start)``, and the stop
    codons by phase.

    ``begin`` and ``end`` index ``text``, which is the strand itself or, for a circle,
    the strand followed by itself, so that ``begin % len(strand)`` is the position on
    the strand. The stops are positions in ``text``.
    """
    n = len(strand)
    # On a circle every stop codon is taken once, at its copy in [n, 2n); everything up
    # to one turn upstream of it lies inside the text.
    text = (strand * 3)[: 2 * n + 2] if circular else strand
    turn = n if circular else None
    stops = _by_phase(code.stop, text, turn)
    begins = None if starts == "any" else _by_phase(code.starts[starts], text, turn)
    # No ORF fits between a stop and the codon before ``low`` if they are closer than this.
    shortest = 3 * min_codons
    spans: list[tuple[str, int, int, bool, bool]] = []

    for phase in range(3):
        phase_stops = stops[phase]
        phase_begins = None if begins is None else begins[phase]

        if circular:
            first = bisect_left(phase_stops, n)
            last = bisect_left(phase_stops, 2 * n)
            for index in range(first, last):
                stop = phase_stops[index]
                low = stop + 3 - n  # at most one turn
                if index > 0:
                    low = max(low, phase_stops[index - 1] + 3)
                if stop - low < shortest:
                    continue
                begin = _first_begin(phase, phase_begins, low, stop)
                if begin is not None and (stop - begin) // 3 >= min_codons:
                    spans.append((text, begin, stop + 3, True, False))
            continue

        previous = None
        for stop in phase_stops:
            low = phase if previous is None else previous + 3
            open_start = previous is None and starts == "any"
            previous = stop
            if (open_start and not include_open_ends) or stop - low < shortest:
                continue
            begin = _first_begin(phase, phase_begins, low, stop)
            if begin is not None and (stop - begin) // 3 >= min_codons:
                spans.append((text, begin, stop + 3, True, open_start))
        if include_open_ends and n - phase >= 3:
            end = phase + 3 * ((n - phase) // 3)
            low = phase if previous is None else previous + 3
            begin = _first_begin(phase, phase_begins, low, end)
            if begin is not None and (end - begin) // 3 >= min_codons:
                spans.append((text, begin, end, False, previous is None and starts == "any"))
    return spans, stops


def _location(
    begin: int, length: int, n: int, strand: Strand, has_stop: bool, open_start: bool
) -> Location:
    open_end = not has_stop
    if strand is Strand.FORWARD:
        end = begin + length
        if end <= n:
            return Location((Segment(begin, end, strand, open_start, open_end),))
        return Location((Segment(begin, n, strand), Segment(0, end - n, strand)))
    # ``begin`` counts from the end of the top strand.
    top_end = n - begin
    top_start = top_end - length
    if top_start >= 0:
        return Location((Segment(top_start, top_end, strand, open_end, open_start),))
    # Biological order: the 5' part (highest coordinates, up to the origin) first.
    return Location((Segment(0, top_end, strand), Segment(n + top_start, n, strand)))


def find_orfs_and_open_frames(
    sequence: str,
    circular: bool,
    *,
    table: int = DEFAULT_TABLE,
    min_codons: int = DEFAULT_MIN_CODONS,
    starts: StartMode = "atg",
    include_open_ends: bool = False,
) -> tuple[tuple[Orf, ...], tuple[int, ...]]:
    """All ORFs on both strands, by position on the top strand, and on a circle the
    frames without any stop codon (as :func:`frames_without_stop`; empty on a linear
    sequence).

    Args:
        sequence: DNA or RNA, top strand 5'->3'.
        circular: whether the molecule is circular; then ORFs run across the origin.
        table: number of the NCBI genetic code.
        min_codons: minimum length in codons without the stop, at least
            ``MIN_CODONS_FLOOR``.
        starts: ``"atg"``, ``"alternative"`` or ``"any"`` (see the module docstring).
        include_open_ends: on a linear sequence also report ORFs that run off its end.

    Raises:
        ValueError: for an unknown genetic code or start mode, a minimum below the
            floor, or a sequence that is not a nucleotide sequence.
    """
    if starts not in START_MODES:
        raise ValueError(f"unknown start codon mode {starts!r}; use one of {START_MODES}")
    if min_codons < MIN_CODONS_FLOOR:
        raise ValueError(f"the minimum length must be at least {MIN_CODONS_FLOOR} codons")
    code = _code(table)
    normalized = normalize_nucleotides(sequence)
    rna = "U" in normalized
    top = normalized.replace("U", "T")
    n = len(top)
    if n < 3 * min_codons:
        # Too short for an ORF; a frame without a stop is still worth saying.
        return (), frames_without_stop(top, True, table=table) if circular and n else ()

    orfs = []
    open_frames: list[int] = []
    for strand, text_strand in ((Strand.FORWARD, top), (Strand.REVERSE, reverse_complement(top))):
        sign = 1 if strand is Strand.FORWARD else -1
        spans, stops = _strand_spans(
            text_strand, circular, code, starts, min_codons, include_open_ends
        )
        if circular:
            open_frames.extend(sign * (phase + 1) for phase in _phases_without_stop(stops, n))
        for text, begin, end, has_stop, open_start in spans:
            coding_end = end - 3 if has_stop else end
            residues = code.residues
            protein = "".join([residues[text[i : i + 3]] for i in range(begin, coding_end, 3)])
            start_codon = text[begin : begin + 3]
            if starts == "alternative" and start_codon in code.alternative_starts:
                protein = "M" + protein[1:]
            position = begin % n
            orfs.append(
                Orf(
                    location=_location(position, end - begin, n, strand, has_stop, open_start),
                    frame=sign * (position % 3 + 1),
                    codons=len(protein),
                    start_codon=start_codon.replace("T", "U") if rna else start_codon,
                    protein=protein,
                    table=table,
                    has_stop=has_stop,
                    ambiguous=not _UNCERTAIN.isdisjoint(protein),
                )
            )
    orfs.sort(key=lambda orf: (orf.location.on_top_strand().segments[0].start, -orf.frame))
    return tuple(orfs), tuple(open_frames)


def find_orfs(
    sequence: str,
    circular: bool,
    *,
    table: int = DEFAULT_TABLE,
    min_codons: int = DEFAULT_MIN_CODONS,
    starts: StartMode = "atg",
    include_open_ends: bool = False,
) -> tuple[Orf, ...]:
    """All ORFs on both strands, by position on the top strand.

    Args:
        sequence: DNA or RNA, top strand 5'->3'.
        circular: whether the molecule is circular; then ORFs run across the origin.
        table: number of the NCBI genetic code.
        min_codons: minimum length in codons without the stop, at least
            ``MIN_CODONS_FLOOR``.
        starts: ``"atg"``, ``"alternative"`` or ``"any"`` (see the module docstring).
        include_open_ends: on a linear sequence also report ORFs that run off its end.

    Raises:
        ValueError: for an unknown genetic code or start mode, a minimum below the
            floor, or a sequence that is not a nucleotide sequence.
    """
    orfs, _ = find_orfs_and_open_frames(
        sequence,
        circular,
        table=table,
        min_codons=min_codons,
        starts=starts,
        include_open_ends=include_open_ends,
    )
    return orfs


def _phases_without_stop(stops: list[list[int]], n: int) -> list[int]:
    """The phases of a circular strand of ``n`` bases without a stop all round, from its
    stops by phase in the text of :func:`_strand_spans`."""
    # One turn: the stops that begin in [0, n); the text reads on beyond n.
    within = [[p for p in phase_stops if p < n] for phase_stops in stops]
    if n % 3 == 0:
        return [phase for phase in range(3) if not within[phase]]
    # The three frames join into one reading: stops in all or none.
    return [] if any(within) else [0, 1, 2]


def frames_without_stop(
    sequence: str, circular: bool, *, table: int = DEFAULT_TABLE
) -> tuple[int, ...]:
    """The frames (numbered as in ``FRAMES``) in which no codon is certainly a stop.

    On a circle a frame is read all round; when the length is not a multiple of three
    the three frames of a strand join into one reading, so they have stops together or
    not at all. On a linear sequence only complete codons count.
    """
    code = _code(table)
    top = normalize_nucleotides(sequence).replace("U", "T")
    n = len(top)
    result = []
    for sign, strand in ((1, top), (-1, reverse_complement(top))):
        if circular and n:
            text = (strand * 3)[: n + 2]
            positions = [m.start() for m in code.stop.finditer(text)]
            if n % 3 == 0:
                with_stop = {p % 3 for p in positions}
            else:
                with_stop = {0, 1, 2} if positions else set()
        else:
            with_stop = {m.start() % 3 for m in code.stop.finditer(strand)}
        result.extend(sign * (phase + 1) for phase in range(3) if phase not in with_stop)
    return tuple(result)
