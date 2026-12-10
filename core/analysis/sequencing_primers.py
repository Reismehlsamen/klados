"""Sequencing primers along a construct (primer walking), so that Sanger reads cover it.

The model of a read
===================

A Sanger read starts at the 3' end of its primer and runs away from it, downstream on the
primer's strand. The first bases after the primer cannot be read (``skip``, default 50);
after that the read is taken to be good for ``read_length`` bases (default 800). These
are rules of thumb for a capillary run, not a promise; poor templates read shorter.

So a forward primer whose 3' end lies at position ``e`` (between bases, top strand) reads
``[e + skip, e + skip + read_length)``; a reverse primer whose 3' end lies at ``e`` (the
start of its location) reads ``[e - skip - read_length, e - skip)``.

The walk
========

For each strand asked for, primers are placed one after the other along the region:

- The first one lies just before the region: its 3' end between ``skip + (max_spacing -
  min_spacing)`` and ``skip`` bases upstream of the region's first base (on the reverse
  strand: downstream of the last base), so that its read starts on or before the region.
- Each next one has its 3' end ``min_spacing`` to ``max_spacing`` bases (default 500 to
  700) downstream of the previous one. Because ``max_spacing`` may not exceed
  ``read_length``, neighbouring reads overlap and leave no gap.
- The walk ends with the first primer whose read reaches the end of the region.

With ``overlap`` set and both strands asked for, the strands share the region instead of
each covering all of it: forward reads cover the first ``(size + overlap) / 2`` bases
(rounded up), reverse reads the last as many, so they meet in the middle and overlap by at
least ``overlap`` bases. Each base is then read once (twice where they overlap); a region
of up to about two reads minus the overlap needs one primer per strand. Without
``overlap`` (the default) each strand covers the whole region, and every base is read
from both sides.

Each window is searched in steps of 50 positions, from its far end back, so that the
primers lie as far apart as the window allows and fewer are needed. In each step primer3
proposes candidates (:func:`~core.analysis.primer.design_primer_candidates`, with the
design settings: length, Tm, GC, and no hairpin or self-dimer with a Tm of 47 °C or
more). The first step with a candidate that binds nowhere else on the whole template
(:mod:`core.analysis.primer_check`) gives the primer, its best candidate by primer3's
penalty; a second site would give a mixed read. If every candidate binds elsewhere too,
the walk takes the best one of the farthest step anyway and says so. If there is no
candidate at all, the window is reported and the walk goes on as if a primer sat at its
far end; the read model then shows the gap. A window that lies wholly off a linear
template is not reported: there is no room for a primer, and the gap shows it.

On a ring the region may run across the origin, and ``start == end`` means the whole
ring, beginning at ``start``; primers before the first base then lie at the end of the
sequence. On a linear template no primer can lie before the first base, so the first
``skip`` bases (and the last ones, for the reverse strand) are not covered on that strand.

Primers you already have
========================

Primers of the lab's list (``existing``) come first: they are in the freezer, a new one is
an order. Each is looked up once on the whole template. It is *usable* if it binds exactly
once (no second site, so no mixed read), its annealed part pairs without a single mismatch
and has at least :data:`EXISTING_MIN_ANNEALED` bases (a 3' end that long is what a read
needs; a tail on the 5' side does no harm), the Tm of that annealed part reaches
:data:`EXISTING_MIN_TM` (a tail never pairs in a sequencing reaction, so it does not
count), no hairpin or dimer of the whole primer is critical (``STRUCTURE_TM_LIMIT``, as
for a designed primer), and it is not degenerate. Its 3' end counts as
for a designed primer.

In each window of the walk the usable primer with the 3' end farthest along wins, if there
is one; primer3 is only asked for a window that has none. So a plan names which primers
are taken from the list (:attr:`SequencingPrimer.existing`) and which are designed and
must be ordered (:attr:`SequencingPlan.to_order`). An existing primer sits where it sits:
it is not tuned to the Tm settings, only checked for binding.

Coverage
========

From the primers chosen, the plan computes which parts of the region no read covers
(``gaps``) and, if both strands were asked for to cover all of it (no ``overlap``), which
parts only one strand covers (``single_strand``). It is computed from the read model, not
from the walk, so it holds whatever the walk did.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field

from core.analysis.primer import (
    BindingRules,
    BindingSite,
    Conditions,
    DesignedPrimer,
    DesignSettings,
    analyze_primer,
    design_primer_candidates,
    is_degenerate,
    wrapped_location,
)
from core.analysis.primer_check import PrimerChecker, SiteCheck
from core.messages import Message
from core.model.alphabet import normalize_nucleotides
from core.model.location import Location, Strand
from core.model.primer import Primer

# Windows are searched in steps of this many 3' end positions, from the far end back.
STEP = 50
# An existing primer must pair this many bases perfectly to be used (M13 -20 has 17).
EXISTING_MIN_ANNEALED = 17
# The annealed part of an existing primer must reach this Tm (SantaLucia 1998 under the
# conditions given), and its hairpins and dimers must stay below STRUCTURE_TM_LIMIT like
# those of a designed primer. The bound lies just below the lowest of the common universal
# sequencing primers, SP6 (ATTTAGGTGACACTATAG, 44.5 °C at primer3's defaults), so that
# they stay usable while a short AT-rich match (17 nt, about 30 °C) does not.
EXISTING_MIN_TM = 44.0


@dataclass(frozen=True, slots=True)
class WalkSettings:
    """Where sequencing primers go (see the module header)."""

    min_spacing: int = 500
    max_spacing: int = 700
    skip: int = 50
    read_length: int = 800
    forward: bool = True
    reverse: bool = True
    design: DesignSettings = field(default_factory=DesignSettings)
    overlap: int | None = None

    def __post_init__(self) -> None:
        if not 1 <= self.min_spacing <= self.max_spacing:
            raise ValueError(Message("walk.spacing"))
        if self.max_spacing > self.read_length:
            raise ValueError(Message("walk.spacing_beyond_read"))
        if self.skip < 0:
            raise ValueError(Message("walk.negative_skip"))
        if not (self.forward or self.reverse):
            raise ValueError(Message("walk.no_strand"))
        if self.overlap is not None and self.overlap < 0:
            raise ValueError(Message("walk.negative_overlap"))


@dataclass(frozen=True, slots=True)
class SequencingPrimer:
    """A chosen primer, where its 3' end lies, the stretch its read is expected to cover
    (on the template, clipped to it on a linear one) and where else it binds.

    ``existing`` is the primer of the list this one is, or None for a primer designed
    here, which has to be ordered. For an existing primer ``primer`` holds its figures
    (Tm and GC of the annealed part, structures of the whole primer, no penalty) and
    ``primer.sequence`` is the whole primer with its tail.
    """

    primer: DesignedPrimer
    three_prime_end: int
    read: Location
    check: SiteCheck
    existing: Primer | None = None

    @property
    def strand(self) -> Strand:
        return self.primer.location.segments[0].strand


@dataclass(frozen=True, slots=True)
class MissingPrimer:
    """A window in which primer3 found no primer: 3' ends from ``earliest`` to ``latest``
    (top strand, inclusive, modulo the length on a ring)."""

    strand: Strand
    earliest: int
    latest: int


@dataclass(frozen=True, slots=True)
class SequencingPlan:
    """The primers of a walk, forward strand first, each strand in reading order."""

    region: Location
    primers: tuple[SequencingPrimer, ...]
    missing: tuple[MissingPrimer, ...]
    gaps: tuple[Location, ...]
    single_strand: tuple[Location, ...]

    @property
    def is_complete(self) -> bool:
        return not self.gaps

    @property
    def to_order(self) -> tuple[SequencingPrimer, ...]:
        """The primers designed here, which the lab does not have yet."""
        return tuple(p for p in self.primers if p.existing is None)

    @property
    def from_list(self) -> tuple[SequencingPrimer, ...]:
        """The primers taken from the lab's list."""
        return tuple(p for p in self.primers if p.existing is not None)

    @property
    def nonspecific(self) -> tuple[SequencingPrimer, ...]:
        return tuple(p for p in self.primers if not p.check.is_specific)


def design_sequencing_primers(
    template: str,
    start: int,
    end: int,
    *,
    circular: bool = False,
    settings: WalkSettings | None = None,
    conditions: Conditions | None = None,
    rules: BindingRules | None = None,
    existing: Sequence[Primer] = (),
    progress: Callable[[int, int], bool] | None = None,
) -> SequencingPlan:
    """Sequencing primers that cover ``template[start:end]`` (see the module header).

    ``existing`` are the primers the lab already has; usable ones are taken before any
    is designed.

    ``progress(done, total)`` is called before each window with the bases walked so far
    and the bases to walk; when it returns False the walk stops, and the plan shows
    what is covered by then.

    Raises:
        ValueError: if the region lies outside the template or primer3 cannot work with
            the input.
    """
    settings = settings or WalkSettings()
    text = normalize_nucleotides(template).replace("U", "T")
    length = len(text)
    if not (0 <= start <= length and 0 <= end <= length) or length == 0:
        raise ValueError(Message("primer.region_outside"))
    if circular:
        size = (end - start) % length or length
    else:
        if end <= start:
            raise ValueError(Message("primer.region_empty"))
        size = end - start
    longest = max([settings.design.max_length, *(len(p.sequence) for p in existing)])
    checker = PrimerChecker(text, circular=circular, rules=rules, longest=longest)
    pool = _usable_existing(existing, checker, conditions)
    strands = [
        strand
        for strand, wanted in (
            (Strand.FORWARD, settings.forward),
            (Strand.REVERSE, settings.reverse),
        )
        if wanted
    ]
    # The bases each strand walks, from its own end of the region (see the module header).
    shared = settings.overlap is not None and len(strands) == 2
    part = min(size, (size + settings.overlap + 1) // 2) if shared else size
    total = part * len(strands)
    walked = 0
    primers: list[SequencingPrimer] = []
    missing: list[MissingPrimer] = []
    stopped = False
    for strand in strands:
        sign = 1 if strand is Strand.FORWARD else -1

        def report(done: int, walked: int = walked) -> bool:
            return progress is None or progress(walked + max(0, min(done, part)), total)

        # Positions u along the walk, u = x on the forward strand and u = -x on the
        # reverse one, so that both strands walk towards larger u. The region is
        # [first, first + size) in u.
        first = start if strand is Strand.FORWARD else -(start + size)
        slack = settings.max_spacing - settings.min_spacing
        window = (first - settings.skip - slack, first - settings.skip)
        while True:
            if not report(window[1] - first):
                stopped = True
                break
            chosen = _pick_existing(pool[strand], window, sign, length, circular)
            if chosen is None:
                chosen = _pick(text, strand, window, checker, settings, conditions, circular)
            if chosen is None:
                low, high = _feasible(window, strand, length, settings, circular)
                if low <= high:  # room for a primer, but none fits the rules
                    earliest, latest = (low, high) if sign > 0 else (-high, -low)
                    missing.append(
                        MissingPrimer(
                            strand,
                            _wrap(earliest, length, circular),
                            _wrap(latest, length, circular),
                        )
                    )
                position = window[1]
            else:
                candidate, check, three_prime, taken = chosen
                position = sign * three_prime
                primers.append(
                    SequencingPrimer(
                        candidate,
                        _wrap(three_prime, length, circular),
                        _read(three_prime, strand, settings, length, circular),
                        check,
                        taken,
                    )
                )
            if position + settings.skip + settings.read_length >= first + part:
                break
            window = (position + settings.min_spacing, position + settings.max_spacing)
        if stopped:
            break
        walked += part
    region = wrapped_location(start, size, Strand.FORWARD, length)
    gaps, single = _coverage(
        primers, strands, start, size, settings, length, circular, compare=not shared
    )
    return SequencingPlan(region, tuple(primers), tuple(missing), gaps, single)


def _feasible(
    window: tuple[int, int], strand: Strand, length: int, settings: WalkSettings, circular: bool
) -> tuple[int, int]:
    """The part of a window (in walk positions u) where a primer fits on the template:
    all of it on a ring; on a linear template, where the whole primer lies on it."""
    low, high = window
    if circular:
        return low, high
    shortest = settings.design.min_length
    if strand is Strand.FORWARD:  # 3' end x = u, the primer lies before it
        return max(low, shortest), min(high, length)
    return max(low, -(length - shortest)), min(high, 0)  # x = -u, the primer lies after it


def _pick(
    text: str,
    strand: Strand,
    window: tuple[int, int],
    checker: PrimerChecker,
    settings: WalkSettings,
    conditions: Conditions | None,
    circular: bool,
) -> tuple[DesignedPrimer, SiteCheck, int, None] | None:
    """The primer for one window of the walk, and its 3' end (unwrapped, top strand).

    The window is searched in steps of :data:`STEP` 3' end positions, from its far end
    back. The first step with a candidate that binds only at its place gives the primer,
    its best one by primer3's penalty; if no step has one, the best candidate of the
    farthest step with any.
    """
    length = len(text)
    low, high = _feasible(window, strand, length, settings, circular)
    fallback = None
    sign = 1 if strand is Strand.FORWARD else -1
    while high >= low:
        step_low = max(low, high - STEP + 1)
        earliest, latest = (step_low, high) if sign > 0 else (-high, -step_low)
        candidates = design_primer_candidates(
            text,
            strand,
            earliest,
            latest,
            circular=circular,
            settings=settings.design,
            conditions=conditions,
        )
        for candidate in candidates:
            check = checker.check(candidate.sequence, candidate.location)
            three_prime = _three_prime(candidate, earliest, length, circular)
            if check.is_specific:
                return candidate, check, three_prime, None
            if fallback is None:
                fallback = candidate, check, three_prime, None
        high = step_low - 1
    return fallback


@dataclass(frozen=True, slots=True)
class _Usable:
    """A primer of the list that can be used for sequencing: where it binds, on what."""

    primer: Primer
    site: BindingSite
    check: SiteCheck
    figures: DesignedPrimer


def _usable_existing(
    existing: Sequence[Primer], checker: PrimerChecker, conditions: Conditions | None
) -> dict[Strand, list[_Usable]]:
    """The primers of the list that may be used (see the module header), by strand, each
    sorted by its 3' end on the top strand. Equal sequences count once, the first wins."""
    pool: dict[Strand, list[_Usable]] = {Strand.FORWARD: [], Strand.REVERSE: []}
    seen: set[str] = set()
    for primer in existing:
        sequence = primer.sequence
        if sequence in seen or is_degenerate(sequence):
            continue
        seen.add(sequence)
        check = checker.check(sequence)
        site = check.intended
        if (
            site is None
            or check.off_targets
            or site.mismatches
            or len(site.annealed) < EXISTING_MIN_ANNEALED
        ):
            continue
        figures = _figures(site, conditions)
        if figures.tm < EXISTING_MIN_TM or _has_critical_structure(site.primer, conditions):
            continue
        pool[site.strand].append(_Usable(primer, site, check, figures))
    for entries in pool.values():
        entries.sort(key=lambda u: u.site.three_prime_end)
    return pool


def _has_critical_structure(sequence: str, conditions: Conditions | None) -> bool:
    """Whether a hairpin or dimer of the whole primer reaches STRUCTURE_TM_LIMIT."""
    structures = analyze_primer(sequence, conditions).structures
    return any(structure.is_concern for structure in structures)


def _figures(site: BindingSite, conditions: Conditions | None) -> DesignedPrimer:
    """The figures of an existing primer in the form of a designed one: Tm and GC of the
    annealed part, hairpin and dimers of the whole primer; no penalty, no problems."""
    whole = analyze_primer(site.primer, conditions)
    hairpin, dimer, dimer_3 = (s.tm if s.found else 0.0 for s in whole.structures)
    annealed = analyze_primer(site.annealed, conditions)
    return DesignedPrimer(
        site.primer,
        site.location,
        annealed.tm if annealed.tm is not None else 0.0,
        annealed.gc_percent,
        hairpin,
        dimer,
        dimer_3,
        0.0,
    )


def _pick_existing(
    pool: list[_Usable], window: tuple[int, int], sign: int, length: int, circular: bool
) -> tuple[DesignedPrimer, SiteCheck, int, Primer] | None:
    """The usable primer of the list whose 3' end lies farthest along the window (walk
    positions u, as in the walk), with that end unwrapped into the window."""
    low, high = window
    best: tuple[int, _Usable] | None = None
    for usable in pool:
        x = usable.site.three_prime_end
        u = sign * x
        if circular:
            u = high - (high - u) % length  # the largest equivalent position <= high
        if low <= u <= high and (best is None or u > best[0]):
            best = u, usable
    if best is None:
        return None
    u, usable = best
    return usable.figures, usable.check, sign * u, usable.primer


def _three_prime(primer: DesignedPrimer, earliest: int, length: int, circular: bool) -> int:
    """The 3' end of a candidate, unwrapped into the window it was found in."""
    location = primer.location
    if primer.location.segments[0].strand is Strand.FORWARD:
        position = location.segments[-1].end
    else:
        position = location.segments[-1].start
    if circular:  # the same position modulo the length, inside the window
        position = earliest + (position - earliest) % length
    return position


def _wrap(position: int, length: int, circular: bool) -> int:
    return position % length if circular else position


def _read(
    three_prime: int, strand: Strand, settings: WalkSettings, length: int, circular: bool
) -> Location:
    if strand is Strand.FORWARD:
        low = three_prime + settings.skip
    else:
        low = three_prime - settings.skip - settings.read_length
    high = low + settings.read_length
    if not circular:
        low, high = max(low, 0), min(high, length)
        return Location.simple(low, max(low, high), strand)
    return wrapped_location(low % length, settings.read_length, strand, length)


def _read_interval(three_prime: int, strand: Strand, settings: WalkSettings) -> tuple[int, int]:
    if strand is Strand.FORWARD:
        low = three_prime + settings.skip
    else:
        low = three_prime - settings.skip - settings.read_length
    return low, low + settings.read_length


def _coverage(
    primers: list[SequencingPrimer],
    strands: list[Strand],
    start: int,
    size: int,
    settings: WalkSettings,
    length: int,
    circular: bool,
    *,
    compare: bool = True,
) -> tuple[tuple[Location, ...], tuple[Location, ...]]:
    """Gaps and single-strand stretches of the region, as locations on the template; the
    latter only with ``compare``, when both strands were meant to cover all of it."""
    covered: dict[Strand, list[tuple[int, int]]] = {strand: [] for strand in strands}
    for primer in primers:
        low, high = _read_interval(primer.three_prime_end, primer.strand, settings)
        # Relative to the region's start; on a ring a read may also count one turn on
        # or back.
        low, high = low - start, high - start
        shifts = (-2 * length, -length, 0, length) if circular else (0,)
        for shift in shifts:
            covered[primer.strand].append((low + shift, high + shift))
    merged = {strand: _merge(intervals, size) for strand, intervals in covered.items()}
    union = _merge([i for intervals in merged.values() for i in intervals], size)
    gaps = _complement(union, size)
    single: list[tuple[int, int]] = []
    if compare and len(strands) == 2:
        both = _intersect(merged[Strand.FORWARD], merged[Strand.REVERSE])
        single = _intersect(union, _complement(both, size))

    def place(intervals: Iterable[tuple[int, int]]) -> tuple[Location, ...]:
        return tuple(
            wrapped_location(
                _wrap(start + low, length, circular), high - low, Strand.FORWARD, length
            )
            for low, high in intervals
        )

    return place(gaps), place(single)


def _merge(intervals: Iterable[tuple[int, int]], size: int) -> list[tuple[int, int]]:
    """Clip to [0, size) and merge overlapping or touching intervals."""
    clipped = sorted((max(low, 0), min(high, size)) for low, high in intervals)
    merged: list[tuple[int, int]] = []
    for low, high in clipped:
        if high <= low:
            continue
        if merged and low <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], high))
        else:
            merged.append((low, high))
    return merged


def _complement(merged: list[tuple[int, int]], size: int) -> list[tuple[int, int]]:
    result, position = [], 0
    for low, high in merged:
        if low > position:
            result.append((position, low))
        position = max(position, high)
    if position < size:
        result.append((position, size))
    return result


def _intersect(
    first: list[tuple[int, int]], second: list[tuple[int, int]]
) -> list[tuple[int, int]]:
    result, i, j = [], 0, 0
    while i < len(first) and j < len(second):
        low = max(first[i][0], second[j][0])
        high = min(first[i][1], second[j][1])
        if low < high:
            result.append((low, high))
        if first[i][1] < second[j][1]:
            i += 1
        else:
            j += 1
    return result
