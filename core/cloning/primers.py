"""Primers with a 5' tail: what cloning and mutagenesis primers have in common.

A cloning primer is two pieces. The 3' part anneals to the template and decides whether
the primer works in the first cycles; the 5' tail hangs over and carries what the method
needs — a restriction site with its extra bases, an overlap with a vector, a changed
base. The tail is copied into the product, so from the second cycle on the whole primer
is in the amplicon.

What follows from that, and holds for every method in this package:

- The Tm shown is that of the annealed part, under the conditions of the polymerase
  profile. It is the one that matters while the tail still hangs over, and it is the one
  an annealing temperature is derived from (:mod:`core.analysis.polymerase`).
- Hairpins and dimers are computed for the whole primer, tail included: a long tail is
  exactly what makes primers fold or pair with each other.
- Where a primer binds is searched for with the whole primer as well
  (:mod:`core.analysis.primer_check`), because the search treats a part that does not
  pair as tail anyway.

Choosing the annealed part
==========================

Two ways, by what the method fixes:

- The 5' end of the annealed part is fixed (at the first base of an insert, at the base
  after a mutation): :func:`extend_to_tm` lengthens the primer from there until its Tm
  is as close to ``opt_tm`` as it gets, within the length limits, preferring a G or C as
  the last base. This is the only choice for a primer whose other end nothing constrains.
- The region is fixed at both ends (an insert from its first to its last base): the
  design of :func:`~core.analysis.primer.design_pcr_primers` with ``exact_ends`` does
  it, and primer3 picks the length with all its criteria.

Positions
=========

A 5' end is a position *between* bases on the top strand, as
:attr:`~core.analysis.primer.BindingSite.three_prime_end` is: a forward primer with its
5' end at ``p`` covers ``[p, p + n)``, a reverse primer with its 5' end at ``p`` covers
``[p - n, p)`` and reads the reverse complement of it. On a circular template the part
may run across the origin.
"""

from __future__ import annotations

from dataclasses import dataclass

from core.analysis.primer import (
    LONGEST_STRUCTURE_OLIGO,
    Conditions,
    DesignedPrimer,
    DesignSettings,
    PrimerPair,
    Structure,
    StructureKind,
    analyze_primer,
    is_degenerate,
    melting_temperature,
    pair_structures,
    wrapped_location,
)
from core.messages import Message
from core.model.alphabet import normalize_nucleotides, reverse_complement
from core.model.location import Location, Strand

# The name of a stable structure in a problem ("stable hairpin (52 °C)").
_KINDS = {
    StructureKind.HAIRPIN: Message("structure.hairpin"),
    StructureKind.SELF_DIMER: Message("structure.self_dimer"),
    StructureKind.SELF_DIMER_3_PRIME: Message("structure.self_dimer_3_prime"),
    StructureKind.HETERODIMER: Message("structure.heterodimer"),
    StructureKind.HETERODIMER_3_PRIME: Message("structure.heterodimer_3_prime"),
}


@dataclass(frozen=True, slots=True)
class TailedPrimer:
    """A primer of a cloning method: a 5' tail and the part that anneals.

    ``location`` is where the annealed part lies on the template, on the strand the
    primer reads along. ``tm`` is the Tm of the annealed part, ``structures`` the
    hairpin and self-dimers of the whole primer. ``problems`` names rules the primer
    breaks, in plain words.
    """

    tail: str
    annealed: str
    location: Location
    tm: float
    structures: tuple[Structure, ...] = ()
    problems: tuple[str, ...] = ()

    @property
    def sequence(self) -> str:
        """The whole primer, 5'->3'."""
        return self.tail + self.annealed

    @property
    def strand(self) -> Strand:
        return self.location.segments[0].strand

    @property
    def concerns(self) -> tuple[Structure, ...]:
        return tuple(s for s in self.structures if s.is_concern)


@dataclass(frozen=True, slots=True)
class TailedPair:
    """Two primers of a cloning method and what they make.

    ``product`` is the sequence of the product the pair gives on the template it was
    designed for, tails included. ``pair_structures`` are the dimers of the two whole
    primers.
    """

    forward: TailedPrimer
    reverse: TailedPrimer
    product: str
    pair_structures: tuple[Structure, ...] = ()
    problems: tuple[str, ...] = ()

    @property
    def concerns(self) -> tuple[Structure, ...]:
        return tuple(s for s in self.pair_structures if s.is_concern)

    @property
    def all_problems(self) -> tuple[str, ...]:
        """The problems of the pair and of both primers, without repeats."""
        found = [*self.problems, *self.forward.problems, *self.reverse.problems]
        return tuple(dict.fromkeys(found))


def template_part(template: str, start: int, size: int, circular: bool) -> str:
    """``size`` bases of the top strand from ``start``, across the origin if need be."""
    length = len(template)
    if size <= 0:
        return ""
    if not circular:
        if start < 0 or start + size > length:
            raise ValueError(Message("cloning.part_outside"))
        return template[start : start + size]
    if size > length:
        raise ValueError(Message("cloning.part_too_long"))
    start %= length
    doubled = template + template
    return doubled[start : start + size]


def primer_from(
    template: str, five_prime: int, length: int, strand: Strand, circular: bool
) -> tuple[str, Location]:
    """The ``length`` bases a primer with this 5' end reads, and where they lie.

    Raises:
        ValueError: if the primer would run off a linear template.
    """
    size = len(template)
    strand = Strand(strand)
    start = five_prime if strand is Strand.FORWARD else five_prime - length
    if not circular and (start < 0 or start + length > size):
        raise ValueError(Message("cloning.primer_off_end"))
    top = template_part(template, start, length, circular)
    sequence = top if strand is Strand.FORWARD else reverse_complement(top)
    location = wrapped_location(start % size if circular else start, length, strand, size)
    return sequence, location


def extend_to_tm(
    template: str,
    five_prime: int,
    strand: Strand,
    *,
    circular: bool = False,
    settings: DesignSettings | None = None,
    conditions: Conditions | None = None,
) -> tuple[str, Location, float]:
    """The annealed part from a fixed 5' end: sequence, location and Tm.

    Of the lengths between ``settings.min_length`` and ``settings.max_length`` that fit
    on the template, the one whose Tm is closest to ``settings.opt_tm`` wins; among
    lengths within 0.5 °C of each other one ending in G or C wins (a "GC clamp", which
    holds the 3' end down). If no length reaches ``settings.min_tm`` the longest one is
    returned; the caller sees that from the Tm.

    Raises:
        ValueError: if not even the shortest primer fits on the template, or the
            template is degenerate there.
    """
    settings = settings or DesignSettings()
    text = normalize_nucleotides(template).replace("U", "T")
    best: tuple[float, bool, int] | None = None
    best_length = 0
    for length in range(settings.min_length, settings.max_length + 1):
        try:
            sequence, _ = primer_from(text, five_prime, length, strand, circular)
        except ValueError:
            break
        if is_degenerate(sequence):
            continue
        tm = melting_temperature(sequence, conditions)
        clamp = sequence[-1] in "GC"
        # Closest to the optimum; a GC clamp decides between near-equal lengths.
        key = (round(abs(tm - settings.opt_tm) * 2) / 2, not clamp, length)
        if best is None or key < best:
            best, best_length = key, length
    if not best_length:
        raise ValueError(Message("cloning.no_primer_fits"))
    sequence, location = primer_from(text, five_prime, best_length, strand, circular)
    return sequence, location, melting_temperature(sequence, conditions)


def make_primer(
    tail: str,
    annealed: str,
    location: Location,
    tm: float,
    *,
    conditions: Conditions | None = None,
    settings: DesignSettings | None = None,
    problems: tuple[str, ...] = (),
    check_tm: bool = True,
) -> TailedPrimer:
    """A :class:`TailedPrimer` with the structures of the whole primer and the problems
    that follow from the settings (Tm outside the limits, a stable structure).

    ``check_tm=False`` leaves the Tm limits to the caller, for a primer primer3 picked:
    it has judged the Tm itself and says so in its own words.
    """
    settings = settings or DesignSettings()
    whole = tail + annealed
    report = analyze_primer(whole, conditions)
    found = list(problems)
    if not check_tm:
        pass
    elif tm < settings.min_tm:
        found.append(Message("cloning.tm_below", tm=settings.min_tm))
    elif tm > settings.max_tm:
        found.append(Message("cloning.tm_above", tm=settings.max_tm))
    if not report.structures and len(whole) > LONGEST_STRUCTURE_OLIGO:
        found.append(Message("cloning.structures_not_computed", longest=LONGEST_STRUCTURE_OLIGO))
    for structure in report.structures:
        if structure.is_concern:
            found.append(
                Message("cloning.stable_structure", kind=_KINDS[structure.kind], tm=structure.tm)
            )
    return TailedPrimer(
        tail=tail,
        annealed=annealed,
        location=location,
        tm=tm,
        structures=report.structures,
        problems=tuple(dict.fromkeys(found)),
    )


def make_pair(
    forward: TailedPrimer,
    reverse: TailedPrimer,
    product: str,
    *,
    conditions: Conditions | None = None,
    settings: DesignSettings | None = None,
    problems: tuple[str, ...] = (),
) -> TailedPair:
    """A :class:`TailedPair` with the dimers of the two whole primers and the problems
    of the pair (the two Tm values too far apart, a stable dimer)."""
    settings = settings or DesignSettings()
    structures = pair_structures(forward.sequence, reverse.sequence, conditions)
    found = list(problems)
    difference = abs(forward.tm - reverse.tm)
    if difference > settings.max_tm_difference:
        found.append(Message("cloning.tm_difference", difference=difference))
    for structure in structures:
        if structure.is_concern:
            found.append(
                Message("cloning.stable_structure", kind=_KINDS[structure.kind], tm=structure.tm)
            )
    return TailedPair(forward, reverse, product, structures, tuple(dict.fromkeys(found)))


def tailed_from_designed(
    primer: DesignedPrimer, tail: str, conditions: Conditions | None = None
) -> TailedPrimer:
    """A primer primer3 designed, with a tail put in front of it."""
    return make_primer(
        tail,
        primer.sequence,
        primer.location,
        primer.tm,
        conditions=conditions,
        problems=tuple(primer.problems),
        check_tm=False,
    )


def tailed_from_pair(
    pair: PrimerPair,
    forward_tail: str,
    reverse_tail: str,
    product: str,
    *,
    conditions: Conditions | None = None,
    settings: DesignSettings | None = None,
    problems: tuple[str, ...] = (),
) -> TailedPair:
    """A pair primer3 designed, with a tail on each primer.

    ``product`` is what the pair gives without the tails, that is the stretch of template
    from the 5' end of one primer to the 5' end of the other (the sequence of
    :attr:`~core.analysis.primer.PrimerPair.product`); the tails are added to it here.
    """
    forward = tailed_from_designed(pair.forward, forward_tail, conditions)
    reverse = tailed_from_designed(pair.reverse, reverse_tail, conditions)
    whole = forward_tail + product + reverse_complement(reverse_tail)
    return make_pair(
        forward, reverse, whole, conditions=conditions, settings=settings, problems=problems
    )
