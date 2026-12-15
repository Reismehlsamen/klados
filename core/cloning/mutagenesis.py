"""Mutagenesis primers in the style of exponential site-directed mutagenesis (Q5 SDM).

One pair of primers amplifies the whole plasmid, back to back: they meet where the change
is, point away from each other and do not overlap. The linear product is then
phosphorylated, ligated and the template digested (the KLD step of such kits), which
gives the circular plasmid with the change.

Every change is the same thing: the stretch ``template[start:end]`` makes way for
``replacement``.

- substitution: a stretch of the same length is replaced,
- insertion: ``start == end``, nothing is removed,
- deletion: ``replacement`` is empty,
- and any mixture of the two.

Where the new bases go
======================

The product is read from the forward primer round to the reverse primer; ligating its
ends puts the two tails next to each other, in this order::

    ... template[:start] + reverse tail (reverse complemented)
        + forward tail + template[end:] ...

So the new bases are the two tails together, and nothing else is needed: the reverse
primer carries the first ``split`` bases of the replacement (reverse complemented), the
forward primer the rest. Short changes go on the forward primer alone
(``split = 0``); from :data:`SPLIT_ABOVE` bases on they are shared evenly, because a
long tail makes a primer that anneals poorly and dimerises.

The annealed parts
==================

Each annealed part begins where the change ends and grows away from it
(:func:`~core.cloning.primers.extend_to_tm`): the forward one from ``end`` to the right,
the reverse one from ``start`` to the left, both until the Tm is as close to the optimum
as the length limits allow. They never overlap, which is what makes the method
exponential rather than linear.

Limits: the annealed part of the forward primer sits next to the change, so for a
substitution the primer's 3' side is all template; the change itself is never in the
annealed part. Whether the change is stable enough to prime is judged by the Tm of the
annealed part, as everywhere else. A deletion longer than the molecule, or a change that
leaves no room for primers, is refused.

Silent changes
==============

:func:`silent_changes` works out *which* change to make: it puts a restriction site into
a coding stretch, or takes every site of one enzyme out of it, and leaves the protein as
it is. What comes back is a list of substitutions, each ready for
:func:`design_mutagenesis_primers`; the caller picks one.

The reading frame comes from a CDS feature that contains the stretch. Every whole codon
the stretch touches may be swapped for a codon of the same residue; the first codon of a
CDS is left alone, so a start codon is never changed silently. A codon window that
reaches past the coding part, a stretch in no CDS, and a stretch in more than one CDS
are refused rather than guessed at (``silent.*`` messages).

Sites are counted on the window with ``len(site) - 1`` bases of the molecule on either
side, and only those that overlap the window count: a new site may be built out of
unchanged flanking bases, and a site that reaches out of the window still has to go, so a
removal never leaves a site standing. Every candidate is translated and counted again
before it is handed out; one that fails either test is dropped, never shown as an
approximation.

A removal takes out *every* site of the enzyme in the stretch, and the substitution
spans from the first changed base to the last. Sites far apart therefore span hundreds of
bases for a handful of changed ones, which would give a pair of primers too long to
order; such a change is dropped rather than designed, and if none is left the stretch is
refused with ``silent.too_far_apart``, which says to take the sites out one at a time
(:func:`_carried_by_a_pair`).
"""

from __future__ import annotations

import enum
from dataclasses import dataclass
from itertools import islice, product

from core.analysis.primer import (
    LONGEST_STRUCTURE_OLIGO,
    BindingRules,
    Conditions,
    DesignSettings,
    is_degenerate,
)
from core.analysis.primer_check import MAX_PRODUCT, PairCheck, check_pair
from core.analysis.restriction import Enzyme
from core.analysis.search import MATCHED_BY, find_matches
from core.analysis.translation import synonymous_codons, translate, translate_feature
from core.cloning.primers import (
    TailedPair,
    extend_to_tm,
    make_pair,
    make_primer,
    template_part,
)
from core.messages import Message
from core.model.alphabet import normalize_nucleotides, reverse_complement
from core.model.location import Strand
from core.model.record import SequenceRecord

# A replacement of more than this many bases is shared between the two primers.
SPLIT_ABOVE = 6


class ChangeKind(enum.Enum):
    SUBSTITUTION = "substitution"
    INSERTION = "insertion"
    DELETION = "deletion"
    REPLACEMENT = "replacement"


@dataclass(frozen=True, slots=True)
class MutagenesisDesign:
    """A primer pair for one change, and the sequence it is meant to give.

    ``result`` is the whole molecule after the change, so it can be compared with what
    was wanted. ``split`` says how many bases of the replacement the reverse primer
    carries.
    """

    pair: TailedPair
    kind: ChangeKind
    start: int
    end: int
    replacement: str
    split: int
    result: str
    check: PairCheck | None = None

    @property
    def is_specific(self) -> bool:
        return self.check is None or self.check.is_specific


def change_kind(removed: int, replacement: str) -> ChangeKind:
    """What to call a change that drops ``removed`` bases and puts ``replacement`` there."""
    if not replacement:
        return ChangeKind.DELETION
    if not removed:
        return ChangeKind.INSERTION
    if removed == len(replacement):
        return ChangeKind.SUBSTITUTION
    return ChangeKind.REPLACEMENT


def changed_sequence(
    template: str, start: int, end: int, replacement: str, *, circular: bool = False
) -> str:
    """The molecule after the change.

    The result starts where the template did, unless the stretch runs across the origin
    of a ring: then it starts at ``end``, because the old first base is part of what was
    replaced.

    Raises:
        ValueError: if the stretch lies outside the template.
    """
    text = normalize_nucleotides(template).replace("U", "T")
    length = len(text)
    if not (0 <= start <= length and 0 <= end <= length):
        raise ValueError(Message("mutagenesis.stretch_outside"))
    if not circular:
        if end < start:
            raise ValueError(Message("mutagenesis.stretch_reversed"))
        return text[:start] + replacement + text[end:]
    if end >= start:  # the usual case: the stretch lies inside the sequence as written
        return text[:start] + replacement + text[end:]
    # Across the origin: what stays is end..start, and the new bases follow it.
    return text[end:start] + replacement


def design_mutagenesis_primers(
    template: str,
    start: int,
    end: int,
    replacement: str = "",
    *,
    circular: bool = True,
    settings: DesignSettings | None = None,
    conditions: Conditions | None = None,
    rules: BindingRules | None = None,
    split_above: int = SPLIT_ABOVE,
    check: bool = True,
) -> MutagenesisDesign:
    """Back-to-back primers that change ``template[start:end]`` into ``replacement``.

    Raises:
        ValueError: if the stretch lies outside the template, the replacement is not DNA
            or degenerate, or no primer of the allowed lengths fits next to the change.
    """
    settings = settings or DesignSettings()
    text = normalize_nucleotides(template).replace("U", "T")
    length = len(text)
    if not length:
        raise ValueError(Message("mutagenesis.template_empty"))
    if not (0 <= start <= length and 0 <= end <= length):
        raise ValueError(Message("mutagenesis.stretch_outside"))
    if not circular and end < start:
        raise ValueError(Message("mutagenesis.stretch_reversed"))
    new_bases = normalize_nucleotides(replacement).replace("U", "T") if replacement else ""
    if new_bases and is_degenerate(new_bases):
        raise ValueError(Message("mutagenesis.not_acgt"))
    removed = (end - start) % length if circular else end - start
    if removed >= length:
        raise ValueError(Message("mutagenesis.removes_all"))
    if not removed and not new_bases:
        raise ValueError(Message("mutagenesis.no_change"))

    split = len(new_bases) // 2 if len(new_bases) > split_above else 0
    reverse_tail = reverse_complement(new_bases[:split]) if split else ""
    forward_tail = new_bases[split:]

    forward_annealed, forward_location, forward_tm = extend_to_tm(
        text,
        # Only a ring continues at 0: on a linear molecule there is nothing behind its
        # end, and extend_to_tm says so instead of designing a primer at the start.
        end % length if circular else end,
        Strand.FORWARD,
        circular=circular,
        settings=settings,
        conditions=conditions,
    )
    reverse_annealed, reverse_location, reverse_tm = extend_to_tm(
        text, start, Strand.REVERSE, circular=circular, settings=settings, conditions=conditions
    )
    forward = make_primer(
        forward_tail,
        forward_annealed,
        forward_location,
        forward_tm,
        conditions=conditions,
        settings=settings,
    )
    reverse = make_primer(
        reverse_tail,
        reverse_annealed,
        reverse_location,
        reverse_tm,
        conditions=conditions,
        settings=settings,
    )
    # The product runs from the forward primer round the molecule to the reverse primer:
    # the tails, and between them everything of the template that stays.
    kept = length - removed
    product = (
        forward_tail
        + template_part(text, end % length, kept, circular)
        + reverse_complement(reverse_tail)
    )
    result = changed_sequence(text, start, end, new_bases, circular=circular)
    pair = make_pair(forward, reverse, product, conditions=conditions, settings=settings)

    found = None
    if check:
        found = check_pair(
            text,
            forward.sequence,
            reverse.sequence,
            intended=(forward_location, reverse_location),
            circular=circular,
            rules=rules,
            max_product=max(MAX_PRODUCT, length + 1),
        )
    return MutagenesisDesign(
        pair,
        change_kind(removed, new_bases),
        start % length,
        end % length,
        new_bases,
        split,
        result,
        found,
    )


# ---------------------------------------------------------------- silent changes

#: At most this many solutions are reported, fewest base changes first.
MAX_SOLUTIONS = 20
#: How many ways of breaking the sites of a stretch are tried together.
MAX_COMBINATIONS = 2000


class SilentGoal(enum.Enum):
    """What a silent change is to achieve."""

    ADD = "add site"
    REMOVE = "remove site"


@dataclass(frozen=True, slots=True)
class SilentChange:
    """One way to reach the goal with the protein left as it is.

    ``start`` and ``end`` bound the stretch that makes way (0-based, half-open) and
    ``replacement`` holds the bases that take its place, ready for
    :func:`design_mutagenesis_primers`. ``changes`` counts the bases that differ.
    """

    start: int
    end: int
    replacement: str
    changes: int


@dataclass(frozen=True, slots=True)
class _Frame:
    """The codons of one CDS that a stretch may be changed in.

    ``start`` and ``end`` bound whole codons of the molecule. ``reverse`` says that the
    CDS reads on the bottom strand, so its codons are the reverse complement of
    ``sequence[start:end]``. ``first_codon`` marks that the window begins with the first
    codon of the CDS, which is left alone.
    """

    start: int
    end: int
    reverse: bool
    table: int
    first_codon: bool


def _coding_frame(record: SequenceRecord, start: int, end: int) -> _Frame:
    """The whole codons the stretch ``start``..``end`` of a record lies in.

    Raises:
        ValueError: if the stretch is not inside a CDS, lies in more than one, or the
            codons it touches reach past the coding part.
    """
    inside = []
    touched = False
    for feature in record.features:
        if feature.type != "CDS":
            continue
        for index, segment in enumerate(feature.location.segments):
            if segment.start < end and start < segment.end:
                touched = True
                if segment.start <= start and end <= segment.end:
                    inside.append((feature, index, segment))
    if not inside:
        if touched:
            raise ValueError(Message("silent.cds_edge"))
        raise ValueError(Message("silent.no_cds"))
    if len(inside) > 1:
        raise ValueError(Message("silent.several_cds"))
    feature, index, segment = inside[0]
    translation = translate_feature(record, feature)
    # Where the segment and the first codon begin, counted along the coding sequence.
    offset = sum(part.length for part in feature.location.segments[:index])
    first = translation.codon_start - 1
    reverse = segment.strand is Strand.REVERSE
    if reverse:
        low, high = offset + segment.end - end, offset + segment.end - start
    else:
        low, high = offset + start - segment.start, offset + end - segment.start
    if low < first:
        raise ValueError(Message("silent.cds_edge"))
    begin = first + 3 * ((low - first) // 3)
    stop = first + 3 * ((high - 1 - first) // 3) + 3
    if begin < offset or stop > offset + segment.length:
        raise ValueError(Message("silent.cds_edge"))
    if reverse:
        bounds = (segment.end - (stop - offset), segment.end - (begin - offset))
    else:
        bounds = (segment.start + begin - offset, segment.start + stop - offset)
    # The codons may be wider than the stretch, so another CDS has to be looked for again
    # here: a change that is silent for this gene need not be silent for an overlapping one.
    for other in record.features:
        if other.type != "CDS":
            continue
        for place, part in enumerate(other.location.segments):
            if (other is feature and place == index) or part.start >= bounds[1]:
                continue
            if bounds[0] < part.end:
                raise ValueError(Message("silent.several_cds"))
    return _Frame(bounds[0], bounds[1], reverse, translation.table, begin == first)


def _flank(text: str, start: int, size: int, circular: bool) -> str:
    """``size`` bases from ``start``, across the origin of a ring, clipped on a line."""
    if not size:
        return ""
    if circular:
        return template_part(text, start % len(text), size, True)
    return text[max(start, 0) : max(start + size, 0)]


def _differences(one: str, other: str) -> int:
    return sum(a != b for a, b in zip(one, other, strict=True))


def _reads_at(context: str, position: int, site: str) -> bool:
    """Whether the recognition site still reads at ``position``, on either strand."""
    stretch = context[position : position + len(site)]
    if len(stretch) < len(site):
        return False
    return any(
        all(base in MATCHED_BY[code] for base, code in zip(stretch, pattern, strict=True))
        for pattern in (site, reverse_complement(site))
    )


def _codon_options(codons: list[str], table: int, protect_first: bool) -> list[tuple[str, ...]]:
    """For each codon of the window the codons it may become, itself included."""
    groups = synonymous_codons(table)
    return [
        (codon,) if (index == 0 and protect_first) else groups.get(codon, (codon,))
        for index, codon in enumerate(codons)
    ]


def _plans_for_site(
    window: str, left: str, right: str, site: str, options: list[tuple[str, ...]]
) -> list[dict[int, str]]:
    """Ways to put a site of the enzyme into the window: the cheapest one per place."""
    context = left + window + right
    plans = []
    for pattern in dict.fromkeys((site, reverse_complement(site))):
        # Every place where the site would overlap the window and still fit the context.
        for at in range(1 - len(pattern), len(window)):
            if len(left) + at < 0 or len(left) + at + len(pattern) > len(context):
                continue
            plan = _fit(pattern, at, window, context, len(left), options)
            if plan:
                plans.append(plan)
    return plans


def _fit(
    pattern: str,
    at: int,
    window: str,
    context: str,
    left: int,
    options: list[tuple[str, ...]],
) -> dict[int, str] | None:
    """The cheapest codons that make ``pattern`` read at ``at`` in the window.

    ``None`` if a base outside the window does not match already, or a codon has no
    synonym that fits.
    """
    wanted: dict[int, dict[int, str]] = {}
    for index, code in enumerate(pattern):
        position = at + index
        if 0 <= position < len(window):
            wanted.setdefault(position // 3, {})[position % 3] = code
        elif context[left + position] not in MATCHED_BY[code]:
            return None
    plan: dict[int, str] = {}
    for codon, constraints in wanted.items():
        original = window[3 * codon : 3 * codon + 3]
        fits = [
            option
            for option in options[codon]
            if all(option[place] in MATCHED_BY[code] for place, code in constraints.items())
        ]
        if not fits:
            return None
        best = min(fits, key=lambda option: _differences(option, original))
        if best != original:
            plan[codon] = best
    return plan


def _plans_against_site(
    window: str, left: str, right: str, site: str, options: list[tuple[str, ...]]
) -> list[dict[int, str]]:
    """Ways to break every site of the enzyme that overlaps the window.

    One codon is changed per site; the combinations of those changes are tried cheapest
    first, and a combination that wants one codon changed in two ways is dropped.
    """
    context = left + window + right
    low, high = len(left), len(left) + len(window)
    breaks: list[list[tuple[int, int, str]]] = []
    for match in find_matches(context, site):
        span = match.location.segments[0]
        if span.start >= high or low >= span.end:
            continue
        ways: list[tuple[int, int, str]] = []
        first = max(span.start - low, 0) // 3
        last = (min(span.end, high) - low - 1) // 3
        for codon in range(first, last + 1):
            original = window[3 * codon : 3 * codon + 3]
            for option in options[codon]:
                if option == original:
                    continue
                changed = window[: 3 * codon] + option + window[3 * codon + 3 :]
                if not _reads_at(left + changed + right, span.start, site):
                    ways.append((_differences(option, original), codon, option))
        if not ways:
            return []
        ways.sort()
        breaks.append(ways)
    plans = []
    for combination in islice(product(*breaks), MAX_COMBINATIONS):
        plan = {codon: option for _, codon, option in combination}
        if any(plan[codon] != option for _, codon, option in combination):
            continue
        plans.append(plan)
    return plans


def _trimmed(offset: int, old: str, new: str) -> SilentChange | None:
    """The change as the shortest stretch that differs; ``None`` if nothing differs."""
    head = 0
    while head < len(old) and old[head] == new[head]:
        head += 1
    if head == len(old):
        return None
    tail = 0
    while old[len(old) - 1 - tail] == new[len(new) - 1 - tail]:
        tail += 1
    kept = len(old) - head - tail
    return SilentChange(
        offset + head,
        offset + head + kept,
        new[head : head + kept],
        _differences(old[head : head + kept], new[head : head + kept]),
    )


def _carried_by_a_pair(span: int, settings: DesignSettings) -> bool:
    """Whether a pair of primers can carry a change of ``span`` bases.

    The change becomes the two tails, the longer one holding all of it below
    :data:`SPLIT_ABOVE` bases and half of it above. On top of that tail comes an annealed
    part of up to ``settings.max_length`` bases, so this is the longest primer the change
    can give; beyond :data:`~core.analysis.primer.LONGEST_STRUCTURE_OLIGO` it is no
    primer to order, and its hairpins and dimers go unchecked.
    """
    tail = span if span <= SPLIT_ABOVE else span - span // 2
    return tail + settings.max_length <= LONGEST_STRUCTURE_OLIGO


def silent_changes(
    record: SequenceRecord,
    start: int,
    end: int,
    enzyme: Enzyme,
    goal: SilentGoal,
    *,
    settings: DesignSettings | None = None,
    limit: int = MAX_SOLUTIONS,
) -> list[SilentChange]:
    """Ways to add or remove a site of ``enzyme`` in ``start``..``end`` silently.

    The stretch is 0-based and half-open. Each way is a substitution that leaves the
    protein of the CDS as it is, fewest base changes first. Only changes that
    :func:`design_mutagenesis_primers` can turn into a pair of primers under ``settings``
    come back.

    Raises:
        ValueError: if the stretch has no reading frame, the enzyme already cuts there
            (or does not cut there at all), no silent change reaches the goal, or every
            change spans more than a pair of primers can carry.
    """
    settings = settings or DesignSettings()
    if end <= start:
        raise ValueError(Message("mutagenesis.no_change"))
    frame = _coding_frame(record, start, end)
    text = record.sequence.replace("U", "T")
    site = normalize_nucleotides(enzyme.site).replace("U", "T")
    reach = len(site) - 1
    window = text[frame.start : frame.end]
    before = _flank(text, frame.start - reach, reach, record.is_circular)
    after = _flank(text, frame.end, reach, record.is_circular)
    if frame.reverse:
        window = reverse_complement(window)
        left, right = reverse_complement(after), reverse_complement(before)
    else:
        left, right = before, after

    def found(bases: str) -> int:
        """How many sites of the enzyme overlap the window when it reads ``bases``."""
        context = left + bases + right
        low, high = len(left), len(left) + len(bases)
        spans = (match.location.segments[0] for match in find_matches(context, site))
        return sum(1 for span in spans if span.start < high and low < span.end)

    adding = goal is SilentGoal.ADD
    present = found(window)
    if adding and present:
        raise ValueError(Message("silent.already_there", enzyme=enzyme.name))
    if not adding and not present:
        raise ValueError(Message("silent.not_there", enzyme=enzyme.name))

    codons = [window[place : place + 3] for place in range(0, len(window), 3)]
    options = _codon_options(codons, frame.table, frame.first_codon)
    plans = (
        _plans_for_site(window, left, right, site, options)
        if adding
        else _plans_against_site(window, left, right, site, options)
    )

    protein = translate(window, frame.table)
    changes: list[SilentChange] = []
    seen: set[tuple[int, int, str]] = set()
    for plan in plans:
        candidate = window
        for codon, option in plan.items():
            candidate = candidate[: 3 * codon] + option + candidate[3 * codon + 3 :]
        if translate(candidate, frame.table) != protein:
            continue  # cannot happen with synonymous codons, and is never handed out
        if (found(candidate) > 0) is not adding:
            continue
        bases = reverse_complement(candidate) if frame.reverse else candidate
        change = _trimmed(frame.start, text[frame.start : frame.end], bases)
        if change is None or (change.start, change.end, change.replacement) in seen:
            continue
        seen.add((change.start, change.end, change.replacement))
        changes.append(change)
    if not changes:
        if adding:
            raise ValueError(Message("silent.cannot_add", enzyme=enzyme.name))
        raise ValueError(Message("silent.cannot_remove", enzyme=enzyme.name))
    changes.sort(key=lambda change: (change.changes, change.start))
    carried = [
        change for change in changes if _carried_by_a_pair(change.end - change.start, settings)
    ]
    if not carried:
        raise ValueError(Message("silent.too_far_apart", enzyme=enzyme.name))
    return carried[:limit]
