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
"""

from __future__ import annotations

import enum
from dataclasses import dataclass

from core.analysis.primer import (
    BindingRules,
    Conditions,
    DesignSettings,
    is_degenerate,
)
from core.analysis.primer_check import MAX_PRODUCT, PairCheck, check_pair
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
