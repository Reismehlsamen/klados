"""Cloning primers that carry a restriction site: which enzymes fit, and the primers.

To clone a PCR product by restriction and ligation, each primer gets a tail: the
recognition site of an enzyme, and in front of it a few extra bases, because most enzymes
cut poorly at the very end of a fragment. The annealed part starts at the first base of
the insert, so the insert is amplified from its first to its last base and nothing of the
template comes along.

    5'- extra bases - recognition site - annealed part ... 3'

Which enzymes fit
=================

:func:`rate_enzymes` judges each enzyme of a selection for this job. An enzyme is
unsuitable when it

- cuts inside the insert (the insert would be cut to pieces),
- has a degenerate recognition site, which cannot be written as one sequence,
- cuts outside its recognition site (type IIS, BsaI and the like) or cuts twice: those
  belong to Golden Gate (``golden_gate.py``), not to this kind of cloning,
- does not cut the vector exactly once, if a vector is given.

A vector is any sequence the user points at; "cuts exactly once" is what makes a site in
a polylinker usable. Methylation is taken into account as everywhere else when the caller
names the methylases (``methylation=``).

The extra bases
===============

How many bases an enzyme needs next to the end of a fragment differs from enzyme to
enzyme. New England Biolabs publishes a table of it ("Cleavage Close to the End of DNA
Fragments"), and for enzymes not in that table the usual advice is six bases.
:data:`PROTECTIVE_BASES` can hold a number per enzyme; it is empty, because the table is
on a web page that refuses automated reading, and values typed in by hand need a source
and a second pair of eyes. Until it is filled every enzyme gets
:data:`DEFAULT_PROTECTIVE_BASES`, and the user can change the number for each primer.

Which bases are added is decided by :func:`protective_sequence`: the first of a few
AT-rich candidates that does not create a second site of either enzyme in the tail and
does not repeat the recognition site. AT-rich, because the extra bases should not anneal
anywhere; deterministic, so that the same design gives the same primer twice.
"""

from __future__ import annotations

from dataclasses import dataclass

from core.analysis.primer import (
    BindingRules,
    Conditions,
    DesignSettings,
    design_pcr_primers,
    is_degenerate,
)
from core.analysis.primer_check import MAX_PRODUCT, PairCheck, check_pairs
from core.analysis.restriction import Cut, EndKind, Enzyme, find_cut_sites
from core.analysis.search import find_matches
from core.cloning.primers import TailedPair, tailed_from_pair, template_part
from core.messages import Message
from core.model.alphabet import normalize_nucleotides, reverse_complement

# Used when PROTECTIVE_BASES has no number for an enzyme (see the module header).
DEFAULT_PROTECTIVE_BASES = 6
# Bases next to the end of a fragment, per enzyme name. Empty on purpose: each entry
# needs a published source, and the one table there is cannot be read automatically.
PROTECTIVE_BASES: dict[str, int] = {}
# Tried in this order for the extra bases; the first that fits is used.
CANDIDATE_FILLERS = ("TT", "AT", "TA", "AA", "CT", "AG")


def protective_bases(enzyme: Enzyme) -> int:
    """How many extra bases this enzyme gets in front of its site."""
    return PROTECTIVE_BASES.get(enzyme.name, DEFAULT_PROTECTIVE_BASES)


def _occurrences(sequence: str, site: str) -> int:
    return len(find_matches(sequence, site, both_strands=True))


def protective_sequence(enzyme: Enzyme, count: int, *, others: tuple[Enzyme, ...] = ()) -> str:
    """``count`` extra bases to put in front of the site of ``enzyme``.

    ``others`` are the enzymes whose sites must not appear in the tail either (the enzyme
    of the other primer). Falls back to the first candidate if none fits; the caller sees
    the site count in the primer's problems.
    """
    if count <= 0:
        return ""
    watched = [enzyme, *others]
    for filler in CANDIDATE_FILLERS:
        extra = (filler * (count // len(filler) + 1))[:count]
        tail = extra + enzyme.site
        if all(_occurrences(tail, watched_enzyme.site) <= 1 for watched_enzyme in watched):
            return extra
    return (CANDIDATE_FILLERS[0] * count)[:count]


@dataclass(frozen=True, slots=True)
class EnzymeSuitability:
    """What speaks for or against an enzyme for this insert (and vector).

    ``vector_cuts`` is None when no vector was given. ``reasons`` is empty exactly when
    the enzyme is suitable.
    """

    enzyme: Enzyme
    insert_cuts: int
    vector_cuts: int | None
    reasons: tuple[str, ...]

    @property
    def is_suitable(self) -> bool:
        return not self.reasons


def _cuts_within_site(enzyme: Enzyme) -> bool:
    """True if the only cut lies inside the recognition site (type IIP and friends)."""
    if len(enzyme.cuts) != 1:
        return False
    cut: Cut = enzyme.cuts[0]
    return min(cut.top, cut.bottom) >= 0 and max(cut.top, cut.bottom) <= len(enzyme.site)


def rate_enzymes(
    insert: str,
    enzymes: list[Enzyme],
    *,
    vector: str | None = None,
    vector_circular: bool = True,
    methylation: list[str] | None = None,
) -> list[EnzymeSuitability]:
    """Judge every enzyme for cloning ``insert`` (see the module header).

    Returns:
        One entry per enzyme, suitable ones first, each group by name.
    """
    insert = normalize_nucleotides(insert).replace("U", "T")
    usable = [e for e in enzymes if not is_degenerate(e.site) and _cuts_within_site(e)]
    insert_sites = find_cut_sites(insert, usable, circular=False, methylation=methylation)
    insert_counts: dict[str, int] = {}
    for site in insert_sites:
        if not site.is_blocked:
            insert_counts[site.enzyme.name] = insert_counts.get(site.enzyme.name, 0) + 1
    vector_counts: dict[str, int] = {}
    if vector is not None:
        vector_text = normalize_nucleotides(vector).replace("U", "T")
        for site in find_cut_sites(
            vector_text, usable, circular=vector_circular, methylation=methylation
        ):
            if not site.is_blocked:
                vector_counts[site.enzyme.name] = vector_counts.get(site.enzyme.name, 0) + 1

    rated = []
    for enzyme in enzymes:
        reasons = []
        if is_degenerate(enzyme.site):
            reasons.append(Message("restriction.site_not_single"))
        if len(enzyme.cuts) != 1:
            reasons.append(Message("restriction.cuts_both_sides"))
        elif not _cuts_within_site(enzyme):
            reasons.append(Message("restriction.cuts_outside_site"))
        cuts_in_insert = insert_counts.get(enzyme.name, 0)
        if cuts_in_insert:
            reasons.append(Message("restriction.cuts_insert", count=cuts_in_insert))
        vector_cuts = vector_counts.get(enzyme.name, 0) if vector is not None else None
        if vector is not None and vector_cuts != 1:
            reasons.append(Message("restriction.cuts_vector", count=vector_cuts))
        rated.append(EnzymeSuitability(enzyme, cuts_in_insert, vector_cuts, tuple(reasons)))
    rated.sort(key=lambda entry: (not entry.is_suitable, entry.enzyme.name.casefold()))
    return rated


def suitable_enzymes(rated: list[EnzymeSuitability]) -> list[Enzyme]:
    return [entry.enzyme for entry in rated if entry.is_suitable]


@dataclass(frozen=True, slots=True)
class DigestedEnd:
    """What an enzyme leaves at one end of the cut product."""

    enzyme: Enzyme
    end_kind: EndKind
    overhang: str

    @property
    def is_blunt(self) -> bool:
        return self.end_kind is EndKind.BLUNT


@dataclass(frozen=True, slots=True)
class RestrictionPrimerPair:
    """A primer pair with restriction tails, and what the cut product looks like."""

    pair: TailedPair
    forward_enzyme: Enzyme
    reverse_enzyme: Enzyme
    forward_end: DigestedEnd
    reverse_end: DigestedEnd
    check: PairCheck | None = None

    @property
    def compatible_ends(self) -> bool:
        """True if the two ends cannot ligate to each other, so the insert cannot go in
        the wrong way round.

        Two ends ligate when the same strand protrudes by the same bases, each read
        5'->3' on the protruding strand (BamHI and BglII both leave ``GATC``). A blunt
        end and an overhang do not ligate, so one blunt end still gives one orientation;
        two blunt ends give both.
        """
        forward, reverse = self.forward_end, self.reverse_end
        return (forward.end_kind, forward.overhang) != (reverse.end_kind, reverse.overhang)


def _digested_end(enzyme: Enzyme, tail: str, rest: str, extra: int) -> DigestedEnd:
    """The end the enzyme leaves in a product that begins with ``tail + rest``, where the
    recognition site starts after ``extra`` bases."""
    cut: Cut = enzyme.cuts[0]
    whole = tail + rest
    low, high = sorted((cut.top, cut.bottom))
    start, end = extra + low, extra + high
    overhang = whole[start:end] if 0 <= start <= end <= len(whole) else ""
    return DigestedEnd(enzyme, cut.end_kind, overhang)


def design_restriction_primers(
    template: str,
    start: int,
    end: int,
    forward_enzyme: Enzyme,
    reverse_enzyme: Enzyme,
    *,
    circular: bool = False,
    forward_extra: int | None = None,
    reverse_extra: int | None = None,
    settings: DesignSettings | None = None,
    conditions: Conditions | None = None,
    rules: BindingRules | None = None,
    check: bool = True,
) -> list[RestrictionPrimerPair]:
    """Primer pairs that amplify ``template[start:end]`` with restriction tails.

    The annealed parts start exactly at the ends of the region; primer3 only picks their
    length, as with ``exact_ends``, so a pair may break the rules and is returned with
    what it breaks. Pairs come with the fewest problems first. ``forward_extra`` and
    ``reverse_extra`` say how many bases go in front of the site
    (None: :func:`protective_bases`). With ``check`` each
    pair is also checked against the whole template for off-target binding.

    Raises:
        ValueError: if the region lies outside the template or primer3 cannot work with
            the input.
    """
    settings = settings or DesignSettings()
    text = normalize_nucleotides(template).replace("U", "T")
    result = design_pcr_primers(
        text,
        start,
        end,
        circular=circular,
        exact_ends=True,
        settings=settings,
        conditions=conditions,
    )
    forward_count = protective_bases(forward_enzyme) if forward_extra is None else forward_extra
    reverse_count = protective_bases(reverse_enzyme) if reverse_extra is None else reverse_extra
    forward_fill = protective_sequence(forward_enzyme, forward_count, others=(reverse_enzyme,))
    reverse_fill = protective_sequence(reverse_enzyme, reverse_count, others=(forward_enzyme,))
    forward_tail = forward_fill + forward_enzyme.site
    reverse_tail = reverse_fill + reverse_enzyme.site

    pairs = []
    for pair in result.pairs:
        region_start = pair.forward.location.segments[0].start
        product = template_part(text, region_start, pair.product_size, circular)
        tailed = tailed_from_pair(
            pair,
            forward_tail,
            reverse_tail,
            product,
            conditions=conditions,
            settings=settings,
        )
        forward_end = _digested_end(forward_enzyme, forward_tail, product, len(forward_fill))
        reverse_end = _digested_end(
            reverse_enzyme, reverse_tail, reverse_complement(product), len(reverse_fill)
        )
        pairs.append(
            RestrictionPrimerPair(tailed, forward_enzyme, reverse_enzyme, forward_end, reverse_end)
        )
    pairs.sort(key=lambda p: len(p.pair.all_problems))
    if check and pairs:
        checks = check_pairs(
            text,
            [(p.pair.forward.sequence, p.pair.reverse.sequence) for p in pairs],
            intended=[(p.pair.forward.location, p.pair.reverse.location) for p in pairs],
            circular=circular,
            rules=rules,
            max_product=MAX_PRODUCT,
        )
        pairs = [
            RestrictionPrimerPair(
                p.pair, p.forward_enzyme, p.reverse_enzyme, p.forward_end, p.reverse_end, c
            )
            for p, c in zip(pairs, checks, strict=True)
        ]
    return pairs
