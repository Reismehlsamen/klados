"""PCR primer design checked against the whole template, for one region or many.

:func:`design_checked_pcr_primers` asks primer3 for pairs as
:func:`~core.analysis.primer.design_pcr_primers` does and then checks every pair on the
whole template (:mod:`core.analysis.primer_check`): does each primer bind only at its own
place, and does the pair make only its own product? primer3 sees just the region and its
flanks and cannot know that.

Ranking: primer3 is asked for more pairs than wanted (four times as many, at least 20,
at most :data:`~core.analysis.primer.MAX_PAIRS`). Specific pairs come first, in primer3's
order; then the others, also in primer3's order. Of these the first ``settings.pairs``
are returned. A non-specific pair is still shown, with its off-target sites and products,
because it may be the only choice (exact ends, repeats) and may still work.

:func:`design_batch` does that for several regions on the same template, each on its own;
one that fails gives its error and does not stop the others. Pairs of different regions
are not checked against each other: they are meant for separate reactions.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass, replace

from core.analysis.primer import (
    MAX_PAIRS,
    BindingRules,
    Conditions,
    DesignSettings,
    PrimerPair,
    design_pcr_primers,
)
from core.analysis.primer_check import MAX_PRODUCT, PairCheck, check_pairs
from core.model.location import Location


@dataclass(frozen=True, slots=True)
class CheckedDesign:
    """Designed pairs, best first, each with its check on the whole template
    (``checks[i]`` belongs to ``pairs[i]``), and primer3's account of what it considered."""

    pairs: tuple[PrimerPair, ...]
    checks: tuple[PairCheck, ...]
    explanation: tuple[str, ...] = ()

    @property
    def specific_count(self) -> int:
        return sum(check.is_specific for check in self.checks)


def design_checked_pcr_primers(
    template: str,
    start: int,
    end: int,
    *,
    circular: bool = False,
    exact_ends: bool = False,
    settings: DesignSettings | None = None,
    conditions: Conditions | None = None,
    rules: BindingRules | None = None,
    max_product: int = MAX_PRODUCT,
) -> CheckedDesign:
    """Primer pairs for ``template[start:end]``, checked and ranked (see the module header).

    The arguments are those of :func:`~core.analysis.primer.design_pcr_primers`; ``rules``
    say when a primer counts as binding, ``max_product`` up to which size a product counts.

    Raises:
        ValueError: as :func:`~core.analysis.primer.design_pcr_primers`.
    """
    settings = settings or DesignSettings()
    pool = min(MAX_PAIRS, max(4 * settings.pairs, 20))
    result = design_pcr_primers(
        template,
        start,
        end,
        circular=circular,
        exact_ends=exact_ends,
        settings=replace(settings, pairs=pool),
        conditions=conditions,
    )
    checks = check_pairs(
        template,
        [(pair.forward.sequence, pair.reverse.sequence) for pair in result.pairs],
        intended=[(pair.forward.location, pair.reverse.location) for pair in result.pairs],
        circular=circular,
        rules=rules,
        max_product=max_product,
    )
    ranked = sorted(
        zip(result.pairs, checks, strict=True), key=lambda entry: not entry[1].is_specific
    )[: settings.pairs]
    return CheckedDesign(
        tuple(pair for pair, _ in ranked),
        tuple(check for _, check in ranked),
        result.explanation,
    )


@dataclass(frozen=True, slots=True)
class DesignTarget:
    """A region to design a pair for: ``start`` and ``end`` on the top strand, with
    ``end < start`` for a region across the origin of a ring."""

    name: str
    start: int
    end: int


def target_for(name: str, location: Location, circular: bool) -> DesignTarget:
    """The region a location covers, as a target: across the origin if the location has
    segments on both sides of it."""
    segments = location.on_top_strand().segments
    if circular and location.is_compound and segments[-1].end <= segments[0].start:
        return DesignTarget(name, segments[0].start, segments[-1].end)
    return DesignTarget(name, location.start, location.end)


@dataclass(frozen=True, slots=True)
class BatchEntry:
    """The design for one target, or why there is none (``error``)."""

    target: DesignTarget
    design: CheckedDesign | None
    error: str = ""

    @property
    def best(self) -> tuple[PrimerPair, PairCheck] | None:
        if self.design is None or not self.design.pairs:
            return None
        return self.design.pairs[0], self.design.checks[0]


def design_batch(
    template: str,
    targets: Sequence[DesignTarget],
    *,
    circular: bool = False,
    exact_ends: bool = False,
    settings: DesignSettings | None = None,
    conditions: Conditions | None = None,
    rules: BindingRules | None = None,
    max_product: int = MAX_PRODUCT,
    progress: Callable[[int, int], bool] | None = None,
) -> list[BatchEntry]:
    """:func:`design_checked_pcr_primers` for each target, in the order given.

    ``progress(done, total)`` is called before each target; when it returns False the
    batch stops and returns what it has.
    """
    entries: list[BatchEntry] = []
    for done, target in enumerate(targets):
        if progress is not None and not progress(done, len(targets)):
            break
        try:
            design = design_checked_pcr_primers(
                template,
                target.start,
                target.end,
                circular=circular,
                exact_ends=exact_ends,
                settings=settings,
                conditions=conditions,
                rules=rules,
                max_product=max_product,
            )
        except ValueError as error:
            entries.append(BatchEntry(target, None, str(error)))
        else:
            entries.append(BatchEntry(target, design))
    return entries
