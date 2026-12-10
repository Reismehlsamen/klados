"""Does a primer bind only where it should? Binding of primers to the whole template.

primer3 sees only the piece of template it is given when it designs primers (the region and
its flanks), so it cannot know that a primer also fits somewhere else. This module looks
for that afterwards, on the whole template, with the binding-site search of
:mod:`core.analysis.primer` and its :class:`~core.analysis.primer.BindingRules` (a paired
3' end, a few mismatches towards the 5' end, both strands, across the origin of a ring).

Off-target sites
================

A primer has a *site* wherever it can be extended: a paired 3' end of at least
``rules.three_prime_matches`` bases, with the rest of the annealed part allowed some
mismatches. Of all sites of one primer, one is the intended one (:class:`SiteCheck`):

- if the caller says where the primer should bind (``intended``), the site whose 3' end
  lies there, on the same strand; if the primer does not bind there at all, there is no
  intended site, and every site is off-target;
- otherwise the strongest site, that is the one with the longest annealed part after
  subtracting the penalty of its mismatches (the score of the site search, 3 per
  mismatch).

Every other site is an off-target site, ordered strongest first. How bad one is depends on
its strength and on the annealing temperature; the Tm of its annealed part
(:meth:`BindingSite.annealed_tm`) says whether it would hold at that temperature.

Unintended products
===================

Two sites make a PCR product when one is on the top strand, the other on the bottom strand
downstream of it, and the polymerase can run from the first 3' end to the other. As for
the intended product (see :mod:`core.analysis.primer`): forward primer, template between
the two 3' ends, reverse complement of the reverse primer. Any two primers of a pair, and
a primer with itself, can make such products; a pair is only specific if it makes exactly
the intended one. Products up to ``max_product`` bases are counted (default 10 kb); on a
ring a product may run across the origin but is never longer than the ring.

Limits: only substitutions are considered, never bulges; the search is that of the binding
rules and does not model whether a polymerase would really extend a site under given
conditions. A site is a warning, not a verdict.
"""

from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections.abc import Sequence
from dataclasses import dataclass

from core.analysis.primer import (
    MAX_SITES,
    MISMATCH_PENALTY,
    BindingRules,
    BindingSite,
    BindingSiteIndex,
    find_all_binding_sites,
    wrapped_location,
)
from core.model.location import Location, Strand

# Products longer than this are not counted by default: ordinary PCR does not make them.
MAX_PRODUCT = 10_000
# At most this many unintended products are listed; the rest is only counted.
MAX_PRODUCTS = 50


def three_prime_of(location: Location) -> int:
    """Where a location's 3' end lies, as a position between bases on the top strand.

    This is how an intended site is recognised again: the 3' end is where the polymerase
    starts and what decides the product, while how far the annealed part reaches towards
    the 5' end may differ by a base or two when part of a tail happens to pair as well.
    """
    last = location.segments[-1]
    return last.start if last.strand is Strand.REVERSE else last.end


def site_strength(site: BindingSite) -> int:
    """How strongly a site binds, as the site search scores it: annealed bases minus
    :data:`~core.analysis.primer.MISMATCH_PENALTY` per mismatch."""
    return len(site.annealed) - MISMATCH_PENALTY * len(site.mismatches)


@dataclass(frozen=True, slots=True)
class SiteCheck:
    """Where one primer binds on a template, and which of the sites is the intended one.

    ``intended`` is None if the caller named a place where the primer does not bind, or if
    the primer binds nowhere. ``truncated`` says that the primer has more than the
    maximum number of sites; not all of them were looked for.
    """

    primer: str
    sites: tuple[BindingSite, ...]
    intended: BindingSite | None
    off_targets: tuple[BindingSite, ...]
    truncated: bool = False

    @property
    def is_specific(self) -> bool:
        """The primer has its intended site and no other."""
        return self.intended is not None and not self.off_targets

    @property
    def strongest_off_target(self) -> BindingSite | None:
        return self.off_targets[0] if self.off_targets else None


@dataclass(frozen=True, slots=True)
class Product:
    """A PCR product two sites would make.

    ``forward`` and ``reverse`` index the primers given to :func:`find_products`;
    ``location`` is the stretch of template between the outer ends of the annealed parts,
    ``size`` the length of the product with the tails of both primers.
    """

    forward: int
    reverse: int
    forward_site: BindingSite
    reverse_site: BindingSite
    size: int
    location: Location


def find_products(
    sites: Sequence[Sequence[BindingSite]],
    primers: Sequence[str],
    length: int,
    *,
    circular: bool = False,
    max_size: int = MAX_PRODUCT,
) -> list[Product]:
    """All products that pairs of sites make, ordered by size.

    ``sites[i]`` are the sites of ``primers[i]`` on a template of ``length`` bases. Any
    primer can be the forward or the reverse partner, and a primer can pair with itself.
    """
    if len(sites) != len(primers):
        raise ValueError("one list of sites per primer")
    forwards = sorted(
        (site.three_prime_end, index, site)
        for index, found in enumerate(sites)
        for site in found
        if site.strand is Strand.FORWARD
    )
    reverses = [
        (site.three_prime_end, index, site)
        for index, found in enumerate(sites)
        for site in found
        if site.strand is Strand.REVERSE
    ]
    if circular:  # a second turn, so that products can run across the origin
        reverses += [(position + length, index, site) for position, index, site in reverses]
    reverses.sort(key=lambda entry: entry[0])
    positions = [entry[0] for entry in reverses]

    products: list[Product] = []
    for end, forward_index, forward_site in forwards:
        # The reverse 3' end lies at or after the forward one, and (ring) less than one turn on.
        top = end + (length - 1 if circular else max_size)
        low = bisect_left(positions, end)
        high = bisect_right(positions, top)
        for position, reverse_index, reverse_site in reverses[low:high]:
            size = len(primers[forward_index]) + len(primers[reverse_index]) + position - end
            if size > max_size:
                continue
            span = len(forward_site.annealed) + position - end + len(reverse_site.annealed)
            start = (end - len(forward_site.annealed)) % length
            if span > length:
                continue
            location = wrapped_location(start, span, Strand.FORWARD, length)
            products.append(
                Product(forward_index, reverse_index, forward_site, reverse_site, size, location)
            )
    products.sort(key=lambda product: (product.size, product.forward, product.reverse))
    return products


def check_primers(
    template: str,
    primers: Sequence[str],
    *,
    intended: Sequence[Location | None] | None = None,
    circular: bool = False,
    rules: BindingRules | None = None,
    limit: int = MAX_SITES,
) -> list[SiteCheck]:
    """Look for every site of each primer on the whole template.

    ``intended[i]`` is where ``primers[i]`` should bind (the location a design gave it,
    with its strand), or None to take the strongest site; see the module header. Only the
    3' end of that location and its strand are compared (:func:`three_prime_of`).
    """
    if intended is not None and len(intended) != len(primers):
        raise ValueError("one intended location (or None) per primer")
    found = find_all_binding_sites(template, primers, circular=circular, rules=rules, limit=limit)
    checks = []
    for index, (primer, sites) in enumerate(zip(primers, found, strict=True)):
        truncated = len(sites) > limit
        sites = sites[:limit]
        place = intended[index] if intended is not None else None
        checks.append(_check(primer, sites, place, truncated))
    return checks


def _check(
    primer: str,
    sites: list[BindingSite],
    place: Location | None,
    truncated: bool,
) -> SiteCheck:
    if place is not None:
        wanted = three_prime_of(place)
        main = next(
            (
                site
                for site in sites
                if site.three_prime_end == wanted and site.strand is place.segments[-1].strand
            ),
            None,
        )
    else:
        main = max(sites, key=site_strength, default=None)
    others = sorted((site for site in sites if site is not main), key=site_strength, reverse=True)
    return SiteCheck(primer, tuple(sites), main, tuple(others), truncated)


@dataclass(frozen=True, slots=True)
class PairCheck:
    """A primer pair on its template: each primer's sites and the products they make.

    ``products`` are all of them, ``unintended`` those other than the one the intended
    sites make. ``unintended_count`` is the number found (at most
    :data:`MAX_PRODUCTS` are listed in ``unintended``).
    """

    forward: SiteCheck
    reverse: SiteCheck
    products: tuple[Product, ...]
    unintended: tuple[Product, ...]
    unintended_count: int

    @property
    def is_specific(self) -> bool:
        return self.forward.is_specific and self.reverse.is_specific and not self.unintended_count

    @property
    def has_intended_product(self) -> bool:
        return self.forward.intended is not None and self.reverse.intended is not None


def check_pair(
    template: str,
    forward: str,
    reverse: str,
    *,
    intended: tuple[Location | None, Location | None] | None = None,
    circular: bool = False,
    rules: BindingRules | None = None,
    max_product: int = MAX_PRODUCT,
    limit: int = MAX_SITES,
) -> PairCheck:
    """Sites of both primers on the template and the products they could make."""
    return _pair(
        check_primers(
            template,
            [forward, reverse],
            intended=intended,
            circular=circular,
            rules=rules,
            limit=limit,
        ),
        len(template),
        circular,
        max_product,
    )


def check_pairs(
    template: str,
    pairs: Sequence[tuple[str, str]],
    *,
    intended: Sequence[tuple[Location | None, Location | None]] | None = None,
    circular: bool = False,
    rules: BindingRules | None = None,
    max_product: int = MAX_PRODUCT,
    limit: int = MAX_SITES,
) -> list[PairCheck]:
    """:func:`check_pair` for several pairs; the template is indexed once."""
    if intended is not None and len(intended) != len(pairs):
        raise ValueError("one intended location pair per pair")
    flat = [sequence for pair in pairs for sequence in pair]
    places = None
    if intended is not None:
        places = [place for pair in intended for place in pair]
    checks = check_primers(
        template, flat, intended=places, circular=circular, rules=rules, limit=limit
    )
    return [
        _pair(checks[2 * i : 2 * i + 2], len(template), circular, max_product)
        for i in range(len(pairs))
    ]


def _pair(checks: list[SiteCheck], length: int, circular: bool, max_product: int) -> PairCheck:
    forward, reverse = checks
    products = find_products(
        [forward.sites, reverse.sites],
        [forward.primer, reverse.primer],
        length,
        circular=circular,
        max_size=max_product,
    )
    expected = (
        (forward.intended, reverse.intended)
        if forward.intended is not None and reverse.intended is not None
        else None
    )
    unintended = [
        product
        for product in products
        if expected is None
        or not (
            product.forward == 0
            and product.reverse == 1
            and product.forward_site is expected[0]
            and product.reverse_site is expected[1]
        )
    ]
    return PairCheck(
        forward,
        reverse,
        tuple(products[:MAX_PRODUCTS]),
        tuple(unintended[:MAX_PRODUCTS]),
        len(unintended),
    )


class PrimerChecker:
    """One template, indexed once, against which primer after primer is checked: for
    choosing among many candidates, as a walk along a construct does."""

    def __init__(
        self,
        template: str,
        *,
        circular: bool = False,
        rules: BindingRules | None = None,
        longest: int = 60,
        max_product: int = MAX_PRODUCT,
        limit: int = MAX_SITES,
    ) -> None:
        self._index = BindingSiteIndex(template, circular=circular, rules=rules, longest=longest)
        self._circular = circular
        self._max_product = max_product
        self._limit = limit

    def check(self, primer: str, intended: Location | None = None) -> SiteCheck:
        """The sites of one primer; ``intended`` as in :func:`check_primers` (None: the
        strongest site counts as intended)."""
        sites = self._index.sites(primer, self._limit)
        truncated = len(sites) > self._limit
        return _check(primer, sites[: self._limit], intended, truncated)

    def check_pair(
        self,
        forward: str,
        reverse: str,
        intended: tuple[Location | None, Location | None] | None = None,
    ) -> PairCheck:
        places = intended or (None, None)
        checks = [self.check(forward, places[0]), self.check(reverse, places[1])]
        return _pair(checks, self._index.length, self._circular, self._max_product)
