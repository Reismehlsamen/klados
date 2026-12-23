"""Golden Gate: type IIS enzymes, fusion sites, and the ring the parts make.

A type IIS enzyme cuts beside its recognition site, not inside it. Put the site in the
tail of a primer, aimed outwards, and the cut falls in bases the tail itself brought
along: the enzyme leaves an overhang the designer chose, and the site is cut off with the
tail. Every part is cut and ligated in the same tube, and the product carries no site of
the enzyme any more, so it is not cut again.

Everything here is derived from :attr:`~core.analysis.restriction.Enzyme.cuts`, never
written down per enzyme: with the site ``n`` bases long and the single cut at
``(top, bottom)``, the enzyme cuts ``top - n`` bases past the site and leaves an overhang
of ``bottom - top`` bases. BsaI ``GGTCTC(1/5)`` cuts one base past the site and leaves 4;
BbsI ``GAAGAC(2/6)`` two bases past and 4; SapI ``GCTCTTC(1/4)`` one base past and **3**,
so the rules of thumb about four-base overhangs do not hold for it.

The tail
========

::

    5'- filler - recognition site - spacer - overhang - annealed part ...3'

The filler is there because an enzyme cuts poorly at the very end of a fragment
(:func:`~core.cloning.restriction_cloning.protective_bases`, six bases as NEB's Golden
Gate protocol E1601 advises); the spacer is as long as the enzyme's distance; the
overhang is the fusion site. Filler and spacer are picked so that the tail holds the
recognition site exactly once (:func:`golden_gate_tail`). As everywhere in this package
the Tm is that of the annealed part and the structures are those of the whole primer.

An overhang is always written as the **top strand of the product** reads it, in the order
the parts will have. A reverse primer therefore carries the reverse complement of the
fusion site it makes, which :func:`design_golden_gate_primers` takes care of.

Which overhangs may be used together
====================================

A fusion site must pair with its partner and with nothing else:

- not palindromic, or the end ligates to another copy of itself;
- no two the same, and none the reverse complement of another, including the vector's
  (NEB E1601/E1602);
- no two closer than two substitutions. Ends that agree in three of four bases ligate
  wrongly (Engler et al. 2009, PLoS ONE 4:e5553), so a Hamming distance of 1 is refused,
  reverse complements counted in.

``TNA`` and ``TNNA`` ligate very badly (Potapov et al. 2018, NAR 46:e79); that is a
warning, not a refusal. There is no fidelity matrix here and none is shipped: the
published four-base data are under a publisher's rights and the three-base data under
CC BY-NC or AGPL-3.0. Only the rules above are used; nothing is invented.

Internal sites
==============

A site of the enzyme inside a part is the commonest reason an assembly fails: the part is
cut to pieces. :func:`count_sites` counts them on both strands and reports the sites that
Dam or Dcm methylation blocks separately — BsaI is blocked by overlapping Dcm
methylation, which is why a destination vector should not carry ``CC(A/T)`` directly in
front of ``GGTCTC`` (NEB E1601). The way out is another type IIS enzyme or silent
mutagenesis of the site; neither is done here. The finished ring is checked as well: a
remaining site is a design mistake, because the product must be inert to further
digestion.

Order and amounts
=================

The overhangs fix the order, so :func:`plan_golden_gate` follows the chain of fusion
sites instead of searching arrangements, and hands the ordered parts to
:func:`~core.cloning.construct.join_in_order`. Each part is taken in the orientation in
which it fits; the first part given (the vector) keeps its own.

The amounts are those of NEB E1601: :data:`DEFAULT_PMOL` of every fragment, which is a
1:1 molar ratio of insert to vector, in :data:`REACTION_VOLUME_UL` of reaction, computed
with the pmol formula of :mod:`core.cloning.ligation`. The temperature programme is a
note, not a calculation.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass, replace

from core.analysis.digest import digest
from core.analysis.primer import (
    BindingRules,
    Conditions,
    DesignSettings,
    design_pcr_primers,
    is_degenerate,
)
from core.analysis.primer_check import MAX_PRODUCT, PairCheck, check_pairs
from core.analysis.restriction import CutSite, EndKind, Enzyme, find_cut_sites
from core.analysis.search import find_matches
from core.cloning.construct import (
    AssemblyError,
    End,
    Part,
    Product,
    join_in_order,
    parts_from_digest,
)
from core.cloning.ligation import BP_MASS
from core.cloning.primers import TailedPair, tailed_from_pair, template_part
from core.cloning.restriction_cloning import (
    CANDIDATE_FILLERS,
    protective_bases,
    protective_sequence,
)
from core.messages import Message
from core.model import SequenceRecord
from core.model.alphabet import normalize_nucleotides, reverse_complement

# NEB E1601: 0.05 pmol of each fragment in a 20 µl reaction (insert:vector 1:1).
DEFAULT_PMOL = 0.05
REACTION_VOLUME_UL = 20.0

PROTOCOL_NOTE = Message("golden_gate.protocol")
# Potapov et al. 2018 (NAR 46:e79): these overhangs ligate very badly.
_BAD_SHAPES = ("TNA", "TNNA")


# --- the enzyme -------------------------------------------------------------------------


@dataclass(frozen=True, slots=True)
class TypeIIS:
    """What a type IIS enzyme does, derived from its cut.

    ``distance`` is the number of bases between the recognition site and the cut of the
    top strand, ``overhang`` the number of bases that protrude.
    """

    enzyme: Enzyme
    distance: int
    overhang: int

    @property
    def site(self) -> str:
        return self.enzyme.site


def type_iis(enzyme: Enzyme) -> TypeIIS:
    """What ``enzyme`` leaves, for Golden Gate.

    Raises:
        ValueError: if the enzyme cannot be used for Golden Gate: a degenerate site, two
            cuts, a cut inside or in front of its site, or no 5' overhang.
    """
    if is_degenerate(enzyme.site):
        raise ValueError(f"{enzyme.name}: the recognition site is not a single sequence")
    if len(enzyme.cuts) != 1:
        raise ValueError(f"{enzyme.name}: the enzyme cuts on both sides of its site")
    cut = enzyme.cuts[0]
    distance = cut.top - len(enzyme.site)
    if distance < 0:
        raise ValueError(f"{enzyme.name}: the enzyme does not cut beside its site")
    if cut.end_kind is not EndKind.FIVE_PRIME:
        raise ValueError(
            f"{enzyme.name}: Golden Gate needs a 5' overhang, this cut leaves {cut.end_kind.value}"
        )
    return TypeIIS(enzyme, distance, cut.overhang)


# --- sites in a sequence ----------------------------------------------------------------


@dataclass(frozen=True, slots=True)
class SiteCount:
    """The sites of one enzyme in one piece of DNA, the blocked ones apart.

    ``name`` is what the piece is called, for messages.
    """

    name: str
    cuts: tuple[CutSite, ...] = ()
    blocked: tuple[CutSite, ...] = ()

    @property
    def is_clean(self) -> bool:
        return not self.cuts

    @property
    def uncertain(self) -> tuple[CutSite, ...]:
        """Sites that are cut although methylation may stop the enzyme (REBASE calls the
        effect variable, impaired or untested). BsaI and Dcm is such a pair, which is why
        a destination vector should not carry ``CC(A/T)`` in front of ``GGTCTC``."""
        return tuple(site for site in self.cuts if site.methylation.is_uncertain)


def count_sites(
    sequence: str,
    enzyme: Enzyme,
    *,
    name: str = "",
    circular: bool = False,
    methylation: Iterable[str] | None = None,
) -> SiteCount:
    """The sites of ``enzyme`` in ``sequence``, both strands, blocked ones apart.

    With ``methylation`` (``{"Dam", "Dcm"}``, or an empty set for DNA that carries none)
    a site that methylation keeps the enzyme from cutting is listed in ``blocked``
    instead of ``cuts``; without it every site counts as a cut.
    """
    found = find_cut_sites(
        normalize_nucleotides(sequence).replace("U", "T"),
        [enzyme],
        circular=circular,
        methylation=methylation,
    )
    return SiteCount(
        name,
        tuple(site for site in found if not site.is_blocked),
        tuple(site for site in found if site.is_blocked),
    )


# --- overhangs --------------------------------------------------------------------------


def _shape(overhang: str, shape: str) -> bool:
    return len(overhang) == len(shape) and all(
        want == "N" or want == base for want, base in zip(shape, overhang, strict=True)
    )


def check_overhangs(overhangs: Sequence[str]) -> tuple[tuple[str, ...], tuple[str, ...]]:
    """Judge a whole set of fusion sites; give the problems and the warnings.

    Every overhang the reaction will see belongs in ``overhangs``, the vector's included:
    the rules are about the set, not about one overhang (see the module header).
    """
    sites = [normalize_nucleotides(site).replace("U", "T") for site in overhangs]
    problems: list[str] = []
    warnings: list[str] = []
    for position, site in enumerate(sites):
        if not site:
            problems.append(Message("golden_gate.overhang_empty"))
            continue
        if is_degenerate(site):
            problems.append(Message("golden_gate.overhang_degenerate", site=site))
        if any(_shape(site, shape) for shape in _BAD_SHAPES):
            warnings.append(Message("golden_gate.overhang_bad_shape", site=site))
        for other_position in range(position, len(sites)):
            other = sites[other_position]
            mirror = reverse_complement(other)
            if other_position == position:  # an overhang against its own reverse complement
                if site == mirror:
                    problems.append(Message("golden_gate.overhang_palindrome", site=site))
                elif _distance(site, mirror) <= 1:
                    problems.append(Message("golden_gate.overhang_near_palindrome", site=site))
                continue
            if _distance(site, other) <= 1:
                problems.append(
                    Message("golden_gate.overhang_same", site=site, other=other)
                    if site == other
                    else Message("golden_gate.overhang_one_apart", site=site, other=other)
                )
            if _distance(site, mirror) <= 1:
                problems.append(
                    Message("golden_gate.overhang_mirror", site=site, other=other)
                    if site == mirror
                    else Message("golden_gate.overhang_near_mirror", site=site, other=other)
                )
    return tuple(dict.fromkeys(problems)), tuple(dict.fromkeys(warnings))


def _distance(a: str, b: str) -> int:
    """How many bases differ, or more than either length if the lengths differ."""
    if len(a) != len(b):
        return max(len(a), len(b)) + 1
    return sum(one != two for one, two in zip(a, b, strict=True))


# --- tails and primers ------------------------------------------------------------------


def _occurrences(sequence: str, site: str) -> int:
    return len(find_matches(sequence, site, both_strands=True))


def golden_gate_tail(
    enzyme: Enzyme, overhang: str, *, extra: int | None = None, others: tuple[Enzyme, ...] = ()
) -> str:
    """The 5' tail of a Golden Gate primer: filler, site, spacer, overhang.

    ``overhang`` is the fusion site this end of the primer makes, read on the strand the
    primer reads along. ``extra`` is the number of filler bases (None:
    :func:`~core.cloning.restriction_cloning.protective_bases`), ``others`` are enzymes
    whose site must not appear in the tail either.

    Raises:
        ValueError: if the overhang does not have the length this enzyme leaves, or is
            not a single sequence.
    """
    shape = type_iis(enzyme)
    overhang = normalize_nucleotides(overhang).replace("U", "T")
    if len(overhang) != shape.overhang:
        raise ValueError(
            f"{enzyme.name} leaves {shape.overhang} bases, the overhang {overhang!r} has "
            f"{len(overhang)}"
        )
    if is_degenerate(overhang):
        raise ValueError(f"{overhang}: an overhang must be a single sequence")
    count = protective_bases(enzyme) if extra is None else extra
    filler = protective_sequence(enzyme, count, others=others)
    watched = (enzyme, *others)
    for candidate in CANDIDATE_FILLERS:
        spacer = (candidate * (shape.distance // len(candidate) + 1))[: shape.distance]
        tail = filler + enzyme.site + spacer + overhang
        if all(_occurrences(tail, watched_enzyme.site) <= 1 for watched_enzyme in watched):
            return tail
    # No spacer avoids a second site; the caller sees it in the problems of the plan.
    spacer = (CANDIDATE_FILLERS[0] * (shape.distance + 1))[: shape.distance]
    return filler + enzyme.site + spacer + overhang


@dataclass(frozen=True, slots=True)
class GoldenGatePrimerPair:
    """A primer pair with type IIS tails, and the part its product is cut into."""

    pair: TailedPair
    enzyme: Enzyme
    left_overhang: str
    right_overhang: str
    check: PairCheck | None = None

    def part(self, name: str = "insert") -> Part:
        """The part the cut PCR product is: the insert between its two fusion sites.

        The cut falls at the start of each overhang on the top strand and at the start of
        the annealed part on the other, so the span is overhang, insert, overhang, with a
        5' phosphate at both ends as any cut leaves.
        """
        size = len(self.left_overhang)
        whole = self.pair.product
        end = End(EndKind.FIVE_PRIME, size, True)
        start = len(self.pair.forward.tail) - size
        stop = len(whole) - len(self.pair.reverse.tail) + size
        return Part(name, whole[start:stop], end, end)


def design_golden_gate_primers(
    template: str,
    start: int,
    end: int,
    enzyme: Enzyme,
    left_overhang: str,
    right_overhang: str,
    *,
    circular: bool = False,
    forward_extra: int | None = None,
    reverse_extra: int | None = None,
    settings: DesignSettings | None = None,
    conditions: Conditions | None = None,
    rules: BindingRules | None = None,
    check: bool = True,
) -> list[GoldenGatePrimerPair]:
    """Primer pairs that amplify ``template[start:end]`` with Golden Gate tails.

    Both overhangs are written as the top strand of the product reads them, so
    ``left_overhang`` comes in front of the insert and ``right_overhang`` behind it; the
    reverse primer gets the reverse complement of the latter. The annealed parts start
    exactly at the ends of the region (``exact_ends``), so the fusion sites are the only
    bases added. Pairs come with the fewest problems first; with ``check`` each pair is
    also checked against the whole template for off-target binding.

    Raises:
        ValueError: if the enzyme does not fit Golden Gate, an overhang has the wrong
            length, or the region lies outside the template.
    """
    settings = settings or DesignSettings()
    text = normalize_nucleotides(template).replace("U", "T")
    forward_tail = golden_gate_tail(enzyme, left_overhang, extra=forward_extra)
    reverse_tail = golden_gate_tail(enzyme, reverse_complement(right_overhang), extra=reverse_extra)
    result = design_pcr_primers(
        text,
        start,
        end,
        circular=circular,
        exact_ends=True,
        settings=settings,
        conditions=conditions,
    )
    pairs = []
    for pair in result.pairs:
        region_start = pair.forward.location.segments[0].start
        product = template_part(text, region_start, pair.product_size, circular)
        tailed = tailed_from_pair(
            pair, forward_tail, reverse_tail, product, conditions=conditions, settings=settings
        )
        pairs.append(GoldenGatePrimerPair(tailed, enzyme, left_overhang, right_overhang))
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
            GoldenGatePrimerPair(p.pair, p.enzyme, p.left_overhang, p.right_overhang, c)
            for p, c in zip(pairs, checks, strict=True)
        ]
    return pairs


# --- the destination vector -------------------------------------------------------------


def golden_gate_vector(
    record: SequenceRecord, enzyme: Enzyme, *, methylation: Iterable[str] | None = None
) -> Part:
    """The destination vector as a part: what stays of the ring when ``enzyme`` cuts it.

    The sites of a destination vector sit on the stuffer between them and point out of it, so
    the cut frees the backbone from them and leaves the overhangs the parts must fit. That
    piece, the only one without a site of the enzyme, is the vector; it keeps the record's name
    and its features. Sites that point at each other work as well, and leave the piece between
    them. A ring cut in a way that leaves none or several such pieces (one site, no site, two
    sites that point the same way round the ring) is refused, because there is no telling which
    piece is meant.

    Raises:
        ValueError: if the enzyme does not fit Golden Gate, the record is not a ring or not
            exactly one piece is free of sites.
    """
    type_iis(enzyme)
    if not record.is_circular:
        raise ValueError(Message("golden_gate.vector_linear", vector=record.name))
    cut = digest(record.sequence, [enzyme], circular=True, methylation=methylation)
    pieces: list[Part] = []
    if not any(fragment.is_circular for fragment in cut.fragments):  # a ring that was cut
        pieces = [
            part
            for part in parts_from_digest(record, cut)
            if not _occurrences(part.sequence, enzyme.site)  # a site whose cut lies outside counts
        ]
    if len(pieces) != 1:
        raise ValueError(
            Message(
                "golden_gate.vector_pieces",
                vector=record.name,
                enzyme=enzyme.name,
                count=len(pieces),
            )
        )
    return replace(pieces[0], name=record.name)


# --- the plan ---------------------------------------------------------------------------


def mass_ng(bp: int, amount_pmol: float = DEFAULT_PMOL) -> float:
    """The mass of ``amount_pmol`` of a double-stranded piece of ``bp`` base pairs, in ng."""
    if bp <= 0 or amount_pmol < 0:
        raise ValueError("the length must be positive and the amount cannot be negative")
    return amount_pmol * bp * BP_MASS / 1000


@dataclass(frozen=True, slots=True)
class PartAmount:
    """How much of one part to put in the reaction: ``ng`` is :data:`DEFAULT_PMOL` of it."""

    name: str
    bp: int
    ng: float


@dataclass(frozen=True, slots=True)
class GoldenGatePlan:
    """What a Golden Gate reaction makes, and what speaks against it.

    ``product`` is the ring, or None if the parts do not chain; ``order`` names the parts
    in the order they are joined and ``overhangs`` the fusion sites between them, each
    read on the top strand of the product. ``sites`` holds the internal sites per part
    and of the product. ``problems`` are design mistakes, ``warnings`` things to watch.
    """

    enzyme: Enzyme
    product: Product | None
    order: tuple[str, ...]
    overhangs: tuple[str, ...]
    sites: tuple[SiteCount, ...]
    amounts: tuple[PartAmount, ...] = ()
    problems: tuple[str, ...] = ()
    warnings: tuple[str, ...] = ()
    notes: tuple[str, ...] = ()


def _chain(parts: Sequence[Part], size: int) -> tuple[list[Part], list[Message]]:
    """The parts in the order their fusion sites dictate, and what went wrong.

    Each part is taken in the orientation in which it fits; the first keeps its own.
    """
    forms: dict[str, list[Part]] = {}
    for part in parts[1:]:
        for form in (part, part.flipped()):
            forms.setdefault(form.sequence[:size], []).append(form)
    ordered = [parts[0]]
    taken: set[str] = {parts[0].name}
    while len(ordered) < len(parts):
        wanted = ordered[-1].sequence[-size:]
        fitting = [form for form in forms.get(wanted, ()) if form.name not in taken]
        if len(fitting) != 1:
            name = ordered[-1].name
            return ordered, [
                Message("golden_gate.no_part_follows", part=name, overhang=wanted)
                if not fitting
                else Message("golden_gate.several_parts_follow", part=name, overhang=wanted)
            ]
        ordered.append(fitting[0])
        taken.add(fitting[0].name)
    if ordered[-1].sequence[-size:] != ordered[0].sequence[:size]:
        return ordered, [
            Message(
                "golden_gate.not_a_ring",
                last=ordered[-1].name,
                right=ordered[-1].sequence[-size:],
                first=ordered[0].name,
                left=ordered[0].sequence[:size],
            )
        ]
    return ordered, []


def plan_golden_gate(
    enzyme: Enzyme,
    parts: Sequence[Part],
    *,
    name: str = "Construct",
    methylation: Iterable[str] | None = None,
) -> GoldenGatePlan:
    """The ring that ``parts`` make with ``enzyme``, and everything against it.

    The first part is the destination vector and keeps its orientation; the others are
    taken in the one in which their fusion sites fit. Nothing is corrected: internal
    sites, overhangs that may mispair and a site left in the product are reported.

    Raises:
        ValueError: if the enzyme does not fit Golden Gate, there are fewer than two
            parts, or two parts have the same name.
    """
    shape = type_iis(enzyme)
    # Every part and the product is looked at once, so neither may be a one-shot iterable:
    # an exhausted one would read as DNA without any methylation.
    parts = tuple(parts)
    methylation = None if methylation is None else tuple(methylation)
    names = [part.name for part in parts]
    if len(parts) < 2 or len(set(names)) != len(names):
        raise ValueError("Golden Gate needs a vector and at least one part, each with its own name")

    problems: list[str] = []
    warnings: list[str] = []
    for part in parts:
        for side, end in (("left", part.left), ("right", part.right)):
            if end.kind is not EndKind.FIVE_PRIME or end.size != shape.overhang:
                problems.append(
                    Message(
                        "golden_gate.left_end_wrong",
                        part=part.name,
                        size=shape.overhang,
                        enzyme=enzyme.name,
                    )
                    if side == "left"
                    else Message(
                        "golden_gate.right_end_wrong",
                        part=part.name,
                        size=shape.overhang,
                        enzyme=enzyme.name,
                    )
                )
    sites = [
        count_sites(part.sequence, enzyme, name=part.name, circular=False, methylation=methylation)
        for part in parts
    ]
    for count in sites:
        if count.cuts:
            problems.append(
                Message(
                    "golden_gate.site_inside",
                    part=count.name,
                    count=len(count.cuts),
                    enzyme=enzyme.name,
                )
            )
        if count.blocked:
            warnings.append(
                Message(
                    "golden_gate.site_blocked",
                    part=count.name,
                    count=len(count.blocked),
                    enzyme=enzyme.name,
                )
            )
        if count.uncertain:
            warnings.append(
                Message(
                    "golden_gate.site_uncertain",
                    part=count.name,
                    count=len(count.uncertain),
                    enzyme=enzyme.name,
                )
            )

    ordered, trouble = _chain(parts, shape.overhang)
    problems += trouble
    overhangs = tuple(part.sequence[: shape.overhang] for part in ordered)
    found, worth_watching = check_overhangs(overhangs)
    problems += found
    warnings += worth_watching

    product: Product | None = None
    if not trouble:
        try:
            product = join_in_order(ordered, circular=True, name=name)
        except AssemblyError as error:
            problems.append(str(error))
    if product is not None:
        warnings.extend(product.warnings)  # nicks and broken reading frames
        left = count_sites(
            product.record.sequence,
            enzyme,
            name=product.record.name,
            circular=True,
            methylation=methylation,
        )
        sites.append(left)
        if left.cuts:
            problems.append(
                Message("golden_gate.site_in_product", count=len(left.cuts), enzyme=enzyme.name)
            )
    return GoldenGatePlan(
        enzyme,
        product,
        tuple(part.name for part in ordered),
        overhangs,
        tuple(sites),
        tuple(PartAmount(part.name, len(part), mass_ng(len(part))) for part in parts),
        tuple(dict.fromkeys(problems)),
        tuple(dict.fromkeys(warnings)),
        (PROTOCOL_NOTE,),
    )


__all__ = [
    "DEFAULT_PMOL",
    "PROTOCOL_NOTE",
    "REACTION_VOLUME_UL",
    "GoldenGatePlan",
    "GoldenGatePrimerPair",
    "PartAmount",
    "SiteCount",
    "TypeIIS",
    "check_overhangs",
    "count_sites",
    "design_golden_gate_primers",
    "golden_gate_tail",
    "golden_gate_vector",
    "mass_ng",
    "plan_golden_gate",
    "type_iis",
]
