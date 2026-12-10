"""Primers for Gibson, HiFi and In-Fusion: an insert with overlaps to a linear vector.

These methods join pieces whose ends share the same sequence; no restriction site is left
behind. The insert is amplified with primers whose tails are copies of the vector ends,
so the product ends in what the vector ends in:

    vector ...GGCATTACGC | ATGAAA...insert...TAATAA | GCTTAAGCCC... vector
    forward primer:        GGCATTACGC + ATGAAA...        (tail from the vector)
    reverse primer:        reverse complement of ...TAATAA + GCTTAAGCCC

The vector
==========

The vector is given as the *backbone*: the piece that stays, written 5'->3' on the top
strand, ending where the insert begins and beginning where the insert ends again.
:func:`vector_backbone` makes it from a circular or linear vector and the stretch that
the insert replaces — that stretch may be empty (the vector is only opened), may be a
piece cut out by two enzymes, and may run across the origin. Where the vector is cut is
the caller's business: the restriction analysis
(:func:`~core.analysis.restriction.find_cut_sites`) gives the positions, and a position
typed in works as well.

Overhangs left by a restriction enzyme are not taken into account: the overlap is counted
on the top strand from the cut of that strand. For these assembly methods that is enough,
because the exonuclease chews the ends back anyway.

How long the overlap is
=======================

:data:`DEFAULT_OVERLAP` bases (20). Common advice for NEBuilder HiFi is 20 to 25 bases,
and the original Gibson protocol used 40; the suppliers' pages cannot be read
automatically, so the number is a setting rather than a rule derived from a table.
The Tm of each overlap is reported so that the user can judge it.

The junction
============

:func:`assembled` gives the sequence the assembly is meant to produce, backbone plus
insert. It is what the primers promise, and the tests check the primers against it.
"""

from __future__ import annotations

from dataclasses import dataclass

from core.analysis.primer import (
    BindingRules,
    Conditions,
    DesignSettings,
    design_pcr_primers,
    is_degenerate,
    melting_temperature,
)
from core.analysis.primer_check import MAX_PRODUCT, PairCheck, check_pairs
from core.cloning.primers import TailedPair, tailed_from_pair, template_part
from core.messages import Message
from core.model.alphabet import normalize_nucleotides, reverse_complement

DEFAULT_OVERLAP = 20
MIN_OVERLAP = 10
MAX_OVERLAP = 60


def vector_backbone(vector: str, start: int, end: int, *, circular: bool = True) -> str:
    """The piece of ``vector`` that stays when ``vector[start:end]`` makes way.

    The result is written so that the insert goes at its end: it begins at ``end`` and
    runs to ``start``, across the origin on a circular vector. ``start == end`` opens a
    circular vector without removing anything; on a ring ``(0, length)`` means the same
    place and therefore opens it too, it does not remove everything.

    Raises:
        ValueError: if the positions lie outside the vector, or a linear vector would
            fall into two pieces.
    """
    text = normalize_nucleotides(vector).replace("U", "T")
    length = len(text)
    if not (0 <= start <= length and 0 <= end <= length):
        raise ValueError(Message("assembly.stretch_outside"))
    if not circular:
        if start > end:
            raise ValueError(Message("assembly.across_origin"))
        if start > 0 and end < length:
            raise ValueError(Message("assembly.linear_cut_in_middle"))
        backbone = text[end:] or text[:start]
        if not backbone:
            raise ValueError(Message("assembly.nothing_left"))
        return backbone
    if not length:
        raise ValueError(Message("assembly.vector_empty"))
    return template_part(text, end % length, length - (end - start) % length, True)


@dataclass(frozen=True, slots=True)
class Overlap:
    """One overlap of a primer with the vector: the bases and their Tm."""

    sequence: str
    tm: float | None

    def __len__(self) -> int:
        return len(self.sequence)


@dataclass(frozen=True, slots=True)
class AssemblyPrimerPair:
    """A primer pair whose tails are the vector ends, and the product it gives."""

    pair: TailedPair
    upstream: Overlap
    downstream: Overlap
    assembled: str
    check: PairCheck | None = None

    @property
    def junctions(self) -> tuple[str, str]:
        """The two joins as text, vector and insert separated by a vertical bar."""
        return (
            f"{self.upstream.sequence}|{self.pair.forward.annealed[:10]}",
            f"{self.pair.reverse.annealed[:10]}|{self.downstream.sequence}",
        )


def _overlap(sequence: str, conditions: Conditions | None) -> Overlap:
    tm = (
        None
        if not sequence or is_degenerate(sequence)
        else melting_temperature(sequence, conditions)
    )
    return Overlap(sequence, tm)


def assembled(backbone: str, insert: str) -> str:
    """What the assembly gives: the backbone with the insert at its end."""
    return normalize_nucleotides(backbone).replace("U", "T") + normalize_nucleotides(
        insert
    ).replace("U", "T")


def design_assembly_primers(
    template: str,
    start: int,
    end: int,
    backbone: str,
    *,
    circular: bool = False,
    overlap: int = DEFAULT_OVERLAP,
    settings: DesignSettings | None = None,
    conditions: Conditions | None = None,
    rules: BindingRules | None = None,
    check: bool = True,
) -> list[AssemblyPrimerPair]:
    """Primers that amplify ``template[start:end]`` with overlaps to ``backbone``.

    The annealed parts start exactly at the ends of the region, so the insert is
    amplified from its first to its last base; primer3 picks only their length, and a
    pair that breaks the rules comes with what it breaks. Pairs come with the fewest
    problems first.

    Raises:
        ValueError: if the overlap is outside :data:`MIN_OVERLAP`..:data:`MAX_OVERLAP`,
            the backbone is shorter than the overlap, the region lies outside the
            template, or primer3 cannot work with the input.
    """
    if not MIN_OVERLAP <= overlap <= MAX_OVERLAP:
        raise ValueError(Message("assembly.overlap_range", least=MIN_OVERLAP, most=MAX_OVERLAP))
    settings = settings or DesignSettings()
    text = normalize_nucleotides(template).replace("U", "T")
    spine = normalize_nucleotides(backbone).replace("U", "T")
    if len(spine) < overlap:
        raise ValueError(Message("assembly.backbone_shorter"))

    # The insert goes at the end of the backbone, so the forward primer carries the last
    # bases of the backbone and the reverse primer the first ones, reverse complemented.
    upstream = _overlap(spine[-overlap:], conditions)
    downstream = _overlap(spine[:overlap], conditions)
    forward_tail = upstream.sequence
    reverse_tail = reverse_complement(downstream.sequence)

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
        insert = template_part(text, region_start, pair.product_size, circular)
        tailed = tailed_from_pair(
            pair, forward_tail, reverse_tail, insert, conditions=conditions, settings=settings
        )
        pairs.append(AssemblyPrimerPair(tailed, upstream, downstream, assembled(spine, insert)))
    pairs.sort(key=lambda entry: len(entry.pair.all_problems))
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
            AssemblyPrimerPair(p.pair, p.upstream, p.downstream, p.assembled, c)
            for p, c in zip(pairs, checks, strict=True)
        ]
    return pairs
