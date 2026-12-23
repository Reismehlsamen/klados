"""The construct core: double-stranded parts, which ends join, and the molecule that results.

Every method that joins DNA by its ends (ligation, Golden Gate, TA cloning) needs the same
calculation: parts with ends, which ends fit, which molecule comes out, in both
orientations. This module does that and nothing method-specific; the methods decide which
parts go in and how their ends are made.

A :class:`Part`
===============

A part is a stretch of double-stranded DNA. ``sequence`` is its *span*: every base that
either strand has, written as the top strand reads. Where one strand protrudes, the span
holds the bases of that strand, so an overhang is the first or last ``size`` bases of the
span, whichever strand carries them:

    5' overhang (EcoRI, left end)     3' overhang (KpnI, left end)
    top    5'-AATTCxxx...             top        5'-Cxxx...
    bottom       3'-Gxxx...           bottom  3'-CATGGxxx...      span: GTACCxxx...

Each end has a kind (:class:`~core.analysis.restriction.EndKind`), the number of bases that
protrude, and whether its strand has a 5' phosphate. Each end has exactly one 5' terminus:
the top strand's at the left end, the bottom strand's at the right end. A cut leaves a
phosphate, an end of a linear record that no enzyme made has none (as a PCR product has
none, unless the primers carry one), and :meth:`Part.with_phosphate` changes it.
:meth:`Part.left_overhang` and :meth:`Part.right_overhang` read the protruding strand
5'->3', as ``core.analysis.digest.Fragment`` does.

Which ends join
===============

``a.right`` joins ``b.left`` when both are blunt, or both are 5' overhangs, or both are 3'
overhangs, of the same size, and the bases they share are the same: ``a`` ends in the
bases ``b`` starts with. In terms of the protruding strands that is "one is the reverse
complement of the other" (palindromic overhangs such as EcoRI's ``AATT`` equal their own
reverse complement, the overhangs of Golden Gate usually do not). A 5' overhang never joins
a 3' overhang, and an overhang never joins a blunt end.

A junction is sealed when both strands can be ligated: the strands need a 5' phosphate each
(``b.left`` for the top strand, ``a.right`` for the bottom strand). With one phosphate one
strand stays nicked, which the host repairs, and the product says so. With none nothing
ligates and the junction is refused.

The product
===========

``a`` followed by ``b`` is the span of ``a`` plus the span of ``b`` without the shared
bases. Parts are taken in both orientations (:meth:`Part.flipped` is the same molecule read
from the other strand, with the ends and phosphates swapped). :func:`assemble` lists every
molecule in which each part occurs once and all junctions fit, with the first part kept in
the orientation given for a ring (a ring and its mirror image are the same molecule) and
each linear molecule listed once. It never picks one: several products are an answer, and
:func:`assemble_unique` refuses to guess among them.

A polymerase with dNTPs fills a 5' overhang in (:meth:`Part.blunted`: the span stays, the
overhang bases become double-stranded); a nuclease or the exonuclease of the polymerase
trims an overhang away (the span loses its bases and the features are clipped). Either way
the end is blunt. :meth:`Part.tailed` goes the other way and puts a one-base 3' overhang on
two blunt ends: an A on a product of Taq, a T on a vector made for it (TA cloning, and TOPO,
where a topoisomerase joins the same ends without a ligase). :func:`mismatch` says why two
ends do not fit.

Features come along. A part's features lie in its span; a feature that an enzyme cut in two
is kept as two partial pieces (``<``/``>``, and without ``/translation``, as in
``core.model.edit``). Where the pieces meet at a junction in the product they are one
feature again. Features across a ring's origin get two segments, never one with start
behind end, and identical features that two parts both carry in the shared bases are listed
once.

Shortcuts: the search lists arrangements one by one and is limited to :data:`MAX_PARTS`
parts and :data:`MAX_PRODUCTS` molecules. A method whose ends fix the order (Golden Gate,
up to 24 parts) works out the order itself and calls :func:`join_in_order`, which joins
the parts as they are given and does not search. A feature that was cut in two keeps no
``/translation`` after it is joined again.
"""

from __future__ import annotations

import enum
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, replace
from itertools import pairwise

from core.analysis.digest import Digest, Fragment
from core.analysis.frames import check_frames
from core.analysis.restriction import CutSite, EndKind, find_cut_sites
from core.messages import Message
from core.model.alphabet import complement, normalize_nucleotides, reverse_complement
from core.model.feature import Feature
from core.model.history import OPERATION_ASSEMBLE, HistoryEntry
from core.model.location import Location, Segment, Strand
from core.model.record import SequenceRecord, Topology

MAX_PARTS = 8
# Blunt ends fit every other end: n parts then make (n-1)!*2**(n-1) rings. Asking for more
# than this many molecules (or looking at more than STEP_LIMIT arrangements) is refused.
MAX_PRODUCTS = 1000
STEP_LIMIT = 100_000


class AssemblyError(ValueError):
    """The parts cannot be joined (or not in only one way); the message says why."""


@dataclass(frozen=True, slots=True)
class End:
    """One end of a part: what protrudes, and whether its 5' terminus has a phosphate."""

    kind: EndKind = EndKind.BLUNT
    size: int = 0
    phosphate: bool = False

    def __post_init__(self) -> None:
        if self.size < 0 or (self.kind is EndKind.BLUNT) != (self.size == 0):
            raise ValueError("a blunt end has no overhang, any other end has one")


class Blunting(enum.Enum):
    """How an end is made blunt. The value reads in the name of the treated part."""

    FILL_IN = "filled in"  # Klenow, T4 DNA polymerase with dNTPs: only a 5' overhang
    TRIM = "trimmed"  # T4 DNA polymerase (3' overhang), mung bean nuclease (either)


@dataclass(frozen=True, slots=True)
class Part:
    """A double-stranded part with its two ends and the features on it.

    ``origin`` names the record the part was cut from. Two cut halves of a feature are only
    joined again if they come from the same origin: equal qualifiers alone do not make
    two features one (two plasmids may both carry the same ``source``).
    """

    name: str
    sequence: str
    left: End = End()
    right: End = End()
    features: tuple[Feature, ...] = ()
    origin: str = ""

    def __post_init__(self) -> None:
        sequence = normalize_nucleotides(self.sequence)
        if "U" in sequence:
            raise ValueError(f"{self.name}: a part is DNA")
        if not sequence:
            raise ValueError(f"{self.name}: a part needs bases")
        if len(sequence) < self.left.size + self.right.size:
            raise ValueError(f"{self.name}: the overhangs are longer than the part")
        object.__setattr__(self, "sequence", sequence)
        object.__setattr__(self, "features", tuple(self.features))
        for feature in self.features:
            if feature.location.end > len(sequence):
                raise ValueError(f"{self.name}: feature {feature.label!r} lies outside the part")

    def __len__(self) -> int:
        return len(self.sequence)

    @property
    def left_overhang(self) -> str:
        """The unpaired bases of the left end, read 5'->3' on the strand that protrudes."""
        bases = self.sequence[: self.left.size]
        return bases if self.left.kind is EndKind.FIVE_PRIME else reverse_complement(bases)

    @property
    def right_overhang(self) -> str:
        """The unpaired bases of the right end, read 5'->3' on the strand that protrudes."""
        bases = self.sequence[len(self) - self.right.size :]
        return reverse_complement(bases) if self.right.kind is EndKind.FIVE_PRIME else bases

    def flipped(self) -> Part:
        """The same molecule read from the other strand."""
        return Part(
            self.name,
            reverse_complement(self.sequence),
            self.right,
            self.left,
            tuple(_mirrored(feature, len(self)) for feature in self.features),
            self.origin,
        )

    def with_phosphate(self, phosphate: bool) -> Part:
        """The part with a 5' phosphate on both ends, or on none."""
        return replace(
            self,
            left=replace(self.left, phosphate=phosphate),
            right=replace(self.right, phosphate=phosphate),
        )

    def blunted(self, left: Blunting | None = None, right: Blunting | None = None) -> Part:
        """The part with its left and right end made blunt as asked (``None``: left alone).

        The treated part is named after what was done. A 5' phosphate stays where it was
        (shortcut: mung bean nuclease would leave one on a trimmed 5' end that had none;
        treat it as unknown and set it with :meth:`with_phosphate` if it matters).

        Raises:
            ValueError: for a blunt end, or filling in an end that is not a 5' overhang.
        """
        if left is None and right is None:
            return self
        trimmed = [0, 0]
        ends = []
        for number, (end, how) in enumerate(((self.left, left), (self.right, right))):
            if how is not None and end.kind is EndKind.BLUNT:
                raise ValueError("a blunt end needs no treatment")
            if how is Blunting.FILL_IN and end.kind is not EndKind.FIVE_PRIME:
                raise ValueError("only a 5' overhang can be filled in")
            trimmed[number] = end.size if how is Blunting.TRIM else 0
            ends.append(End(phosphate=end.phosphate) if how else end)
        if sum(trimmed) >= len(self):
            raise ValueError("trimming would leave nothing of the part")
        stop = len(self) - trimmed[1]
        features = self.features
        if any(trimmed):
            whole = SequenceRecord(self.name, self.sequence, Topology.LINEAR, features=features)
            features = clipped_features(whole, trimmed[0], stop)
        done = ", ".join(
            f"{side} end {how.value}"
            for side, how in (("left", left), ("right", right))
            if how is not None
        )
        return replace(
            self,
            name=f"{self.name} ({done})",
            sequence=self.sequence[trimmed[0] : stop],
            left=ends[0],
            right=ends[1],
            features=features,
        )

    def tailed(self, base: str) -> Part:
        """The part with a one-base 3' overhang of ``base`` at both ends (TA cloning).

        Taq and other polymerases without proofreading add a 3' A to a blunt product, and a
        T-vector carries a 3' T at each end. The 3' tail protrudes on the top strand at the
        right end and on the bottom strand at the left end, so the span grows by ``base`` at
        the right and by its complement at the left. The 5' phosphates stay as they were.

        Raises:
            ValueError: if ``base`` is not one unambiguous base, or an end is not blunt.
        """
        base = normalize_nucleotides(base)
        if len(base) != 1 or base not in "ACGT":
            raise ValueError("a 3' tail is one base of DNA")
        if self.left.kind is not EndKind.BLUNT or self.right.kind is not EndKind.BLUNT:
            raise ValueError("only a blunt end takes a 3' tail")
        return replace(
            self,
            name=f"{self.name} ({base}-tailed)",
            sequence=complement(base) + self.sequence + base,
            left=End(EndKind.THREE_PRIME, 1, self.left.phosphate),
            right=End(EndKind.THREE_PRIME, 1, self.right.phosphate),
            features=tuple(shifted(feature, 1) for feature in self.features),
        )


def joins(a: Part, b: Part) -> bool:
    """True if the right end of ``a`` fits the left end of ``b`` (phosphates aside)."""
    end, start = a.right, b.left
    return (
        end.kind is start.kind
        and end.size == start.size
        and a.sequence[len(a) - end.size :] == b.sequence[: start.size]
    )


def mismatch(a: Part, b: Part) -> Message | None:
    """Why the right end of ``a`` does not fit the left end of ``b``; ``None`` if it does
    (phosphates aside, as for :func:`joins`)."""
    if joins(a, b):
        return None
    end, start = a.right, b.left
    if (end.kind is EndKind.BLUNT) != (start.kind is EndKind.BLUNT):
        return Message("construct.mismatch_blunt")
    if end.kind is not start.kind:
        return Message("construct.mismatch_kind", first=end.kind.value, second=start.kind.value)
    if end.size != start.size:
        return Message("construct.mismatch_size", first=end.size, second=start.size)
    return Message("construct.mismatch_bases", first=a.right_overhang, second=b.left_overhang)


def _strands_open(a: Part, b: Part) -> int:
    """How many of the two strands of a junction have no 5' phosphate to be ligated."""
    return 2 - a.right.phosphate - b.left.phosphate


# --- parts from a digest ----------------------------------------------------------------


def parts_from_digest(record: SequenceRecord, result: Digest) -> tuple[Part, ...]:
    """The fragments of a digest of ``record`` as parts, in the order of the digest.

    Cut ends have a 5' phosphate, ends of a linear record are blunt and have none. The
    parts are named ``<record> fragment <n>``. A circular record that was not cut makes no
    part.

    Raises:
        ValueError: if the record is single-stranded or the digest is not of this record,
            which includes a digest made for the other topology or for another sequence.
    """
    if record.is_single_stranded:
        raise ValueError(Message("construct.single_stranded", record=record.name))
    length = len(record)
    if result.length != length or result.circular != record.is_circular:
        raise ValueError("the digest is not of this record (length or topology differ)")
    # A digest does not carry its sequence: every cut it made must be one the record has.
    found = {
        (cut.enzyme.name, cut.top, cut.bottom)
        for cut in find_cut_sites(record.sequence, result.enzymes, circular=record.is_circular)
    }
    if any((cut.enzyme.name, cut.top, cut.bottom) not in found for cut in result.cuts):
        raise ValueError("the digest is not of this record (its cuts are not in the sequence)")
    if any(fragment.is_circular for fragment in result.fragments):
        raise ValueError(Message("construct.not_cut", record=record.name))
    return tuple(
        _part_from_fragment(record, fragment, f"{record.name} fragment {number}")
        for number, fragment in enumerate(result.fragments, 1)
    )


def _end(cut: CutSite | None) -> End:
    if cut is None:
        return End()
    return End(cut.end_kind, len(cut.overhang), True)


def _part_from_fragment(record: SequenceRecord, fragment: Fragment, name: str) -> Part:
    left, right = _end(fragment.left), _end(fragment.right)
    length = len(record)
    # The span reaches past the top-strand stretch where the bottom strand protrudes.
    start = fragment.start - (left.size if left.kind is EndKind.THREE_PRIME else 0)
    stop = fragment.end + (length if fragment.wraps else 0)
    stop += right.size if right.kind is EndKind.FIVE_PRIME else 0
    sequence = (record.sequence * 3)[start + length : stop + length]
    features = clipped_features(record, start, stop)
    return Part(name, sequence, left, right, features, record.name)


def _unrolled(feature: Feature, length: int) -> list[Segment]:
    """The segments of a feature of a ring in biological order, laid out end to end: a
    feature across the origin continues behind position ``length`` instead of
    starting again at 0. Features of mixed strands are left as they are."""
    strand = feature.location.strand
    if strand is None:
        return list(feature.location.segments)
    unrolled: list[Segment] = []
    added = 0
    for segment in feature.location.on_top_strand().segments:
        if unrolled and segment.start + added < unrolled[-1].end:
            added += length
        unrolled.append(
            replace(segment, start=segment.start + added, end=segment.end + added, strand=strand)
        )
    return unrolled[::-1] if strand is Strand.REVERSE else unrolled


def clipped_features(record: SequenceRecord, start: int, stop: int) -> tuple[Feature, ...]:
    """The features of ``record`` inside ``start..stop`` (which may run past the origin of
    a ring), in the coordinates of that stretch; a cut end is marked partial. A feature
    that the stretch holds twice (both ends of a ring cut once) gives two features."""
    length = len(record)
    circular = record.is_circular
    clipped = []
    for feature in record.features:
        segments = _unrolled(feature, length) if circular else list(feature.location.segments)
        for shift in (-1, 0, 1) if circular else (0,):
            pieces: list[Segment] = []
            cut = False
            for segment in segments:
                first, last = segment.start + shift * length, segment.end + shift * length
                if segment.start == segment.end:
                    inside = start <= first <= stop
                else:
                    inside = first < stop and last > start
                if not inside:
                    continue
                cut |= first < start or last > stop
                pieces.append(
                    Segment(
                        max(first, start) - start,
                        min(last, stop) - start,
                        segment.strand,
                        segment.fuzzy_start or first < start,
                        segment.fuzzy_end or last > stop,
                    )
                )
            if not pieces:
                continue
            qualifiers = feature.qualifiers
            if cut:  # what is left no longer matches the translation
                qualifiers = tuple(q for q in qualifiers if q.key != "translation")
            location = Location(tuple(_fused(pieces)), feature.location.operator)
            clipped.append(Feature(feature.type, location, qualifiers))
    return tuple(clipped)


def _fused(segments: list[Segment]) -> list[Segment]:
    """Neighbouring segments of one strand that lie end to end as one (a feature that
    ran across the origin of a ring, cut out as one stretch)."""
    result = [segments[0]]
    for segment in segments[1:]:
        last = result[-1]
        if last.strand is segment.strand and not (last.fuzzy_end or segment.fuzzy_start):
            if last.strand is Strand.FORWARD and last.end == segment.start:
                result[-1] = replace(last, end=segment.end, fuzzy_end=segment.fuzzy_end)
                continue
            if last.strand is Strand.REVERSE and segment.end == last.start:
                result[-1] = replace(last, start=segment.start, fuzzy_start=segment.fuzzy_start)
                continue
        result.append(segment)
    return result


# --- features ---------------------------------------------------------------------------


def _located(feature: Feature, segments: Iterable[Segment]) -> Feature:
    return replace(feature, location=Location(tuple(segments), feature.location.operator))


def shifted(feature: Feature, offset: int) -> Feature:
    return _located(
        feature,
        (replace(s, start=s.start + offset, end=s.end + offset) for s in feature.location.segments),
    )


def _mirrored(feature: Feature, length: int) -> Feature:
    """The feature on the other strand of a part of ``length`` bases. The segments stay in
    biological order; the fuzzy flags belong to the coordinates and so change sides."""
    return _located(
        feature,
        (
            Segment(
                length - s.end,
                length - s.start,
                Strand(-s.strand),
                s.fuzzy_end,
                s.fuzzy_start,
            )
            for s in feature.location.segments
        ),
    )


def _top(feature: Feature) -> list[Segment] | None:
    """The segments in top-strand order, or ``None`` if the strands are mixed."""
    if feature.location.strand is None:
        return None
    return list(feature.location.on_top_strand().segments)


def _from_top(feature: Feature, segments: list[Segment]) -> Feature:
    strand = feature.location.strand
    assert strand is not None
    location = Location(tuple(segments), feature.location.operator).on_strand(strand)
    return replace(feature, location=location)


def _join_halves(
    features: Sequence[Feature | None],
    origins: Sequence[str],
    edge: int,
    start: int,
    shift: int = 0,
) -> list[tuple[int, int, Feature]]:
    """Pairs of features that are the two halves of one feature cut at a junction.

    The junction's shared bases lie at ``start..edge``. A left half is partial at its
    end ``edge``, a right half (moved by ``shift``) partial at its start ``start``; they
    must come from the same origin (``origins`` runs along ``features``), be of one type and
    strand and carry the same qualifiers.
    """
    pairs: list[tuple[int, int, Feature]] = []
    taken: set[int] = set()
    for a, left in enumerate(features):
        top_left = _top(left) if left and a not in taken else None
        if not (top_left and top_left[-1].fuzzy_end and top_left[-1].end == edge):
            continue
        for b, right in enumerate(features):
            if b == a or b in taken or right is None:
                continue
            top_right = _top(shifted(right, shift))
            if not (
                top_right
                and top_right[0].fuzzy_start
                and top_right[0].start == start
                and top_right[0].end >= edge
                and origins[a] == origins[b]
                and left.type == right.type
                and left.location.strand is right.location.strand
                and left.location.operator is right.location.operator
                and left.qualifiers == right.qualifiers
            ):
                continue
            joined = Segment(
                top_left[-1].start,
                top_right[0].end,
                Strand.FORWARD,
                top_left[-1].fuzzy_start,
                top_right[0].fuzzy_end,
            )
            pairs.append((a, b, _from_top(left, [*top_left[:-1], joined, *top_right[1:]])))
            taken.update((a, b))
            break
    return pairs


def _wrapped(feature: Feature, length: int) -> Feature:
    """The feature on a ring of ``length`` bases: what lies past the end comes round to
    the start, as a segment of its own."""
    top = _top(feature)
    if top and feature.location.length >= length:
        # Cut and joined again all the way round: the whole ring, with no partial end.
        feature = _from_top(feature, [Segment(top[0].start, top[0].start + length)])
    segments: list[Segment] = []
    for s in feature.location.segments:
        if s.start >= length:
            segments.append(replace(s, start=s.start - length, end=s.end - length))
        elif s.end > length:
            low = replace(s, end=length, fuzzy_end=False)
            high = replace(s, start=0, end=s.end - length, fuzzy_start=False)
            segments.extend((low, high) if s.strand is Strand.FORWARD else (high, low))
        else:
            segments.append(s)
    return _located(feature, segments)


# --- assembly ---------------------------------------------------------------------------


@dataclass(frozen=True, slots=True)
class Placed:
    """One part in a product: in which orientation, and where its span starts."""

    name: str
    flipped: bool
    start: int


def _covers(location: Location, position: int) -> bool:
    return any(s.start <= position < s.end for s in location.segments)


@dataclass(frozen=True, slots=True)
class Junction:
    """Where two parts meet: the bases they share and how many strands stay open."""

    left: str
    right: str
    kind: EndKind
    shared: str
    open_strands: int


@dataclass(frozen=True, slots=True)
class Product:
    """A molecule that the parts make, with how it came about.

    ``left`` and ``right`` are the ends of a linear product (``None`` for a ring).
    """

    record: SequenceRecord
    placed: tuple[Placed, ...]
    junctions: tuple[Junction, ...]
    left: End | None = None
    right: End | None = None

    @property
    def warnings(self) -> tuple[str, ...]:
        nicks = [
            Message("construct.nick", left=j.left, right=j.right)
            for j in self.junctions
            if j.open_strands == 1
        ]
        return (*nicks, *self._frame_warnings())

    def _frame_warnings(self) -> list[Message]:
        """What no longer reads in frame, with the junction inside it where there is one."""
        warnings = []
        for problem in check_frames(self.record):
            label = problem.feature.label
            where = problem.location.to_insdc()
            junction = self._junction_inside(problem.location)
            if junction is None:
                warnings.append(
                    Message(
                        "construct.frame_broken",
                        feature=label,
                        location=where,
                        problem=problem.message,
                    )
                )
            else:
                warnings.append(
                    Message(
                        "construct.frame_junction",
                        feature=label,
                        location=where,
                        problem=problem.message,
                        junction=f"{junction.left} | {junction.right}",
                    )
                )
        return warnings

    def _junction_inside(self, location: Location) -> Junction | None:
        """The first junction that lies inside ``location``: the bases on both sides of it
        belong to the feature, so the junction may have shifted its frame.

        ``Junction`` holds no position; it is taken from ``placed``, whose starts run along
        the junctions: junction *i* sits where the part after it begins, the one that closes
        a ring at the origin.
        """
        length = len(self.record)
        starts = [placed.start for placed in self.placed]
        for index, junction in enumerate(self.junctions):
            at = starts[index + 1] if index + 1 < len(starts) else 0
            if _covers(location, (at - 1) % length) and _covers(location, at % length):
                return junction
        return None


def assemble(
    parts: Sequence[Part], *, circular: bool, name: str = "Construct"
) -> tuple[Product, ...]:
    """Every molecule that joins all ``parts`` once each, as a ring or as a linear molecule.

    The products come in a fixed order. For a ring the first part keeps its orientation.

    Raises:
        AssemblyError: if there are no parts or too many, or none joins; the message names
            the ends that fit nothing, or the junctions that have no phosphate.
    """
    parts = tuple(parts)
    if not parts:
        raise AssemblyError("there is nothing to join")
    if len(parts) > MAX_PARTS:
        raise AssemblyError(Message("construct.too_many_parts", most=MAX_PARTS))
    forms = [(part, part.flipped()) for part in parts]
    fitting = _arrangements(forms, circular)
    if not fitting:
        raise AssemblyError(_why_not_joined(forms, circular))
    sealed = [chain for chain in fitting if max(_open(forms, chain, circular), default=0) < 2]
    if not sealed:
        names = dict.fromkeys(
            f"{forms[a][fa].name} | {forms[b][fb].name}"
            for chain in fitting
            for (a, fa), (b, fb), opened in _pairs(chain, circular, forms)
            if opened == 2
        )
        raise AssemblyError(Message("construct.no_phosphate", junctions="; ".join(names)))
    return tuple(_product(forms, chain, circular, name) for chain in sealed)


def assemble_unique(parts: Sequence[Part], *, circular: bool, name: str = "Construct") -> Product:
    """The one molecule the parts make.

    Raises:
        AssemblyError: if they make none, or several (the message counts them): a choice
            between orientations or orders is the caller's.
    """
    products = assemble(parts, circular=circular, name=name)
    if len(products) != 1:
        raise AssemblyError(f"the parts make {len(products)} different molecules, not one")
    return products[0]


def join_in_order(parts: Sequence[Part], *, circular: bool, name: str = "Construct") -> Product:
    """The molecule the parts make in exactly the order and orientation given.

    For a method whose ends fix the order (Golden Gate), where the search of
    :func:`assemble` over every arrangement would be wasted work and its
    :data:`MAX_PARTS` limit too low. The caller has worked out the order.

    Raises:
        AssemblyError: if there are no parts, two neighbours do not fit, or a junction
            has no 5' phosphate on either side.
    """
    parts = tuple(parts)
    if not parts:
        raise AssemblyError("there is nothing to join")
    seams = [*pairwise(parts), *([(parts[-1], parts[0])] if circular else [])]
    for a, b in seams:
        if not joins(a, b):
            raise AssemblyError(
                f"{a.name} | {b.name}: these ends do not fit "
                f"({_describe(a, 'right')} / {_describe(b, 'left')})"
            )
        if _strands_open(a, b) == 2:
            raise AssemblyError(
                f"{a.name} | {b.name}: no 5' phosphate on either side of the junction"
            )
    forms = [(part, part.flipped()) for part in parts]
    return _product(forms, tuple((index, 0) for index in range(len(parts))), circular, name)


Chain = tuple[tuple[int, int], ...]  # (part index, 1 if flipped), in order


def _arrangements(forms: list[tuple[Part, Part]], circular: bool) -> list[Chain]:
    count = len(forms)
    found: list[Chain] = []
    steps = 0
    # A linear molecule is found once from each strand.
    limit = MAX_PRODUCTS if circular else 2 * MAX_PRODUCTS

    def form(link: tuple[int, int]) -> Part:
        return forms[link[0]][link[1]]

    def grow(chain: list[tuple[int, int]]) -> None:
        nonlocal steps
        steps += 1
        if steps > STEP_LIMIT or len(found) > limit:
            raise AssemblyError(Message("construct.too_many_ways", most=MAX_PRODUCTS))
        if len(chain) == count:
            if not circular or joins(form(chain[-1]), form(chain[0])):
                found.append(tuple(chain))
            return
        used = {index for index, _ in chain}
        for index in range(count):
            if index in used:
                continue
            for flipped in (0, 1):
                if joins(form(chain[-1]), forms[index][flipped]):
                    grow([*chain, (index, flipped)])

    for first in [(0, 0)] if circular else [(i, f) for i in range(count) for f in (0, 1)]:
        grow([first])
    if circular:
        return found
    # Keep the lower of the two readings.
    return [
        chain
        for chain in found
        if chain <= tuple((index, 1 - flipped) for index, flipped in reversed(chain))
    ]


def _pairs(chain: Chain, circular: bool, forms: list[tuple[Part, Part]]):
    """Each junction of a chain as (left link, right link, open strands)."""
    last = len(chain) if circular else len(chain) - 1
    for i in range(last):
        a, b = chain[i], chain[(i + 1) % len(chain)]
        yield a, b, _strands_open(forms[a[0]][a[1]], forms[b[0]][b[1]])


def _open(forms: list[tuple[Part, Part]], chain: Chain, circular: bool) -> list[int]:
    return [opened for _, _, opened in _pairs(chain, circular, forms)]


def _describe(part: Part, side: str) -> Message:
    end = part.left if side == "left" else part.right
    if end.kind is EndKind.BLUNT:
        return Message("construct.end_blunt")
    bases = part.left_overhang if side == "left" else part.right_overhang
    return Message("construct.end_overhang", kind=end.kind.value, bases=bases)


def _why_not_joined(forms: list[tuple[Part, Part]], circular: bool) -> Message:
    """What keeps the parts from joining: the ends that fit no other part's end."""
    lonely = []
    for index, (part, _) in enumerate(forms):
        others = [
            form
            for other, pair in enumerate(forms)
            if other != index or (circular and len(forms) == 1)
            for form in pair
        ]
        if not any(joins(other, part) for other in others):
            lonely.append(
                Message("construct.lonely_left", part=part.name, end=_describe(part, "left"))
            )
        if not any(joins(part, other) for other in others):
            lonely.append(
                Message("construct.lonely_right", part=part.name, end=_describe(part, "right"))
            )
    if lonely:
        listed = lonely[0]
        for item in lonely[1:]:
            listed = Message("construct.list", first=listed, rest=item)
        return Message("construct.incompatible_ends", ends=listed)
    return Message("construct.ends_in_pairs")


def _product(forms: list[tuple[Part, Part]], chain: Chain, circular: bool, name: str) -> Product:
    ordered = [forms[index][flipped] for index, flipped in chain]
    offsets = [0]
    for before in ordered[:-1]:
        offsets.append(offsets[-1] + len(before) - before.right.size)
    total = offsets[-1] + len(ordered[-1])
    length = total - ordered[-1].right.size if circular else total

    sequence = ordered[0].sequence
    for before, after in pairwise(ordered):
        sequence += after.sequence[before.right.size :]
    sequence = sequence[:length]

    features: list[Feature | None] = [
        shifted(feature, offset)
        for part, offset in zip(ordered, offsets, strict=True)
        for feature in part.features
    ]
    origins = [part.origin for part in ordered for _ in part.features]
    junctions = []
    count = len(ordered)
    for i in range(count if circular else count - 1):
        j = (i + 1) % count
        before, after = ordered[i], ordered[j]
        # The closing junction of a ring: the first part comes round again, one ring on.
        start, shift = (length, length) if j == 0 else (offsets[j], 0)
        for a, b, joined in _join_halves(features, origins, offsets[i] + len(before), start, shift):
            features[a], features[b] = joined, None
        end = before.right
        junctions.append(
            Junction(
                before.name,
                after.name,
                end.kind,
                before.sequence[len(before) - end.size :],
                _strands_open(before, after),
            )
        )

    kept = [f for f in features if f]
    result = _distinct(_wrapped(f, length) for f in kept) if circular else _distinct(kept)
    parts_used = tuple(
        Placed(part.name, bool(flip), off)
        for part, (_, flip), off in zip(ordered, chain, offsets, strict=True)
    )
    shape = "ring" if circular else "linear molecule"
    summary = f"Joined {', '.join(part.name for part in ordered)} to a {shape} of {length:,} bp"
    if any(j.open_strands == 1 for j in junctions):
        summary += f"; {sum(j.open_strands == 1 for j in junctions)} nick(s) stay open"
    record = SequenceRecord(
        name,
        sequence,
        Topology.CIRCULAR if circular else Topology.LINEAR,
        features=result,
        history=(
            HistoryEntry(OPERATION_ASSEMBLE, summary, inputs=tuple(part.name for part in ordered)),
        ),
    )
    ends = (None, None) if circular else (ordered[0].left, ordered[-1].right)
    return Product(record, parts_used, tuple(junctions), *ends)


def _distinct(features: Iterable[Feature]) -> list[Feature]:
    return list(dict.fromkeys(features))


__all__ = [
    "MAX_PARTS",
    "AssemblyError",
    "Blunting",
    "End",
    "Junction",
    "Part",
    "Placed",
    "Product",
    "assemble",
    "assemble_unique",
    "clipped_features",
    "join_in_order",
    "joins",
    "mismatch",
    "parts_from_digest",
    "shifted",
]
