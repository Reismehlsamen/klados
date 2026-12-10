"""Virtual digest: the fragments that restriction enzymes cut a molecule into.

The cuts come from :func:`core.analysis.restriction.find_cut_sites`; everything said
there about which cuts are reported holds here too (a cut near the end of a linear
molecule counts only if both strands are cut inside it).

Methylation is left out unless asked for (``methylation={"Dam", "Dcm"}``, or an empty set
for unmethylated DNA; rules in ``core.analysis.methylation``). Sites that methylation
blocks are not cut: they make no fragment ends and are listed in :attr:`Digest.blocked`.
Sites that methylation may block are cut, and :attr:`Digest.uncertain_cuts` lists them.

How fragments are described:

- A fragment is the stretch of the top strand between two neighbouring cuts of the top
  strand. Its length is the number of bases of that stretch, which is how fragment sizes
  are usually given: the sizes of a digest add up to the length of the molecule. That the
  bottom strand of a fragment is shifted by the overhangs is not counted.
- The digest is complete, and every cut is made independently of the others. Where two
  sites overlap, so that cutting one would destroy the other, both cuts are still made.
- Cuts at the same place of the top strand make one end. The end is then described by
  the first of these cuts in the order of ``find_cut_sites`` (by enzyme name).
- An end of a linear molecule that no enzyme made has no cut (``None``).
- A circular molecule that is cut once gives one linear fragment of full length, which
  starts and ends at that cut. One that is not cut at all stays a circle and is returned
  as one fragment marked ``is_circular``: on a gel it does not run like a linear
  fragment of its length.

Positions are 0-based and lie between bases, like everywhere in ``core``. A fragment
that runs across the origin of a circular molecule has ``end <= start``; its
:meth:`Fragment.location` then has two segments.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from itertools import pairwise

from core.analysis.restriction import CutSite, EndKind, Enzyme, find_cut_sites
from core.model.alphabet import reverse_complement
from core.model.location import Location, Segment


@dataclass(frozen=True, slots=True)
class Fragment:
    """One piece of a digested molecule.

    ``start`` and ``end`` are where the top strand of the fragment begins and ends.
    ``left`` and ``right`` are the cuts that made its ends, at ``start`` and at ``end``;
    ``None`` stands for an end of the molecule itself. What an end looks like follows
    from its cut: ``end_kind`` says which strand protrudes, ``overhang`` holds the
    unpaired bases as read on the top strand.
    """

    start: int
    end: int
    length: int
    left: CutSite | None = None
    right: CutSite | None = None
    is_circular: bool = False

    @property
    def wraps(self) -> bool:
        """True if the fragment runs across the origin of a circular molecule."""
        return self.end <= self.start

    @property
    def left_overhang(self) -> str:
        """The unpaired bases at the left end, read 5'->3' on the strand that protrudes.

        Empty for a blunt end and for an end of the molecule. The fragment lies to the
        right of the cut that made this end: of a 5' overhang it carries the top strand,
        of a 3' overhang the bottom strand.
        """
        cut = self.left
        if cut is None or not cut.overhang:
            return ""
        if cut.end_kind is EndKind.FIVE_PRIME:
            return cut.overhang
        return reverse_complement(cut.overhang)

    @property
    def right_overhang(self) -> str:
        """The unpaired bases at the right end, read 5'->3' on the strand that protrudes."""
        cut = self.right
        if cut is None or not cut.overhang:
            return ""
        if cut.end_kind is EndKind.FIVE_PRIME:
            return reverse_complement(cut.overhang)
        return cut.overhang

    def location(self) -> Location:
        """The bases of the fragment on the top strand."""
        if not self.wraps:
            return Location.simple(self.start, self.end)
        molecule_length = self.length + self.start - self.end
        return Location((Segment(self.start, molecule_length), Segment(0, self.end)))


@dataclass(frozen=True, slots=True)
class Digest:
    """What a set of enzymes makes of one molecule.

    ``fragments`` are in the order in which they lie on the molecule, starting from
    position 0; on a circular molecule the fragment across the origin comes last.
    ``cuts`` are the cuts that were made; ``blocked`` the sites that methylation kept
    from being cut, in the same order (empty unless methylation was asked for).
    """

    length: int
    circular: bool
    enzymes: tuple[Enzyme, ...]
    cuts: tuple[CutSite, ...]
    fragments: tuple[Fragment, ...]
    blocked: tuple[CutSite, ...] = ()

    @property
    def uncertain_cuts(self) -> tuple[CutSite, ...]:
        """Cuts that were made although methylation may block them, or with an effect
        that is unknown or not modelled (see ``core.analysis.methylation``)."""
        return tuple(cut for cut in self.cuts if cut.methylation.is_uncertain)

    @property
    def sizes(self) -> list[int]:
        """The fragment lengths, longest first."""
        return sorted((fragment.length for fragment in self.fragments), reverse=True)

    @property
    def is_cut(self) -> bool:
        return bool(self.cuts)


def cut_into_fragments(
    length: int, cuts: Iterable[CutSite], *, circular: bool = False
) -> tuple[Fragment, ...]:
    """The fragments that cuts leave of a molecule of ``length`` bases.

    ``cuts`` are cut sites of that molecule as ``find_cut_sites`` reports them, for the
    same topology. Sites blocked by methylation are passed over.
    """
    if length <= 0:
        return ()
    # One end per place where the top strand is cut; the first cut found describes it.
    ends: dict[int, CutSite] = {}
    for cut in cuts:
        if cut.is_blocked:
            continue
        if circular or 0 < cut.top < length:
            ends.setdefault(cut.top % length, cut)
    positions = sorted(ends)

    if not circular:
        borders: list[tuple[int, CutSite | None]] = [
            (0, None),
            *((position, ends[position]) for position in positions),
            (length, None),
        ]
        return tuple(
            Fragment(start, end, end - start, left, right)
            for (start, left), (end, right) in pairwise(borders)
        )

    if not positions:
        return (Fragment(0, length, length, is_circular=True),)
    fragments = []
    for index, start in enumerate(positions):
        following = positions[(index + 1) % len(positions)]
        size = (following - start) % length or length
        # A fragment that ends exactly at the origin ends at ``length``, not at 0.
        end = (start + size) % length or length
        fragments.append(Fragment(start, end, size, ends[start], ends[following]))
    return tuple(fragments)


def digest(
    sequence: str,
    enzymes: Iterable[Enzyme],
    *,
    circular: bool = False,
    methylation: Iterable[str] | None = None,
) -> Digest:
    """Cut a double-stranded sequence completely with all of ``enzymes`` at once.

    ``methylation`` is passed to ``find_cut_sites``: the methylases that have modified the
    DNA, an empty set for none, ``None`` to leave methylation out of account.
    """
    enzymes = tuple(enzymes)
    found = find_cut_sites(sequence, enzymes, circular=circular, methylation=methylation)
    return digest_from_cuts(len(sequence), enzymes, found, circular=circular)


def digest_from_cuts(
    length: int, enzymes: Iterable[Enzyme], cut_sites: Iterable[CutSite], *, circular: bool
) -> Digest:
    """The digest with ``enzymes``, from cut sites found already.

    ``cut_sites`` are those ``find_cut_sites`` reports for the molecule, for these
    enzymes and maybe others, which are passed over; one search then serves several
    digests.
    """
    enzymes = tuple(enzymes)
    names = {enzyme.name for enzyme in enzymes}
    found = [cut for cut in cut_sites if cut.enzyme.name in names]
    cuts = tuple(cut for cut in found if not cut.is_blocked)
    blocked = tuple(cut for cut in found if cut.is_blocked)
    fragments = cut_into_fragments(length, cuts, circular=circular)
    return Digest(length, circular, enzymes, cuts, fragments, blocked)


def standard_lanes(
    enzymes: Iterable[Enzyme], *, uncut: bool = True, singles: bool = True, together: bool = True
) -> list[tuple[Enzyme, ...]]:
    """The digests one usually runs side by side to check a construct.

    The uncut molecule, each enzyme alone, and all enzymes together; each lane is the
    tuple of enzymes in it, the empty tuple standing for the uncut molecule. With one
    enzyme "alone" and "together" are the same lane, which is listed once.
    """
    enzymes = tuple(dict.fromkeys(enzymes))
    lanes: list[tuple[Enzyme, ...]] = []
    if uncut:
        lanes.append(())
    if singles:
        lanes.extend((enzyme,) for enzyme in enzymes)
    if together and enzymes and enzymes not in lanes:
        lanes.append(enzymes)
    return lanes
