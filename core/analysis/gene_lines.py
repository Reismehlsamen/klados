"""The translation of every gene in its own reading frame, for the sequence view.

Genes are the annotated CDS features and, where none is annotated, the ORFs. The rules:

- Every CDS is translated as ``translate_feature`` does (joined segments, the origin,
  ``/codon_start``, ``/transl_table``). A CDS whose codons all lie in longer ones, in the
  same frame, is left out: it would repeat the line.
- An ORF is only a candidate, so the annotation wins: it is left out where it shares a codon
  with a gene taken before, or where more than a tenth of it lies under such genes, on
  either strand. CDS come first, then ORFs from the longest to the shortest, so of two
  ORFs over each other the longer one stays.
- Genes that overlap all the same (as in viruses) go to different lines, the others
  share one. Without a gene there is no line.

Each residue belongs to the middle base of its codon; its frame is numbered as in
``core.analysis.translation`` from the first base of the codon, also where the gene has
passed the origin or an intron.
"""

from __future__ import annotations

from bisect import bisect_left
from collections.abc import Sequence
from dataclasses import dataclass

from core.analysis.orf import Orf
from core.analysis.translation import FrameTranslation, translate_feature
from core.model import Location, SequenceRecord, Strand


@dataclass(frozen=True, slots=True)
class GeneLine:
    """The proteins of genes that do not overlap, as one line under the sequence."""

    #: Position of the middle base, residue and reading frame, by ascending position.
    residues: tuple[tuple[int, str, int], ...]

    def _between(self, start: int, end: int) -> tuple[tuple[int, str, int], ...]:
        return self.residues[
            bisect_left(self.residues, (start,)) : bisect_left(self.residues, (end,))
        ]

    def residues_between(self, start: int, end: int) -> list[tuple[int, str]]:
        """As :meth:`FrameTranslation.residues_between`."""
        return [(position, residue) for position, residue, _ in self._between(start, end)]

    def frames_between(self, start: int, end: int) -> tuple[int, ...]:
        """The reading frames of those residues, in the order they begin."""
        return tuple(dict.fromkeys(frame for _, _, frame in self._between(start, end)))


TranslationLine = FrameTranslation | GeneLine


def gene_lines(record: SequenceRecord, orfs: Sequence[Orf]) -> tuple[GeneLine, ...]:
    """The genes of a record, each in its frame; ``orfs`` are the ORFs found in it."""
    length = len(record)
    codons: set[tuple[int, int]] = set()  # middle base and frame of every codon taken
    covered = bytearray(length)
    lines: list[tuple[bytearray, list[tuple[int, str, int]]]] = []

    def take(location: Location, residues: list[tuple[int, str, int]]) -> None:
        codons.update((position, frame) for position, _, frame in residues)
        free = (
            entry
            for entry in lines
            if not any(entry[0].count(1, s.start, s.end) for s in location.segments)
        )
        used, line = next(free, (None, None))
        if used is None:
            used, line = bytearray(length), []
            lines.append((used, line))
        line.extend(residues)
        for segment in location.segments:
            used[segment.start : segment.end] = covered[segment.start : segment.end] = (
                b"\1" * segment.length
            )

    cds = [feature for feature in record.features if feature.type == "CDS"]
    for feature in sorted(cds, key=lambda feature: -feature.location.length):
        translation = translate_feature(record, feature)
        residues = _residues(
            feature.location, translation.protein, translation.codon_start - 1, length
        )
        if any((position, frame) not in codons for position, _, frame in residues):
            take(feature.location, residues)

    for orf in sorted(orfs, key=lambda orf: -orf.codons):
        protein = orf.protein + "*" * orf.has_stop
        residues = _residues(orf.location, protein, 0, length)
        if any((position, frame) in codons for position, _, frame in residues):
            continue
        hidden = sum(covered.count(1, s.start, s.end) for s in orf.location.segments)
        if 10 * hidden <= orf.location.length:
            take(orf.location, residues)

    return tuple(GeneLine(tuple(sorted(line))) for _, line in lines)


def _residues(
    location: Location, protein: str, offset: int, length: int
) -> list[tuple[int, str, int]]:
    """Middle base, residue and frame of every codon, the first ``offset`` bases into the
    location."""
    bases: list[tuple[int, bool]] = []  # position and whether read on the bottom strand
    for segment in location.segments:
        positions = range(segment.start, segment.end)
        if segment.strand is Strand.REVERSE:
            bases.extend((position, True) for position in reversed(positions))
        else:
            bases.extend((position, False) for position in positions)
    residues = []
    for index, residue in enumerate(protein):
        first, reverse = bases[offset + 3 * index]
        frame = -((length - 1 - first) % 3 + 1) if reverse else first % 3 + 1
        residues.append((bases[offset + 3 * index + 1][0], residue, frame))
    return residues
