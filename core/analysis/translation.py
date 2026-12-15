"""Translation into protein, by reading frame.

Frames are numbered the usual way: +1, +2 and +3 start at the first, second and third
base of the top strand; -1, -2 and -3 start at the last, second-to-last and third-to-last
base and read the bottom strand.

Frames are read along the sequence as written. A codon that would run across the origin
of a circular molecule is not translated.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import cache

from Bio.Data import CodonTable
from Bio.Seq import translate as _bio_translate

from core.model.alphabet import normalize_nucleotides, reverse_complement
from core.model.feature import Feature
from core.model.location import JoinOperator, Strand
from core.model.record import SequenceRecord

FRAMES = (1, 2, 3, -1, -2, -3)
STANDARD_TABLE = 1


def translate(sequence: str, table: int = STANDARD_TABLE) -> str:
    """Translate a sequence codon by codon, starting at its first base.

    Stop codons give ``*``; a codon that is ambiguous gives ``X`` unless all its
    readings code for the same amino acid. An incomplete codon at the end is left out.

    Args:
        sequence: DNA or RNA, written 5'->3'.
        table: number of the NCBI genetic code; 1 is the standard code.
    """
    sequence = normalize_nucleotides(sequence)
    complete = len(sequence) - len(sequence) % 3
    return str(_bio_translate(sequence[:complete], table=table))


@cache
def synonymous_codons(table: int = STANDARD_TABLE) -> dict[str, tuple[str, ...]]:
    """For every codon of a genetic code, the codons that give the same residue.

    Each group holds the codon itself. Stop codons are synonyms of one another, because
    they all read as ``*``. The groups come from the codon table, so there is none of our
    own to keep right.
    """
    code = CodonTable.unambiguous_dna_by_id[table]
    groups: dict[str, list[str]] = {}
    for codon, residue in code.forward_table.items():
        groups.setdefault(residue, []).append(codon)
    groups["*"] = list(code.stop_codons)
    return {codon: tuple(group) for group in groups.values() for codon in group}


@dataclass(frozen=True, slots=True)
class FrameTranslation:
    """The translation of one reading frame, with the position of every codon."""

    frame: int
    protein: str
    sequence_length: int

    def codon_start(self, index: int) -> int:
        """Lowest coordinate (0-based) of the codon of residue ``index``."""
        offset = abs(self.frame) - 1
        if self.frame > 0:
            return offset + 3 * index
        return self.sequence_length - offset - 3 * index - 3

    def residues_between(self, start: int, end: int) -> list[tuple[int, str]]:
        """The residues whose codon has its middle base in ``start`` up to ``end``.

        Returns ``(position of the middle base, residue)`` pairs by ascending position.
        """
        count = len(self.protein)
        offset = abs(self.frame) - 1
        if self.frame > 0:
            # middle base of codon k: offset + 3k + 1
            first = max(0, -(-(start - offset - 1) // 3))
            last = min(count - 1, (end - 1 - offset - 1) // 3)
            return [(offset + 3 * k + 1, self.protein[k]) for k in range(first, last + 1)]
        # middle base of codon k: length - offset - 3k - 2, falling as k rises
        highest = self.sequence_length - offset - 2
        first = max(0, -(-(highest - (end - 1)) // 3))
        last = min(count - 1, (highest - start) // 3)
        return [(highest - 3 * k, self.protein[k]) for k in range(last, first - 1, -1)]

    def frames_between(self, start: int, end: int) -> tuple[int, ...]:
        """The reading frame, as for a line of genes (``core.analysis.gene_lines``)."""
        return (self.frame,)


def translate_frame(sequence: str, frame: int, table: int = STANDARD_TABLE) -> FrameTranslation:
    """Translate one of the six reading frames of a sequence."""
    if frame not in FRAMES:
        raise ValueError(f"there is no reading frame {frame}; use one of {FRAMES}")
    offset = abs(frame) - 1
    strand = sequence if frame > 0 else reverse_complement(sequence)
    return FrameTranslation(frame, translate(strand[offset:], table), len(sequence))


@dataclass(frozen=True, slots=True)
class FeatureTranslation:
    """The protein of one feature, read 5'->3' along its location.

    ``problems`` names what may make the protein wrong or partial; it is empty for a
    complete, consistent CDS.
    """

    protein: str
    table: int
    codon_start: int
    problems: tuple[str, ...] = ()


def translate_feature(record: SequenceRecord, feature: Feature) -> FeatureTranslation:
    """Translate a feature as GenBank describes it.

    The bases are read along the location, across segments, the origin of a circular
    molecule and the reverse strand. ``/codon_start`` (1-3) says where the first codon
    begins and ``/transl_table`` which genetic code applies (1 if absent). For a CDS that
    starts at its first base with an unambiguous start codon of its table, and whose 5'
    end is not open (``<``), the first residue is M, as the ribosome reads it; elsewhere a
    codon is translated as it stands. An incomplete codon at the end is left out. A stop
    at the end is kept as ``*``.

    Raises:
        ValueError: if the location lies outside the record.
    """
    problems: list[str] = []
    codon_start = 1
    raw_start = feature.qualifier("codon_start")
    if raw_start is not None:
        if raw_start.strip() in ("1", "2", "3"):
            codon_start = int(raw_start)
        else:
            problems.append(f"/codon_start={raw_start!r} is not 1, 2 or 3; 1 is used")
    table = STANDARD_TABLE
    raw_table = feature.qualifier("transl_table")
    if raw_table is not None:
        try:
            table = int(raw_table)
            CodonTable.unambiguous_dna_by_id[table]
        except (ValueError, KeyError):
            problems.append(f"/transl_table={raw_table!r} is unknown; table 1 is used")
            table = STANDARD_TABLE

    bases = record.extract(feature.location).replace("U", "T")
    coding = bases[codon_start - 1 :]
    protein = translate(coding, table)
    first = feature.location.segments[0]
    open_5prime = first.fuzzy_end if first.strand is Strand.REVERSE else first.fuzzy_start
    if (
        feature.type == "CDS"
        and codon_start == 1
        and not open_5prime
        and coding[:3] in CodonTable.unambiguous_dna_by_id[table].start_codons
    ):
        protein = "M" + protein[1:]

    if feature.location.operator is JoinOperator.ORDER:
        problems.append("the parts are listed with order(), they need not join up")
    if len(coding) % 3:
        problems.append(f"the length is not a multiple of three ({len(coding) % 3} left over)")
    if "*" in protein[:-1]:
        problems.append("there is a stop codon inside")
    annotated = feature.qualifier("translation")
    if annotated is not None and annotated.replace(" ", "").rstrip("*") != protein.rstrip("*"):
        problems.append("it differs from the /translation in the file")
    return FeatureTranslation(protein, table, codon_start, tuple(problems))
