"""Base composition, GC content and molecular weight.

GC content counts only what is certain. G, C and S (G or C) count as GC; A, T, U and W
(A or T) count as AT. Every other code (N, R, Y, K, M, B, D, H, V) could be either, so it
is left out of the fraction and reported as ignored. If nothing is left, the fraction is
undefined (``None``), never 0. This is Biopython's ``gc_fraction(ambiguous="remove")``,
except that Biopython returns 0 where nothing can be counted.

Molecular weights are average masses of the free acid (no sodium or other counter-ions),
from the nucleotide and amino acid tables of Biopython (``Bio.Data.IUPACData``, PubChem
values; dAMP C10H14N5O6P = 331.2218 from IUPAC atomic weights). A strand is the sum of
its nucleoside monophosphates (each with a 5'-phosphate), less one water per bond:

- ``five_prime_phosphate``: 5'-phosphate and 3'-OH, sum - (n - 1) * water. This is what
  Biopython's ``molecular_weight`` assumes; restriction fragments have such ends.
- ``five_prime_oh``: 5'-OH and 3'-OH, the 5'-phosphate value less HPO3 (79.9799).
  Synthetic oligos and PCR products with unphosphorylated primers have such ends. It
  agrees with OligoCalc (Kibbe 2007), whose rounded residue masses differ by < 0.2 Da on
  primer-length oligos.
- ``circular``: a closed strand has no ends, sum - n * water.

Double-stranded means both strands, each computed on its own with the same ends; a
double-stranded circle is two closed strands. The partner strand is the reverse
complement of the same length, so this fits blunt molecules. For a molecule with
overhanging ends, add the weights of the two strands computed single-stranded.

An ambiguous code has no single mass, so the weight is a range from the lightest to the
heaviest reading of each code (Biopython's ``ambiguous_*_weight_ranges``). The ends are
taken off both bounds alike.

RNA uses the ribonucleotide masses, with a 5'-monophosphate like DNA (a transcript fresh
from a polymerase carries a 5'-triphosphate instead; that is not modelled).

The protein weight is the average mass of the chain, sum of the free amino acids less one
water per peptide bond, as Biopython's ``ProteinAnalysis.molecular_weight``. A residue
without a single mass (X, B, Z, J) or an internal stop makes it undefined.
"""

from __future__ import annotations

import enum
from dataclasses import dataclass

from Bio.Data.IUPACData import (
    ambiguous_dna_weight_ranges,
    ambiguous_rna_weight_ranges,
    protein_weights,
)

from core.model.alphabet import normalize_nucleotides, reverse_complement

# Average masses as Biopython uses them: water from IUPAC atomic weights
# (2 * 1.00794 + 15.9994), HPO3 likewise (1.00794 + 30.973762 + 3 * 15.9994).
WATER = 18.0153
HPO3 = 79.9799

#: The codes that certainly mean G or C, and those that certainly mean A or T. Every
#: other code could be either; it leaves the fraction. ``core.analysis.gc`` counts with
#: these same two sets, so the rule lives here alone.
GC_CODES = frozenset("GCS")
AT_CODES = frozenset("ATUW")
# Order in which base counts are listed: the four bases, then the ambiguity codes.
_COUNT_ORDER = "ACGTURYSWKMBDHVN"


class Ends(enum.Enum):
    """The ends of each strand, which decide the terminal groups in the weight."""

    FIVE_PRIME_OH = "five_prime_oh"
    FIVE_PRIME_PHOSPHATE = "five_prime_phosphate"
    CIRCULAR = "circular"


@dataclass(frozen=True, slots=True)
class GcContent:
    """How much of a sequence is certainly G or C.

    ``gc`` counts G, C and S; ``counted`` counts those plus A, T, U and W; ``ignored``
    counts the other codes, which might be either.
    """

    gc: int
    counted: int
    ignored: int

    @property
    def fraction(self) -> float | None:
        """GC as a fraction of the counted bases, or None if no base can be counted."""
        if self.counted == 0:
            return None
        return self.gc / self.counted


@dataclass(frozen=True, slots=True)
class MolecularWeight:
    """A molecular weight in Da (g/mol); a range when the sequence is ambiguous."""

    low: float
    high: float

    @property
    def is_exact(self) -> bool:
        return self.low == self.high

    def __add__(self, other: MolecularWeight) -> MolecularWeight:
        if not isinstance(other, MolecularWeight):
            return NotImplemented
        return MolecularWeight(self.low + other.low, self.high + other.high)


def base_counts(sequence: str) -> dict[str, int]:
    """Count each code of a nucleotide sequence.

    The result always lists A, C and G, then T, or U for RNA, followed by every
    ambiguity code that occurs, in the order R Y S W K M B D H V N.

    Raises:
        ValueError: if the sequence is not a nucleotide sequence.
    """
    sequence = normalize_nucleotides(sequence)
    fourth = "U" if "U" in sequence else "T"
    counts = {}
    for code in _COUNT_ORDER:
        count = sequence.count(code)
        if count or code in "ACG" or code == fourth:
            counts[code] = count
    return counts


def gc_content(sequence: str) -> GcContent:
    """The GC content of a nucleotide sequence; see the module docstring for the rules.

    Raises:
        ValueError: if the sequence is not a nucleotide sequence.
    """
    sequence = normalize_nucleotides(sequence)
    gc = sum(sequence.count(code) for code in GC_CODES)
    counted = gc + sum(sequence.count(code) for code in AT_CODES)
    return GcContent(gc=gc, counted=counted, ignored=len(sequence) - counted)


def dna_molecular_weight(
    sequence: str,
    *,
    ends: Ends | str = Ends.FIVE_PRIME_OH,
    double_stranded: bool = False,
    rna: bool | None = None,
) -> MolecularWeight | None:
    """The molecular weight of a nucleic acid; see the module docstring for the model.

    Args:
        sequence: the strand, written 5'->3'. For a double-stranded molecule, the top
            strand; the other strand is its reverse complement.
        ends: the ends of each strand, an :class:`Ends` or its value.
        double_stranded: count both strands.
        rna: use ribonucleotide masses. ``None`` means RNA when the sequence contains
            U. With ``True``, T is read as U, as GenBank writes RNA with T.

    Returns:
        The weight, or None for an empty sequence.

    Raises:
        ValueError: if the sequence is not a nucleotide sequence, if it contains U but
            ``rna`` is False, or if ``ends`` is unknown.
    """
    ends = Ends(ends)
    sequence = normalize_nucleotides(sequence)
    if not sequence:
        return None
    if rna is None:
        rna = "U" in sequence
    if rna:
        sequence = sequence.replace("T", "U")
    elif "U" in sequence:
        raise ValueError("sequence contains U but is weighed as DNA")
    weight = _strand_weight(sequence, ends, rna)
    if double_stranded:
        partner = reverse_complement(sequence)
        if rna:  # without a U in the strand, the complement comes out written as DNA
            partner = partner.replace("T", "U")
        weight = weight + _strand_weight(partner, ends, rna)
    return weight


def _strand_weight(sequence: str, ends: Ends, rna: bool) -> MolecularWeight:
    table = ambiguous_rna_weight_ranges if rna else ambiguous_dna_weight_ranges
    low = high = 0.0
    for code in sorted(set(sequence)):
        count = sequence.count(code)
        lightest, heaviest = table[code]
        low += count * lightest
        high += count * heaviest
    length = len(sequence)
    if ends is Ends.CIRCULAR:
        terminal = -length * WATER
    else:
        terminal = -(length - 1) * WATER
        if ends is Ends.FIVE_PRIME_OH:
            terminal -= HPO3
    return MolecularWeight(low + terminal, high + terminal)


def protein_molecular_weight(protein: str) -> float | None:
    """The average molecular weight of a protein in Da.

    A stop (``*``) at the end is left out. Returns None for an empty protein, an internal
    stop, or a residue without a single mass (X, B, Z, J).

    Raises:
        ValueError: if ``protein`` contains something that is no residue code at all.
    """
    protein = protein.upper()
    if protein.endswith("*"):
        protein = protein[:-1]
    unknown = set(protein) - set(protein_weights) - set("XBZJ*")
    if unknown:
        shown = ", ".join(repr(letter) for letter in sorted(unknown))
        raise ValueError(f"not a protein sequence, unexpected symbols: {shown}")
    if not protein or not set(protein) <= set(protein_weights):
        return None
    return sum(protein_weights[residue] for residue in protein) - (len(protein) - 1) * WATER


def pmol_per_ug(molecular_weight: float) -> float:
    """How many pmol one µg of a molecule with this weight (Da) holds: 10^6 / weight."""
    if molecular_weight <= 0:
        raise ValueError(f"a molecular weight must be positive, not {molecular_weight}")
    return 1e6 / molecular_weight
