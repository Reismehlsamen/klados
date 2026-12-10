"""Nucleotide alphabets and strand arithmetic.

Sequences are stored upper-case throughout the model. IUPAC ambiguity codes are allowed,
gaps and other symbols are not.
"""

from __future__ import annotations

from types import MappingProxyType
from typing import Final

# The bases each IUPAC code of a DNA sequence stands for. The one table of its kind:
# search, restriction sites and methylation all compare codes through it.
IUPAC_BASES: Final = MappingProxyType(
    {
        "A": "A",
        "C": "C",
        "G": "G",
        "T": "T",
        "R": "AG",
        "Y": "CT",
        "S": "CG",
        "W": "AT",
        "K": "GT",
        "M": "AC",
        "B": "CGT",
        "D": "AGT",
        "H": "ACT",
        "V": "ACG",
        "N": "ACGT",
    }
)
IUPAC_DNA: Final = frozenset(IUPAC_BASES)
IUPAC_RNA: Final = frozenset("ACGURYSWKMBDHVN")
_NUCLEOTIDES: Final = IUPAC_DNA | IUPAC_RNA

# A<->T, C<->G, R<->Y, K<->M, B<->V, D<->H; S, W and N are their own complements.
_DNA_COMPLEMENT: Final = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
_RNA_COMPLEMENT: Final = str.maketrans("ACGURYSWKMBDHVN", "UGCAYRSWMKVHDBN")


def normalize_nucleotides(sequence: str) -> str:
    """Return ``sequence`` upper-cased, after checking that it is a nucleotide sequence.

    Raises:
        ValueError: if the sequence contains anything but IUPAC nucleotide codes, or
            mixes T and U.
    """
    normalized = sequence.upper()
    letters = set(normalized)
    invalid = letters - _NUCLEOTIDES
    if invalid:
        shown = ", ".join(repr(letter) for letter in sorted(invalid))
        raise ValueError(f"not a nucleotide sequence, unexpected symbols: {shown}")
    if "T" in letters and "U" in letters:
        raise ValueError("sequence mixes T and U")
    return normalized


def parse_bases(text: str) -> str:
    """Turn typed or pasted text into a sequence.

    Blanks, line breaks and digits are dropped, so that text copied from a numbered
    listing such as a GenBank file can be pasted as it is.

    Raises:
        ValueError: if anything else than nucleotide codes is left.
    """
    return normalize_nucleotides("".join(c for c in text if not (c.isspace() or c.isdigit())))


def complement(sequence: str, *, rna: bool = False) -> str:
    """Return the complementary strand in the same left-to-right order (not reversed).

    This is the bottom strand as it is drawn under the top strand, read 3'->5'.
    RNA stays RNA (U), DNA stays DNA (T). ``rna`` says which it is when the sequence
    itself has neither T nor U (``GCA``).
    """
    normalized = normalize_nucleotides(sequence)
    is_rna = "U" in normalized or (rna and "T" not in normalized)
    return normalized.translate(_RNA_COMPLEMENT if is_rna else _DNA_COMPLEMENT)


def reverse_complement(sequence: str, *, rna: bool = False) -> str:
    """Return the reverse complement, keeping RNA as RNA (U) and DNA as DNA (T)."""
    return complement(sequence, rna=rna)[::-1]
