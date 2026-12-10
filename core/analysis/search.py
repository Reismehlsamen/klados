"""Finding a pattern in a sequence, with IUPAC codes and mismatches.

How codes are compared: a base of the sequence matches a code of the pattern if every
base it can stand for is allowed by the pattern. ``N`` in the pattern therefore matches
anything, but ``N`` in the sequence matches only ``N`` in the pattern: an unknown base is
never reported as a hit for a specific one. ``U`` counts as ``T``.

Mismatches are substitutions only; insertions and deletions are not considered.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

from core.model.alphabet import IUPAC_BASES, normalize_nucleotides, reverse_complement
from core.model.feature import Feature
from core.model.location import Location, Segment, Strand

# For every code of a pattern, the codes of a sequence that are sure to match it.
MATCHED_BY = {
    code: frozenset(other for other, bases in IUPAC_BASES.items() if set(bases) <= set(allowed))
    for code, allowed in IUPAC_BASES.items()
}


@dataclass(frozen=True, slots=True)
class Match:
    """One place where the pattern was found.

    The location is on the forward strand if the pattern reads along the top strand,
    and on the reverse strand if it reads along the bottom strand.
    """

    location: Location
    mismatches: int


def find_matches(
    sequence: str,
    pattern: str,
    *,
    circular: bool = False,
    max_mismatches: int = 0,
    both_strands: bool = True,
) -> list[Match]:
    """All places where ``pattern`` occurs in ``sequence``.

    Args:
        sequence: the sequence to search, written 5'->3'.
        pattern: what to look for, written 5'->3'; may contain IUPAC codes.
        circular: also report matches that run across the origin.
        max_mismatches: how many positions may differ.
        both_strands: also look for the pattern on the bottom strand. A pattern that
            reads the same on both strands is reported once, on the forward strand.

    Returns:
        The matches, ordered by position; at the same position the forward strand first.

    Raises:
        ValueError: if the pattern is not a nucleotide sequence.
    """
    pattern = normalize_nucleotides("".join(pattern.split())).replace("U", "T")
    text = sequence.upper().replace("U", "T")
    length = len(text)
    size = len(pattern)
    if size == 0 or size > length:
        return []

    searches = [(pattern, Strand.FORWARD)]
    if both_strands:
        on_bottom_strand = reverse_complement(pattern)
        if on_bottom_strand != pattern:
            searches.append((on_bottom_strand, Strand.REVERSE))

    if circular:
        text += text[: size - 1]
        starts = length
    else:
        starts = length - size + 1

    found = []
    for strand_order, (wanted, strand) in enumerate(searches):
        for start, mismatches in _scan(text, starts, wanted, max_mismatches):
            end = start + size
            if end <= length:
                location = Location.simple(start, end)
            else:
                location = Location((Segment(start, length), Segment(0, end - length)))
            found.append((start, strand_order, Match(location.on_strand(strand), mismatches)))
    found.sort(key=lambda item: item[:2])
    return [match for _, _, match in found]


def _scan(text: str, starts: int, pattern: str, max_mismatches: int):
    """Yield ``(start, mismatches)`` for every window of ``text`` that matches."""
    allowed = [MATCHED_BY[code] for code in pattern]
    for start in range(starts):
        mismatches = 0
        for offset, accepted in enumerate(allowed):
            if text[start + offset] not in accepted:
                mismatches += 1
                if mismatches > max_mismatches:
                    break
        else:
            yield start, mismatches


# Qualifiers that name a feature, searched by find_features.
NAME_QUALIFIERS = (
    "label",
    "gene",
    "product",
    "note",
    "locus_tag",
    "standard_name",
    "name",
    "allele",
)


def find_features(features: Sequence[Feature], text: str) -> list[int]:
    """Indices of the features whose name contains ``text``, in file order.

    A name is the label shown for the feature or the value of one of
    ``NAME_QUALIFIERS``; the comparison ignores case. A feature also matches when the
    text is exactly its type (``CDS``, ``promoter``). ``source`` features, which only
    describe the whole record, are never found.
    """
    needle = text.strip().casefold()
    if not needle:
        return []
    hits = []
    for index, feature in enumerate(features):
        if feature.type == "source":
            continue
        names = [feature.label]
        names += [q.value for q in feature.qualifiers if q.key in NAME_QUALIFIERS]
        if needle == feature.type.casefold() or any(needle in n.casefold() for n in names):
            hits.append(index)
    return hits
