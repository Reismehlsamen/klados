"""Finding the proteins of a library in a sequence, on the level of the protein.

``detect_features`` compares bases, so a copy of a gene with other codons (codon
optimised, or from another species) is not found. This module translates the sequence
and compares amino acids instead:

1. The six reading frames (of a circular molecule with its start appended, so that a
   gene across the origin is found) are translated and cut at stop codons. A coding
   region has no stop codon in it, so every piece is searched on its own. Pieces too
   short to hold the shortest entry at the minimum coverage are dropped.
2. Every entry is aligned locally (Smith-Waterman, BLOSUM62, gap costs as in BLAST)
   with the pieces, using pyopal. A first pass scores all pieces and keeps those whose
   score could still reach the minimum identity and coverage; a second pass aligns
   those in full.
3. *Identity* and *coverage* mean what they do in ``detect``: the share of alignment
   columns, gaps included, in which the residues match, and the share of the entry that
   takes part in the alignment.
4. A hit runs from the first base of the first aligned codon to the last base of the
   last one. It starts where the alignment starts, not at an ATG, and has no stop codon.
   Where the sequence next to a partial copy happens to resemble the entry, the hit can
   run a few residues past the copy (as in ``detect``); a full-length copy cannot.

Not handled: introns and frameshifts (a gene broken by either is found in pieces, if at
all), genetic codes other than the standard one, entries shorter than
``MIN_ENTRY_RESIDUES`` (short tags are better found by bases, with ``detect_features``).

The hits are ``ProteinDetection`` objects that behave like ``Detection`` where
``detect`` handles them (overlaps, "already annotated", ``annotate``).
"""

from __future__ import annotations

import json
import math
import re
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from functools import cache
from importlib import resources
from typing import Any

from core.analysis.translation import FRAMES, FrameTranslation, translate_frame
from core.annotation.detect import _drop_overlapping, _location, _mark_if_annotated
from core.annotation.library import LibraryError
from core.model import Feature, Location, Qualifier, SequenceRecord, Strand

MIN_ENTRY_RESIDUES = 30
DEFAULT_MIN_IDENTITY = 0.90
DEFAULT_MIN_COVERAGE = 0.90
LOWEST_MIN_IDENTITY = 0.70

FORMAT_TAG = "klados-protein-library"
FORMAT_VERSION = 1

_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
_GAP_OPEN = 11
_GAP_EXTEND = 1
# A hit that passes the minimum identity and coverage scores at least this share of what
# identity times coverage of the entry's own score would give. Only a pre-filter for the
# full alignment; mismatches in BLOSUM62 cost less than matches gain, so it is generous.
_PREFILTER = 0.5


@dataclass(frozen=True, slots=True)
class ProteinEntry:
    """One known protein: a name, an INSDC feature type and the residues."""

    name: str
    sequence: str
    type: str = "CDS"
    qualifiers: tuple[Qualifier, ...] = ()
    source: str = ""

    def __post_init__(self) -> None:
        name = self.name.strip()
        if not name:
            raise LibraryError("a protein entry needs a name")
        sequence = "".join(self.sequence.split()).upper()
        if len(sequence) < MIN_ENTRY_RESIDUES:
            raise LibraryError(
                f"{name}: protein entries need at least {MIN_ENTRY_RESIDUES} residues, "
                f"got {len(sequence)}"
            )
        if not set(sequence) <= _AMINO_ACIDS:
            raise LibraryError(f"{name}: not a protein sequence")
        object.__setattr__(self, "name", name)
        object.__setattr__(self, "sequence", sequence)

    def __len__(self) -> int:
        return len(self.sequence)


@dataclass(frozen=True, slots=True)
class ProteinLibrary:
    """Named proteins; ``attribution`` says whose data they are and under which licence."""

    name: str
    entries: tuple[ProteinEntry, ...]
    attribution: str = ""


@dataclass(frozen=True, slots=True)
class ProteinDetection:
    """One place where a protein of a library was found."""

    library: str
    entry: ProteinEntry
    location: Location
    identity: float
    coverage: float
    already_annotated: bool = False

    @property
    def is_exact(self) -> bool:
        return self.identity == 1.0 and self.coverage == 1.0

    @property
    def score(self) -> float:
        return self.identity * self.coverage

    def to_feature(self) -> Feature:
        """The feature to add: the entry's name as label, then its qualifiers."""
        qualifiers = [Qualifier("label", self.entry.name)]
        qualifiers.extend(q for q in self.entry.qualifiers if q.key != "label")
        if not self.is_exact:
            covered = round(self.coverage * len(self.entry))
            qualifiers.append(
                Qualifier(
                    "note",
                    f"{self.identity:.1%} identical at protein level to library entry "
                    f"{self.entry.name} ({self.library}) over {covered} of "
                    f"{len(self.entry)} residues",
                )
            )
        return Feature(self.entry.type, self.location, tuple(qualifiers))


def library_from_json(text: str, origin: str) -> ProteinLibrary:
    """Read a protein library from its JSON text; ``origin`` names it in error messages."""
    try:
        data: dict[str, Any] = json.loads(text)
        if data["format"] != FORMAT_TAG or data["version"] != FORMAT_VERSION:
            raise LibraryError(f"{origin}: not a {FORMAT_TAG} version {FORMAT_VERSION} file")
        entries = tuple(
            ProteinEntry(
                item["name"],
                item["sequence"],
                item.get("type", "CDS"),
                tuple(Qualifier(key, value) for key, value in item.get("qualifiers", [])),
                item.get("source", ""),
            )
            for item in data["entries"]
        )
        return ProteinLibrary(data["name"], entries, data.get("attribution", ""))
    except (KeyError, TypeError, ValueError) as exc:
        if isinstance(exc, LibraryError):
            raise
        raise LibraryError(f"{origin}: {exc!r}") from exc


@cache
def standard_proteins() -> ProteinLibrary:
    """The proteins that come with the program; see ``tools/build_protein_library.py``."""
    text = resources.files(__package__).joinpath("data/proteins.json").read_text(encoding="utf-8")
    return library_from_json(text, "standard proteins")


def detect_proteins(
    record: SequenceRecord,
    libraries: Sequence[ProteinLibrary],
    *,
    min_identity: float = DEFAULT_MIN_IDENTITY,
    min_coverage: float = DEFAULT_MIN_COVERAGE,
    cancelled: Callable[[], bool] | None = None,
) -> list[ProteinDetection]:
    """All places where proteins of ``libraries`` are encoded in ``record``.

    Args:
        record: the sequence to annotate; both strands are searched, and across the
            origin if it is circular.
        libraries: the libraries to search with.
        min_identity: lowest identity to report, from ``LOWEST_MIN_IDENTITY`` to 1.
        min_coverage: lowest share of an entry that has to be found, above 0 up to 1.
        cancelled: called between entries; returning true stops the search early and
            returns what was found so far.

    Returns:
        The hits, ordered by position.
    """
    if not LOWEST_MIN_IDENTITY <= min_identity <= 1:
        raise ValueError(
            f"minimum identity must lie between {LOWEST_MIN_IDENTITY} and 1, got {min_identity}"
        )
    if not 0 < min_coverage <= 1:
        raise ValueError(f"minimum coverage must lie above 0 and up to 1, got {min_coverage}")

    target = record.sequence.replace("U", "T")
    length = len(target)
    entries = [(library.name, entry) for library in libraries for entry in library.entries]
    entries = [(name, entry) for name, entry in entries if 3 * len(entry) * min_coverage <= length]
    if not entries:
        return []

    if record.is_circular:
        # Enough of the start appended to find a gene that runs across the origin.
        longest = max(len(entry) for _, entry in entries)
        text = target + target[: min(3 * longest, length) - 1]
    else:
        text = target
    shortest = min(math.ceil(min_coverage * len(entry)) for _, entry in entries)
    pieces = _pieces(text, shortest)
    if not pieces:
        return []

    pyopal, aligner = _aligner()
    alphabet = aligner.scoring_matrix.alphabet
    database = pyopal.Database([residues for _, _, residues in pieces], alphabet)

    hits: dict[tuple, ProteinDetection] = {}
    for library_name, entry in entries:
        if cancelled is not None and cancelled():
            break
        for detection in _search(
            pyopal,
            aligner,
            database,
            pieces,
            length,
            library_name,
            entry,
            min_identity,
            min_coverage,
        ):
            key = (library_name, entry.name, detection.location)
            if key not in hits or hits[key].score < detection.score:
                hits[key] = detection

    kept = _drop_overlapping(list(hits.values()))
    kept = [_mark_if_annotated(detection, record) for detection in kept]
    kept.sort(key=lambda d: (d.location.on_top_strand().segments[0].start, -len(d.entry)))
    return kept


@cache
def _aligner():
    # Imported here so that a missing pyopal only matters when a protein search is made.
    import pyopal

    return pyopal, pyopal.Aligner("BLOSUM62", gap_open=_GAP_OPEN, gap_extend=_GAP_EXTEND)


_UNKNOWN_RESIDUE = re.compile("[^ACDEFGHIKLMNPQRSTVWYBZX]")


def _pieces(text: str, shortest: int) -> list[tuple[FrameTranslation, int, str]]:
    """The stretches between stop codons in all six frames, as (frame, first residue, residues)."""
    pieces = []
    for frame in FRAMES:
        translation = translate_frame(text, frame)
        first = 0
        for part in translation.protein.split("*"):
            if len(part) >= shortest:
                pieces.append((translation, first, _UNKNOWN_RESIDUE.sub("X", part)))
            first += len(part) + 1
    return pieces


def _search(
    pyopal,
    aligner,
    database,
    pieces: list[tuple[FrameTranslation, int, str]],
    length: int,
    library_name: str,
    entry: ProteinEntry,
    min_identity: float,
    min_coverage: float,
) -> list[ProteinDetection]:
    alphabet = aligner.scoring_matrix.alphabet
    own = next(
        iter(aligner.align(entry.sequence, pyopal.Database([entry.sequence], alphabet)))
    ).score
    floor = _PREFILTER * min_identity * min_coverage * own
    candidates = [
        hit.target_index for hit in aligner.align(entry.sequence, database) if hit.score >= floor
    ]
    if not candidates:
        return []
    subset = pyopal.Database([pieces[index][2] for index in candidates], alphabet)

    found = []
    for hit in aligner.align(entry.sequence, subset, mode="full"):
        columns = hit.alignment
        identity = columns.count("M") / len(columns)
        coverage = (hit.query_end - hit.query_start + 1) / len(entry)
        # Compare with a little slack, so that 19 of 20 residues count as 95 %.
        if identity + 1e-9 < min_identity or coverage + 1e-9 < min_coverage:
            continue
        translation, first, _ = pieces[candidates[hit.target_index]]
        a = translation.codon_start(first + hit.target_start)
        b = translation.codon_start(first + hit.target_end)
        if translation.frame > 0:
            start, end, strand = a, b + 3, Strand.FORWARD
        else:
            start, end, strand = b, a + 3, Strand.REVERSE
        location = _location(start, end, length, strand)
        if location is not None:
            found.append(ProteinDetection(library_name, entry, location, identity, coverage))
    return found
