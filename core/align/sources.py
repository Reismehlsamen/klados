"""What can be aligned: a record, a stretch of it, a feature (its bases or its protein), a
sequence from a file, a sequence typed or pasted.

An :class:`AlignSource` is a name, the letters, whether they are DNA or protein, and, if
they come from a record, where: ``origin`` lets the window turn a stretch of the alignment
back into bases of that record, so that a click selects them in the map and the sequence
view. Sources from files and from text have no origin.

Rules:

- A **feature** is read as the record reads it (``SequenceRecord.extract``): along its
  location, across the origin and on the reverse strand. Its **protein** is the translation
  of ``translate_feature`` (``/codon_start``, ``/transl_table``); a stop codon at the very
  end is left off, since it is not a residue another protein would have. A residue maps to
  its three bases.
- **Text** is FASTA (one source per ``>`` line) or bare letters. Blanks, digits and line
  breaks are dropped, a ``*`` at the very end of a protein as well; a ``-`` or ``.`` is
  dropped with a note, because the sequence is meant to be aligned afresh. DNA or protein is
  guessed from the letters (``guess_kind``), and is up to the user to change.
- A **file** is read as any sequence file (GenBank, FASTA, EMBL, SnapGene); a FASTA file the
  readers refuse because it holds proteins is read here as protein.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from pathlib import Path

from core.align.pairwise import PairwiseAlignment, SequenceKind, guess_kind
from core.analysis.translation import translate_feature
from core.io import SequenceFileError, read_file
from core.model import Feature, Location, SequenceRecord, Strand, reverse_complement
from core.model.location import Segment


@dataclass(frozen=True, slots=True)
class SourceOrigin:
    """Where the letters of a source come from.

    ``pieces`` are the stretches of the record the bases lie on, in the order the source
    reads them (a feature on the reverse strand has its pieces from the highest
    coordinates down, each with ``strand`` REVERSE). ``unit`` is the number of bases per
    letter (3 for a protein) and ``offset`` the bases before the first letter (the
    ``/codon_start`` shift).
    """

    record: SequenceRecord
    pieces: tuple[Segment, ...]
    unit: int = 1
    offset: int = 0

    def locate(self, start: int, end: int) -> Location | None:
        """The bases of the record behind the letters ``start`` up to ``end`` (0-based), as a
        stretch of the top strand; ``None`` if there are none."""
        low = self.offset + self.unit * start
        high = self.offset + self.unit * end
        found: list[Segment] = []
        done = 0
        for piece in self.pieces:
            first, last = max(low, done), min(high, done + piece.length)
            if first < last:
                if piece.strand is Strand.REVERSE:
                    pair = (piece.end - (last - done), piece.end - (first - done))
                else:
                    pair = (piece.start + (first - done), piece.start + (last - done))
                found.append(Segment(pair[0], pair[1], piece.strand))
            done += piece.length
        if not found:
            return None
        return Location(tuple(found)).on_top_strand()


@dataclass(frozen=True, slots=True)
class AlignSource:
    """Letters to align, with their name and kind.

    ``circular`` marks a whole circular molecule. ``rotation`` and ``reverse`` say how
    ``sequence`` was turned from the letters as they came (``original``): started at
    ``rotation``, then reverse-complemented with ``reverse`` (``oriented``). Positions shown
    to the user and the bases a click selects are those of the original.
    """

    name: str
    sequence: str
    kind: SequenceKind
    origin: SourceOrigin | None = None
    circular: bool = False
    rotation: int = 0
    reverse: bool = False

    def __len__(self) -> int:
        return len(self.sequence)

    @property
    def is_turned(self) -> bool:
        return bool(self.rotation) or self.reverse

    @property
    def original(self) -> str:
        """The letters as they came, before any rotation or reverse complement."""
        if not self.is_turned:
            return self.sequence
        rotated = reverse_complement(self.sequence) if self.reverse else self.sequence
        cut = len(rotated) - self.rotation
        return rotated[cut:] + rotated[:cut]

    def oriented(self, rotation: int, reverse: bool) -> AlignSource:
        """The same letters started at ``rotation`` of the original and, with ``reverse``,
        reverse-complemented. Only for DNA; a rotation only for circles."""
        if self.kind is not SequenceKind.DNA:
            raise ValueError("only DNA can be turned onto the other strand")
        original = self.original
        rotation %= max(len(original), 1)
        letters = original[rotation:] + original[:rotation]
        if reverse:
            letters = reverse_complement(letters)
        return replace(self, sequence=letters, rotation=rotation, reverse=reverse)

    def original_index(self, index: int) -> int:
        """The position in the original of a letter of ``sequence``."""
        length = len(self.sequence)
        if self.reverse:
            index = length - 1 - index
        return (index + self.rotation) % length if length else index

    def original_ranges(self, start: int, end: int) -> list[tuple[int, int]]:
        """The letters ``start`` up to ``end`` of ``sequence`` as stretches of the original,
        in the order they are read there (two across the original's end)."""
        length = len(self.sequence)
        if end <= start or not length:
            return []
        if self.reverse:
            start, end = length - end, length - start
        start += self.rotation
        end += self.rotation
        if end <= length:
            return [(start, end)]
        if start >= length:
            return [(start - length, end - length)]
        return [(start, length), (0, end - length)]

    def locate(self, start: int, end: int) -> Location | None:
        """The bases of the record behind the letters ``start`` up to ``end``, as a stretch
        of its top strand; ``None`` without an origin or bases."""
        if self.origin is None:
            return None
        segments: list[Segment] = []
        for low, high in self.original_ranges(start, end):
            location = self.origin.locate(low, high)
            if location is not None:
                segments.extend(location.segments)
        if not segments:
            return None
        if self.reverse and self.origin.pieces[0].strand is Strand.FORWARD:
            # Read on the other strand: the stretches follow each other the other way.
            segments.reverse()
        merged = [segments[0]]
        for segment in segments[1:]:
            if segment.start == merged[-1].end:
                merged[-1] = Segment(merged[-1].start, segment.end)
            else:
                merged.append(segment)
        return Location(tuple(merged))

    def is_part_of(self, record: SequenceRecord | None) -> bool:
        """Whether the letters come from a record with the sequence of ``record``."""
        return (
            self.origin is not None
            and record is not None
            and self.origin.record.sequence == record.sequence
        )


@dataclass(frozen=True, slots=True)
class PairwiseRun:
    """An alignment and the two sources as they were aligned (the second possibly turned
    onto the first), with notes to show."""

    alignment: PairwiseAlignment
    first: AlignSource
    second: AlignSource
    notes: tuple[str, ...] = ()


def source_from_record(record: SequenceRecord) -> AlignSource:
    pieces = (Segment(0, len(record)),)
    return AlignSource(
        record.name,
        record.sequence,
        SequenceKind.DNA,
        SourceOrigin(record, pieces),
        circular=record.is_circular,
    )


def source_from_location(
    record: SequenceRecord, location: Location, name: str | None = None
) -> AlignSource:
    """The bases a location covers, read 5'->3' along it."""
    label = name or f"{record.name} {location.to_insdc()}"
    return AlignSource(
        label,
        record.extract(location),
        SequenceKind.DNA,
        SourceOrigin(record, location.segments),
    )


def source_from_feature(
    record: SequenceRecord, feature: Feature, *, protein: bool = False
) -> AlignSource:
    """The bases of a feature, or with ``protein`` the protein they code for.

    Raises:
        ValueError: if the feature lies outside the record, or has no protein to give.
    """
    if not protein:
        return source_from_location(record, feature.location, f"{record.name}: {feature.label}")
    translation = translate_feature(record, feature)
    letters = translation.protein
    if letters.endswith("*"):
        letters = letters[:-1]
    if not letters:
        raise ValueError(f"{feature.label} has no protein to align")
    return AlignSource(
        f"{record.name}: {feature.label} (protein)",
        letters,
        SequenceKind.PROTEIN,
        SourceOrigin(record, feature.location.segments, unit=3, offset=translation.codon_start - 1),
    )


# ---------------------------------------------------------------------- text and files


def sources_from_text(
    text: str, default_name: str = "sequence"
) -> tuple[list[AlignSource], list[str]]:
    """The sequences in typed or pasted text, and notes about what was dropped.

    Raises:
        ValueError: if there is no sequence in the text.
    """
    entries: list[tuple[str, list[str]]] = []
    for line in text.splitlines():
        stripped = line.strip()
        if stripped.startswith(">"):
            entries.append((stripped[1:].strip() or default_name, []))
        elif stripped:
            if not entries:
                entries.append((default_name, []))
            entries[-1][1].append(stripped)
    sources: list[AlignSource] = []
    notes: list[str] = []
    for name, lines in entries:
        letters = "".join(c for c in "".join(lines) if not (c.isspace() or c.isdigit()))
        gaps = sum(1 for c in letters if c in "-.")
        if gaps:
            letters = letters.replace("-", "").replace(".", "")
            notes.append(f"{name}: {gaps} gap characters were dropped")
        letters = letters.upper().removesuffix("*")
        if not letters:
            continue
        if not all(c.isalpha() or c == "*" for c in letters):
            odd = sorted({c for c in letters if not (c.isalpha() or c == "*")})
            raise ValueError(f"{name}: unexpected " + ", ".join(repr(c) for c in odd))
        sources.append(AlignSource(name, letters, guess_kind(letters)))
    if not sources:
        raise ValueError("there is no sequence in the text")
    return sources, notes


def sources_from_file(path: Path) -> tuple[list[AlignSource], list[str]]:
    """The sequences of a file, and the warnings from reading it.

    Raises:
        SequenceFileError: if the file cannot be read or holds no sequence.
    """
    path = Path(path)
    try:
        result = read_file(path)
    except SequenceFileError as error:
        # The readers take nucleotides only; a FASTA file of proteins is read here.
        try:
            text = path.read_text(encoding="utf-8-sig")
        except (OSError, UnicodeDecodeError):
            raise error from None
        if not text.lstrip().startswith(">"):
            raise error from None
        try:
            return sources_from_text(text, path.stem)
        except ValueError:
            raise error from None
    # A record of a file is not the record the window shows, even with the same bases:
    # its sources have no origin.
    sources = [
        AlignSource(record.name, record.sequence, SequenceKind.DNA, circular=record.is_circular)
        for record in result.records
    ]
    return sources, list(result.warnings)
