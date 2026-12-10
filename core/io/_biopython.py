"""Conversion between the model and Biopython's ``SeqRecord``.

Biopython does the actual parsing and formatting of the file formats. This module is the
only place that knows both representations, so the rest of the program never handles a
``SeqRecord``.

Header fields without a counterpart in :class:`core.model.Metadata` are not carried
over. GenBank structured comments, which Biopython takes out of the comment, are put back
by ``core.io.reader`` from the text of the file.
"""

from __future__ import annotations

import datetime
import re
import warnings
from collections.abc import Callable

from Bio.Seq import Seq, UndefinedSequenceError
from Bio.SeqFeature import (
    AfterPosition,
    BeforePosition,
    CompoundLocation,
    ExactPosition,
    SeqFeature,
    SimpleLocation,
    UnknownPosition,
)
from Bio.SeqFeature import Location as BioLocation
from Bio.SeqFeature import Reference as BioReference
from Bio.SeqRecord import SeqRecord

from core.io.formats import SequenceFileError
from core.messages import Message
from core.model import (
    IUPAC_DNA,
    IUPAC_RNA,
    Feature,
    HistoryEntry,
    JoinOperator,
    Location,
    Metadata,
    Qualifier,
    Reference,
    Segment,
    SequenceRecord,
    Strand,
    Topology,
    normalize_nucleotides,
)

# GenBank dates use English month abbreviations whatever the locale of the machine, so
# strftime("%b") must not be used here: on a German Windows it yields "Mrz" or "Okt".
_MONTHS = ("JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC")
_DATE_PATTERN = re.compile(r"(\d{1,2})-([A-Za-z]{3})-(\d{4})")

_PLACEHOLDERS = frozenset({"", ".", "<unknown name>", "<unknown id>", "<unknown description>"})
_AMINO_ACID_LETTERS = frozenset("ABCDEFGHIKLMNPQRSTUVWXYZ*")
# Letters that occur in proteins but are no nucleotide code. Only these make a sequence
# look like a protein; ACGT, IUPAC codes and a stray "*" do not.
_PROTEIN_ONLY_LETTERS = _AMINO_ACID_LETTERS - IUPAC_DNA - IUPAC_RNA - {"*"}
_ALIGNMENT_GAPS = frozenset("-.")
# What Biopython writes into the LOCUS line when a record has no division.
_UNKNOWN_DIVISION = "UNK"

Warn = Callable[[str], None]


class _UnsupportedLocationError(Exception):
    """A feature location that the model cannot represent."""


# --------------------------------------------------------------------------- reading


def record_from_bases(
    bases: str,
    *,
    name: str,
    warn: Warn,
    history: tuple[HistoryEntry, ...] = (),
) -> SequenceRecord:
    """A linear DNA record of bare base calls (the bases of a chromatogram) named ``name``,
    built the way every other record is, so that checks are the same. A chromatogram's
    record is named after its file, like the tab that shows it; the sample name stays
    with the read in the sequencing window."""
    bio = SeqRecord(Seq(bases), id=name, name=name, description="")
    bio.annotations["molecule_type"] = "DNA"
    return record_from_biopython(
        bio,
        fallback_name=name,
        warn=warn,
        description_includes_id=False,
        clean_sequence_text=False,
        history=history,
    )


def record_from_biopython(
    bio: SeqRecord,
    *,
    fallback_name: str,
    warn: Warn,
    description_includes_id: bool = False,
    clean_sequence_text: bool = False,
    history: tuple[HistoryEntry, ...] = (),
) -> SequenceRecord:
    """Build a model record from a parsed Biopython record.

    Args:
        bio: the parsed record.
        fallback_name: name to use if the file does not provide one.
        warn: called with a message for everything that could not be carried over.
        description_includes_id: FASTA puts the identifier at the start of the
            description; set this to strip it.
        clean_sequence_text: for formats whose sequence is free text (FASTA, plain
            sequence): drop blanks, position numbers and alignment gaps instead of
            rejecting the record. Removed numbers and gaps are reported through ``warn``.
        history: provenance to attach to the record.

    Raises:
        SequenceFileError: if the record has no usable nucleotide sequence.
    """
    name = _clean(bio.name) or _clean(bio.id) or fallback_name

    try:
        raw_sequence = str(bio.seq)
    except UndefinedSequenceError as exc:
        raise SequenceFileError(f"Record {name!r} contains no sequence data.") from exc
    except UnicodeDecodeError:
        # Biopython holds the text as UTF-8 bytes but reads them back as ASCII; a
        # no-break space pasted from Word is then dropped below, an "ü" reported.
        raw_sequence = bytes(bio.seq).decode("utf-8", errors="replace")
    if clean_sequence_text:
        raw_sequence = _clean_sequence_text(raw_sequence, name, warn)

    molecule_type = bio.annotations.get("molecule_type")
    if molecule_type is None:
        # Formats without a header (FASTA) do not say what the molecule is.
        molecule_type = "RNA" if "U" in raw_sequence.upper() else "DNA"
    if "protein" in molecule_type.lower():
        raise SequenceFileError(
            f"Record {name!r} is a protein sequence; only DNA and RNA are supported so far."
        )
    try:
        sequence = normalize_nucleotides(raw_sequence)
    except ValueError as exc:
        letters = set(raw_sequence.upper())
        hint = ""
        if letters <= _AMINO_ACID_LETTERS and letters & _PROTEIN_ONLY_LETTERS:
            hint = " It looks like a protein sequence; only DNA and RNA are supported so far."
        elif {"T", "U"} <= letters <= IUPAC_DNA | IUPAC_RNA:
            hint = " Use T for DNA or U for RNA, not both."
        raise SequenceFileError(f"Record {name!r}: {exc}.{hint}") from exc

    description = _clean(bio.description)
    if description_includes_id and bio.id:
        description = description.removeprefix(bio.id).strip()

    features = []
    for bio_feature in bio.features:
        feature = _feature_from_biopython(bio_feature, len(sequence), name, warn)
        if feature is not None:
            features.append(feature)

    topology = (
        Topology.CIRCULAR if bio.annotations.get("topology") == "circular" else Topology.LINEAR
    )
    try:
        return SequenceRecord(
            name=name,
            sequence=sequence,
            topology=topology,
            molecule_type=molecule_type,
            features=tuple(features),
            description=description,
            metadata=_metadata_from_biopython(bio, name, warn),
            history=history,
        )
    except ValueError as exc:
        raise SequenceFileError(f"Record {name!r}: {exc}.") from exc


def _clean_sequence_text(text: str, name: str, warn: Warn) -> str:
    """Drop what is layout rather than sequence: blanks, position numbers, gaps."""
    text = "".join(character for character in text if not character.isspace())
    if any(character.isdigit() for character in text):
        text = "".join(character for character in text if not character.isdigit())
        warn(Message("io.position_numbers_removed", record=name))
    gaps = sum(text.count(gap) for gap in _ALIGNMENT_GAPS)
    if gaps:
        text = "".join(character for character in text if character not in _ALIGNMENT_GAPS)
        warn(Message("io.alignment_gaps_removed", record=name, gaps=gaps))
    return text


def _feature_from_biopython(
    bio_feature: SeqFeature, sequence_length: int, record_name: str, warn: Warn
) -> Feature | None:
    """Convert one feature; returns ``None`` (after warning) if it cannot be represented."""
    feature_type = bio_feature.type or "misc_feature"
    qualifiers = _qualifiers_from_biopython(bio_feature.qualifiers)
    described = _describe_feature(feature_type, qualifiers)

    def skip(reason: str) -> None:
        warn(Message("io.feature_skipped", record=record_name, feature=described, reason=reason))

    if bio_feature.location is None:
        skip(Message("io.location_unreadable"))
        return None
    try:
        location, simplified = _location_from_biopython(bio_feature.location)
    except _UnsupportedLocationError as exc:
        skip(str(exc))
        return None
    if location.end > sequence_length:
        skip(Message("io.location_outside", location=location.to_insdc(), length=sequence_length))
        return None
    if simplified:
        warn(
            Message(
                "io.position_simplified",
                record=record_name,
                feature=described,
                location=location.to_insdc(),
            )
        )
    return Feature(feature_type, location, qualifiers)


def _describe_feature(feature_type: str, qualifiers: tuple[Qualifier, ...]) -> str:
    for qualifier in qualifiers:
        if qualifier.key in ("label", "gene", "product") and qualifier.value:
            return f"{feature_type} feature {qualifier.value!r}"
    return f"{feature_type} feature"


def _qualifiers_from_biopython(bio_qualifiers: dict) -> tuple[Qualifier, ...]:
    qualifiers = []
    for key, values in bio_qualifiers.items():
        if not isinstance(values, (list, tuple)):
            values = [values]
        for value in values:
            # SnapGene files yield integers; value-less flags come as "" or None.
            qualifiers.append(Qualifier(str(key), "" if value is None else str(value)))
    return tuple(qualifiers)


def _location_from_biopython(bio_location) -> tuple[Location, bool]:
    """Returns the location and whether an approximate position had to be simplified."""
    segments = []
    simplified = False
    for part in bio_location.parts:
        if part.ref is not None:
            raise _UnsupportedLocationError(f"it refers to another sequence ({part.ref})")
        start, fuzzy_start, start_simplified = _position(part.start, is_start=True)
        end, fuzzy_end, end_simplified = _position(part.end, is_start=False)
        simplified = simplified or start_simplified or end_simplified
        if end < start:
            raise _UnsupportedLocationError("its end lies before its start")
        strand = Strand.REVERSE if part.strand == -1 else Strand.FORWARD
        segments.append(Segment(start, end, strand, fuzzy_start, fuzzy_end))
    operator = JoinOperator.JOIN
    if getattr(bio_location, "operator", "join") == "order":
        operator = JoinOperator.ORDER
    return Location(tuple(segments), operator), simplified


_DASH_RANGE = re.compile(r"(\d+)\s*-\s*(\d+)")


def parse_location(text: str, length: int, *, circular: bool = False) -> Location:
    """Read a location typed in GenBank notation, such as ``complement(51..80)``.

    Also accepts ``11-40`` for ``11..40`` and, on circular molecules, ``111..10`` for a
    stretch that runs across the origin.

    Raises:
        ValueError: with a message fit to show to users, if the text is not a location
            or the location does not lie on a sequence of ``length`` bases.
    """
    cleaned = "".join(text.split())
    if not cleaned:
        raise ValueError("Enter a location, for example 11..40.")
    cleaned = _DASH_RANGE.sub(r"\1..\2", cleaned)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            bio_location = BioLocation.fromstring(cleaned, length, circular)
        location, simplified = _location_from_biopython(bio_location)
    except (ValueError, _UnsupportedLocationError) as exc:
        raise ValueError(f"{text.strip()!r} is not a valid location, for example 11..40.") from exc
    if simplified:
        raise ValueError(f"{text.strip()!r} contains an approximate position.")
    if location.end > length:
        raise ValueError(f"{location.to_insdc()} lies outside the sequence ({length} bases).")
    return location


def _position(position, *, is_start: bool) -> tuple[int, bool, bool]:
    """Returns ``(coordinate, is_open_ended, was_simplified)``."""
    if isinstance(position, UnknownPosition):
        raise _UnsupportedLocationError("one of its positions is unknown")
    value = int(position)
    if value < 0:
        raise _UnsupportedLocationError("one of its positions is negative")
    if isinstance(position, ExactPosition):
        return value, False, False
    if is_start and isinstance(position, BeforePosition):
        return value, True, False
    if not is_start and isinstance(position, AfterPosition):
        return value, True, False
    # Within, one-of and misplaced before/after positions: keep the coordinate only.
    return value, False, True


def _metadata_from_biopython(bio: SeqRecord, record_name: str, warn: Warn) -> Metadata:
    annotations = bio.annotations

    accessions = annotations.get("accessions") or []
    accession = _clean(accessions[0]) if accessions else ""
    version = annotations.get("sequence_version")

    comment = annotations.get("comment", "")
    if isinstance(comment, (list, tuple)):
        comment = "\n".join(str(line) for line in comment)

    division = _clean(annotations.get("data_file_division"))
    if division == _UNKNOWN_DIVISION:
        division = ""

    return Metadata(
        accession=accession,
        version=version if isinstance(version, int) else None,
        keywords=_clean_list(annotations.get("keywords")),
        source=_clean(annotations.get("source")),
        organism=_clean(annotations.get("organism")),
        taxonomy=_clean_list(annotations.get("taxonomy")),
        division=division,
        date=_parse_date(annotations.get("date"), record_name, warn),
        comment=str(comment).strip(),
        references=tuple(
            _reference_from_biopython(ref)
            for ref in annotations.get("references", [])
            if isinstance(ref, BioReference)
        ),
        db_xrefs=_clean_list(bio.dbxrefs),
    )


def _reference_from_biopython(ref: BioReference) -> Reference:
    spans = []
    for location in ref.location or []:
        try:
            spans.append((int(location.start), int(location.end)))
        except (TypeError, ValueError):
            continue
    return Reference(
        authors=ref.authors or "",
        title=ref.title or "",
        journal=ref.journal or "",
        consortium=ref.consrtm or "",
        pubmed_id=ref.pubmed_id or "",
        medline_id=ref.medline_id or "",
        comment=ref.comment or "",
        spans=tuple(spans),
    )


def _parse_date(value, record_name: str, warn: Warn) -> datetime.date | None:
    if isinstance(value, list) and len(value) == 1:
        value = value[0]
    if value is None or value == "":
        return None
    if isinstance(value, datetime.datetime):
        return value.date()
    if isinstance(value, datetime.date):
        return value
    match = _DATE_PATTERN.match(str(value).strip())
    if match:
        day, month, year = match.groups()
        try:
            return datetime.date(int(year), _MONTHS.index(month.upper()) + 1, int(day))
        except ValueError:
            pass
    warn(Message("io.date_dropped", record=record_name, value=value))
    return None


def _clean(value) -> str:
    text = "" if value is None else str(value).strip()
    return "" if text in _PLACEHOLDERS else text


def _clean_list(values) -> tuple[str, ...]:
    if not values:
        return ()
    if isinstance(values, str):
        values = [values]
    return tuple(text for text in (_clean(value) for value in values) if text)


# --------------------------------------------------------------------------- writing


def format_date(date: datetime.date) -> str:
    """A date in GenBank notation, e.g. ``11-NOV-2026``, independent of the locale."""
    return f"{date.day:02d}-{_MONTHS[date.month - 1]}-{date.year:04d}"


def record_to_biopython(record: SequenceRecord, *, name: str) -> SeqRecord:
    """Build a Biopython record for writing.

    Args:
        record: the record to convert.
        name: the name to write; must already be valid for the target format.
    """
    metadata = record.metadata

    if metadata.accession and metadata.version is not None:
        bio_id = f"{metadata.accession}.{metadata.version}"
    else:
        # "." makes Biopython write empty ACCESSION and VERSION lines instead of
        # inventing an accession from the record name.
        bio_id = metadata.accession or "."

    annotations: dict = {
        "molecule_type": record.molecule_type,
        "topology": record.topology.value,
        "date": format_date(metadata.date or datetime.date.today()),
    }
    if metadata.division:
        annotations["data_file_division"] = metadata.division
    if metadata.accession:
        annotations["accessions"] = [metadata.accession]
    if metadata.version is not None:
        annotations["sequence_version"] = metadata.version
    if metadata.keywords:
        annotations["keywords"] = list(metadata.keywords)
    if metadata.source:
        annotations["source"] = metadata.source
    if metadata.organism:
        annotations["organism"] = metadata.organism
    if metadata.taxonomy:
        annotations["taxonomy"] = list(metadata.taxonomy)
    if metadata.comment:
        annotations["comment"] = metadata.comment
    if metadata.references:
        annotations["references"] = [_reference_to_biopython(ref) for ref in metadata.references]

    return SeqRecord(
        Seq(record.sequence),
        id=bio_id,
        name=name,
        description=record.description,
        dbxrefs=list(metadata.db_xrefs),
        features=[_feature_to_biopython(feature) for feature in record.features],
        annotations=annotations,
    )


def _feature_to_biopython(feature: Feature) -> SeqFeature:
    qualifiers: dict[str, list[str | None]] = {}
    for qualifier in feature.qualifiers:
        # None makes Biopython write a bare flag such as /pseudo.
        qualifiers.setdefault(qualifier.key, []).append(qualifier.value or None)
    return SeqFeature(
        _location_to_biopython(feature.location), type=feature.type, qualifiers=qualifiers
    )


def _location_to_biopython(location: Location):
    parts = [
        SimpleLocation(
            BeforePosition(segment.start) if segment.fuzzy_start else ExactPosition(segment.start),
            AfterPosition(segment.end) if segment.fuzzy_end else ExactPosition(segment.end),
            strand=int(segment.strand),
        )
        for segment in location.segments
    ]
    if len(parts) == 1:
        return parts[0]
    return CompoundLocation(parts, operator=location.operator.value)


def _reference_to_biopython(reference: Reference) -> BioReference:
    bio = BioReference()
    bio.authors = reference.authors
    bio.title = reference.title
    bio.journal = reference.journal
    bio.consrtm = reference.consortium
    bio.pubmed_id = reference.pubmed_id
    bio.medline_id = reference.medline_id
    bio.comment = reference.comment
    bio.location = [SimpleLocation(start, end) for start, end in reference.spans]
    return bio
