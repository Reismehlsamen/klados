"""Feature libraries: named collections of known sequence elements.

A library entry is a feature cut out of its sequence: a name, an INSDC feature type, the
bases read 5'->3' along the feature, and the qualifiers that a feature found by this
entry should carry. ``source`` says where the entry came from, for example an accession
number or a file name; it is shown in the library manager and never copied onto a
feature.

Libraries are stored as UTF-8 JSON, one library per file::

    {
      "format": "klados-feature-library",
      "version": 1,
      "name": "My markers",
      "description": "",
      "entries": [
        {"name": "AmpR", "type": "CDS", "sequence": "ATG...",
         "qualifiers": [["gene", "bla"]], "source": "GenBank J01749.1"}
      ]
    }

Qualifiers are a list of pairs rather than an object, because a key may occur more than
once (``/note``) and their order is kept.
"""

from __future__ import annotations

import dataclasses
import json
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from functools import cache
from importlib import resources
from pathlib import Path

from core.io.formats import SequenceFileError
from core.io.writer import write_text_atomically
from core.messages import Message
from core.model import Feature, Qualifier, SequenceRecord, normalize_nucleotides

FORMAT_TAG = "klados-feature-library"
# The name before 04.12.2026 (the program was called Virga): files written then are still read.
_LEGACY_FORMAT_TAG = "virga-feature-library"
FORMAT_VERSION = 1

# Shorter entries would turn up by chance: an 8-base word occurs about once in 30 kb
# of random sequence (both strands).
MIN_ENTRY_LENGTH = 8

# Qualifiers that describe one particular copy of a feature, not the element itself;
# they are not taken over into a library entry.
_COPY_SPECIFIC_QUALIFIERS = frozenset({"translation", "codon_start", "label"})

STANDARD_LIBRARY_NAME = "Standard"


class LibraryError(ValueError):
    """A library file cannot be read or written, or an entry is not valid."""


@dataclass(frozen=True, slots=True)
class LibraryEntry:
    """One known element."""

    name: str
    type: str
    sequence: str
    qualifiers: tuple[Qualifier, ...] = ()
    source: str = ""

    def __post_init__(self) -> None:
        name = self.name.strip()
        feature_type = self.type.strip()
        if not name:
            raise LibraryError("a library entry needs a name")
        if not feature_type or len(feature_type.split()) != 1:
            raise LibraryError(f"{name}: the feature type must be one word, got {self.type!r}")
        try:
            sequence = normalize_nucleotides("".join(self.sequence.split())).replace("U", "T")
        except ValueError as exc:
            raise LibraryError(f"{name}: {exc}") from exc
        if len(sequence) < MIN_ENTRY_LENGTH:
            raise LibraryError(
                f"{name}: entries need at least {MIN_ENTRY_LENGTH} bases, got {len(sequence)}"
            )
        object.__setattr__(self, "name", name)
        object.__setattr__(self, "type", feature_type)
        object.__setattr__(self, "sequence", sequence)
        object.__setattr__(self, "qualifiers", tuple(self.qualifiers))

    def __len__(self) -> int:
        return len(self.sequence)

    @property
    def key(self) -> tuple[str, str, str]:
        """What makes two entries the same: name, type and bases."""
        return (self.name.casefold(), self.type, self.sequence)


@dataclass(frozen=True, slots=True)
class FeatureLibrary:
    """A named, ordered collection of entries. Immutable like the rest of the model."""

    name: str
    entries: tuple[LibraryEntry, ...] = ()
    description: str = ""

    def __post_init__(self) -> None:
        name = self.name.strip()
        if not name:
            raise LibraryError("a library needs a name")
        object.__setattr__(self, "name", name)
        object.__setattr__(self, "entries", tuple(self.entries))

    def __len__(self) -> int:
        return len(self.entries)

    def with_entries(self, added: Iterable[LibraryEntry]) -> tuple[FeatureLibrary, int]:
        """The library with ``added`` appended; returns it and how many were duplicates.

        An entry with the same name, type and bases as one already present is skipped.
        """
        known = {entry.key for entry in self.entries}
        new = []
        duplicates = 0
        for entry in added:
            if entry.key in known:
                duplicates += 1
                continue
            known.add(entry.key)
            new.append(entry)
        return dataclasses.replace(self, entries=self.entries + tuple(new)), duplicates

    def without(self, indices: Iterable[int]) -> FeatureLibrary:
        """The library without the entries at ``indices``."""
        dropped = set(indices)
        kept = tuple(entry for i, entry in enumerate(self.entries) if i not in dropped)
        return dataclasses.replace(self, entries=kept)

    def with_entry(self, index: int, entry: LibraryEntry) -> FeatureLibrary:
        """The library with the entry at ``index`` replaced."""
        entries = list(self.entries)
        entries[index] = entry
        return dataclasses.replace(self, entries=tuple(entries))


# ---------------------------------------------------------------------- entries from data


def entry_from_feature(record: SequenceRecord, feature: Feature, source: str = "") -> LibraryEntry:
    """Turn an annotated feature into a library entry.

    The bases are read along the feature, so that a feature on the reverse strand or
    across the origin becomes the element as it reads 5'->3'.

    Raises:
        LibraryError: if the feature is too short to be found reliably.
    """
    # The name holds the label; a label taken from /gene or /product stays as it is.
    qualifiers = tuple(q for q in feature.qualifiers if q.key not in _COPY_SPECIFIC_QUALIFIERS)
    where = f"{record.name} {feature.location.to_insdc()}"
    return LibraryEntry(
        name=feature.label,
        type=feature.type,
        sequence=record.extract(feature.location),
        qualifiers=qualifiers,
        source=f"{source}: {where}" if source else where,
    )


def entries_from_records(
    records: Sequence[SequenceRecord], source: str = ""
) -> tuple[list[LibraryEntry], list[str]]:
    """Library entries for every feature in ``records``.

    A record without features (a FASTA sequence, for example) becomes one entry of type
    ``misc_feature`` named after the record. ``source`` features are skipped.

    Returns:
        The entries and, fit to show to users, why some features were left out.
    """
    entries: list[LibraryEntry] = []
    messages: list[str] = []
    for record in records:
        features = [feature for feature in record.features if feature.type != "source"]
        if not features:
            try:
                entries.append(
                    LibraryEntry(
                        name=record.name,
                        type="misc_feature",
                        sequence=record.sequence,
                        qualifiers=(Qualifier("note", record.description),)
                        if record.description
                        else (),
                        source=f"{source}: {record.name}" if source else record.name,
                    )
                )
            except LibraryError as exc:
                messages.append(Message("library.skipped", reason=str(exc)))
            continue
        for feature in features:
            try:
                entries.append(entry_from_feature(record, feature, source))
            except LibraryError as exc:
                messages.append(
                    Message("library.skipped_in_record", record=record.name, reason=str(exc))
                )
                continue
            if any(s.fuzzy_start or s.fuzzy_end for s in feature.location.segments):
                messages.append(
                    Message("library.partial_feature", feature=feature.label, record=record.name)
                )
    return entries, messages


# ---------------------------------------------------------------------- files


def library_to_json(library: FeatureLibrary) -> str:
    data = {
        "format": FORMAT_TAG,
        "version": FORMAT_VERSION,
        "name": library.name,
        "description": library.description,
        "entries": [
            {
                "name": entry.name,
                "type": entry.type,
                "sequence": entry.sequence,
                "qualifiers": [[q.key, q.value] for q in entry.qualifiers],
                "source": entry.source,
            }
            for entry in library.entries
        ],
    }
    return json.dumps(data, ensure_ascii=False, indent=1) + "\n"


def library_from_json(text: str, origin: str = "library") -> FeatureLibrary:
    """Parse a library from JSON text. ``origin`` names it in error messages.

    Raises:
        LibraryError: if the text is not a library of a known version, or an entry is
            not valid.
    """
    try:
        data = json.loads(text)
    except json.JSONDecodeError as exc:
        raise LibraryError(f"{origin} is not a feature library: {exc}") from exc
    if not isinstance(data, dict) or data.get("format") not in (
        FORMAT_TAG,
        _LEGACY_FORMAT_TAG,
    ):
        raise LibraryError(f"{origin} is not a feature library.")
    version = data.get("version")
    if version != FORMAT_VERSION:
        raise LibraryError(
            f"{origin} is a feature library of version {version}; "
            f"this program reads version {FORMAT_VERSION}."
        )
    try:
        entries = tuple(
            LibraryEntry(
                name=str(item["name"]),
                type=str(item["type"]),
                sequence=str(item["sequence"]),
                qualifiers=tuple(
                    Qualifier(str(key), str(value)) for key, value in item.get("qualifiers", ())
                ),
                source=str(item.get("source", "")),
            )
            for item in data.get("entries", ())
        )
        return FeatureLibrary(
            name=str(data.get("name", "")),
            entries=entries,
            description=str(data.get("description", "")),
        )
    except LibraryError as exc:
        raise LibraryError(f"{origin}: {exc}") from exc
    except (KeyError, TypeError, ValueError) as exc:
        raise LibraryError(f"{origin} has a malformed entry: {exc!r}") from exc


def read_library(path: Path | str) -> FeatureLibrary:
    """Read a library file. Raises ``LibraryError``."""
    path = Path(path)
    try:
        text = path.read_text(encoding="utf-8-sig")
    except OSError as exc:
        raise LibraryError(f"Cannot read {path.name}: {exc.strerror or exc}.") from exc
    except UnicodeDecodeError as exc:
        raise LibraryError(f"{path.name} is not a feature library (not UTF-8 text).") from exc
    return library_from_json(text, path.name)


def write_library(library: FeatureLibrary, path: Path | str) -> None:
    """Write a library file through a temporary file. Raises ``LibraryError``."""
    path = Path(path)
    try:
        write_text_atomically(path, library_to_json(library))
    except SequenceFileError as exc:
        raise LibraryError(str(exc)) from exc


@cache
def standard_library() -> FeatureLibrary:
    """The library that comes with the program, built from public GenBank records.

    How it was made and where every entry comes from: ``tools/build_standard_library.py``
    and the ``source`` of each entry.
    """
    text = resources.files(__package__).joinpath("data/standard.json").read_text(encoding="utf-8")
    return library_from_json(text, "standard library")
