"""Reading Clone Manager sequence files (``.cm5``), reading and writing alignments (``.am4``).

The format is not published; what is read here was worked out from sample
files and checked by translating the coding features.

A file starts with ``\\x1aSES`` and a 32-bit version, followed by one record. A record
is a 16-bit type and a 16-bit field count, then one descriptor per field (16-bit tag,
16 bits of padding, 32-bit length) and after them the field data in the same order.
All numbers are little-endian. Tag ``0xffff`` ends the list and has no data. The high
byte of a tag tells the kind of data: ``0x04`` an embedded record, ``0x08`` raw bytes,
``0x09`` a 32-bit integer, ``0x0c`` a zero-terminated string.

Fields of the top record: ``0x0408`` a feature, ``0x0800`` the sequence, ``0x0808`` the
enzymes chosen for display, ``0x0901`` the sequence length, ``0x0c00`` the name,
``0x0c01`` the description. Fields of a feature: ``0x0901`` and ``0x0902`` the 5' and
3' ends (1-based, inclusive), ``0x0903`` the strand (1 = reverse), ``0x0c00`` the name.
A forward feature whose start lies behind its end, or a reverse one whose start lies
before its end, runs across the origin.

Not understood and therefore not taken over: the feature field ``0x0900`` (it differs
between features of the same kind, so it is not the type) and the top fields ``0x0900``
and ``0x0910``. The file does not state whether the molecule is circular, so Klados
guesses as for FASTA. Features are imported as ``misc_feature``. A backslash in a name
is a line break of the map label and becomes a space.

An alignment has a top record of type ``0x000a`` (a sequence file: ``0x0000``). Each
row is a field ``0x0409``, an embedded record with ``0x0800`` the row with ``-`` in gaps,
``0x0801`` the file it came from, ``0x0c00`` the name and ``0x0c01`` the description.
Their numbers (``0x0900`` to ``0x090a``) and the top fields ``0x0800`` and ``0x0900``
look like ranges and display settings and are not needed for the rows. They are written
as in a sample file: ``0x0903`` and ``0x0909`` are the letters of the row
without gaps, ``0x0908`` is 1, ``0x0902`` and ``0x090a`` are 0. The file a row came from
is written empty. ``0x0900`` and ``0x0901`` of a row are optional and left out.
"""

from __future__ import annotations

import struct
from collections.abc import Callable, Iterator, Sequence
from pathlib import Path

from core.io.formats import SequenceFileError
from core.messages import Message
from core.model import (
    Feature,
    HistoryEntry,
    Location,
    Qualifier,
    Segment,
    SequenceRecord,
    Strand,
)

MAGIC = b"\x1aSES"

_END = 0xFFFF
_ALIGNMENT_RECORD = 0x000A

_FEATURE = 0x0408
_SEQUENCE = 0x0800
_ENZYMES = 0x0808
_LENGTH = 0x0901
_NAME = 0x0C00
_DESCRIPTION = 0x0C01

_ALIGNMENT_ROW = 0x0409
_ALIGNMENT_ROW_RECORD = 0x0009
_ALIGNMENT_VERSION = 4
# Display settings not understood, as a sample file has them.
_ALIGNMENT_SETTINGS = struct.pack("<8H", 1, 4, 1, 2, 0, 0, 0, 0)

_FEATURE_START = 0x0901
_FEATURE_END = 0x0902
_FEATURE_STRAND = 0x0903

_NOT_UNDERSTOOD_TOP = frozenset({0x0900, 0x0910})
_NOT_UNDERSTOOD_FEATURE = frozenset({0x0900})

Warn = Callable[[str], None]


class _FormatError(Exception):
    pass


def read_clone_manager(
    data: bytes, path: Path, history: tuple[HistoryEntry, ...], warn: Warn
) -> SequenceRecord:
    """The record stored in the Clone Manager file ``data``.

    Raises:
        SequenceFileError: if the file is damaged or holds no sequence.
    """
    try:
        record_type, fields = _top(data)
        if record_type == _ALIGNMENT_RECORD:
            raise _FormatError(
                "it is an alignment; open it under Tools, Multiple Alignment, Open Alignment"
            )
        return _sequence_record(fields, path, history, warn)
    except _FormatError as exc:
        raise SequenceFileError(
            f"{path.name} could not be read as a Clone Manager file: {exc}."
        ) from exc


def is_clone_manager_alignment(data: bytes) -> bool:
    """Whether ``data`` (or its first bytes) is a Clone Manager alignment."""
    return data[:4] == MAGIC and data[8:10] == struct.pack("<H", _ALIGNMENT_RECORD)


def clone_manager_alignment_rows(data: bytes) -> tuple[list[tuple[str, str]], list[str]]:
    """The (name, letters) rows of a Clone Manager alignment and warnings.

    Raises:
        ValueError: if ``data`` is no Clone Manager alignment or is damaged.
    """
    try:
        record_type, fields = _top(data)
        if record_type != _ALIGNMENT_RECORD:
            raise _FormatError("this Clone Manager file is not an alignment")
        rows = []
        for tag, value in fields:
            if tag != _ALIGNMENT_ROW:
                continue
            row = dict(_record(value, 0)[0])
            name = _text(row.get(_NAME, b"")).strip() or f"row {len(rows) + 1}"
            rows.append((name, _text(row.get(_SEQUENCE, b""))))
    except _FormatError as exc:
        raise ValueError(str(exc)) from exc
    warnings = [Message("clonemanager.alignment_settings")]
    return rows, warnings


def clone_manager_alignment(rows: Sequence[tuple[str, str]]) -> tuple[bytes, list[str]]:
    """The (name, letters) rows as a Clone Manager alignment, and warnings about changed names."""
    fields: list[tuple[int, bytes]] = []
    warnings: list[str] = []
    for name, letters in rows:
        encoded = name.encode("cp1252", errors="replace")
        written = encoded.decode("cp1252")
        if written != name:
            warnings.append(Message("clonemanager.name_changed", name=name, written=written))
        residues = struct.pack("<i", len(letters) - letters.count("-"))
        zero, one = struct.pack("<i", 0), struct.pack("<i", 1)
        row = [
            (_SEQUENCE, letters.encode("ascii") + b"\0"),
            (0x0801, b"\0"),
            (0x0902, zero),
            (0x0903, residues),
            (0x0908, one),
            (0x0909, residues),
            (0x090A, zero),
            (_NAME, encoded + b"\0"),
            (_DESCRIPTION, encoded + b"\0"),
        ]
        fields.append((_ALIGNMENT_ROW, _record_bytes(_ALIGNMENT_ROW_RECORD, row)))
    fields += [(0x0800, _ALIGNMENT_SETTINGS), (0x0900, struct.pack("<i", 0))]
    top = _record_bytes(_ALIGNMENT_RECORD, fields)
    return MAGIC + struct.pack("<I", _ALIGNMENT_VERSION) + top, warnings


def _record_bytes(record_type: int, fields: list[tuple[int, bytes]]) -> bytes:
    """The fields as a record, the reverse of ``_record``; the end tag states 4 bytes, has none."""
    descriptors = [(tag, len(value)) for tag, value in fields] + [(_END, 4)]
    return (
        struct.pack("<HH", record_type, len(descriptors))
        + b"".join(struct.pack("<HHI", tag, 0, length) for tag, length in descriptors)
        + b"".join(value for _, value in fields)
    )


def _top(data: bytes) -> tuple[int, list[tuple[int, bytes]]]:
    """The type and the fields of the record a Clone Manager file holds."""
    if data[:4] != MAGIC or len(data) < 12:
        raise _FormatError("it does not start like a Clone Manager file")
    (record_type,) = struct.unpack_from("<H", data, 8)
    return record_type, _record(data, 8)[0]


def _record(data: bytes, offset: int) -> tuple[list[tuple[int, bytes]], int]:
    """The (tag, data) fields of the record at ``offset`` and the offset behind it."""
    try:
        _, count = struct.unpack_from("<HH", data, offset)
        offset += 4
        descriptors = []
        for _ in range(count):
            tag, _, length = struct.unpack_from("<HHI", data, offset)
            offset += 8
            descriptors.append((tag, length))
    except struct.error:
        raise _FormatError("the file ends in the middle of a record") from None
    fields = []
    for tag, length in descriptors:
        if tag == _END:
            continue
        if offset + length > len(data):
            raise _FormatError("the file ends in the middle of a record")
        fields.append((tag, data[offset : offset + length]))
        offset += length
    return fields, offset


def _sequence_record(
    fields: list[tuple[int, bytes]], path: Path, history: tuple[HistoryEntry, ...], warn: Warn
) -> SequenceRecord:
    sequence = name = description = None
    stated_length = None
    raw_features = []
    skipped: set[int] = set()
    for tag, value in fields:
        if tag == _SEQUENCE:
            sequence = _text(value)
        elif tag == _FEATURE:
            raw_features.append(dict(_record(value, 0)[0]))
        elif tag == _NAME:
            name = _text(value)
        elif tag == _DESCRIPTION:
            description = _text(value)
        elif tag == _LENGTH:
            stated_length = _integer(value)
        elif tag == _ENZYMES:
            warn(Message("clonemanager.enzymes", file=path.name))
        elif tag not in _NOT_UNDERSTOOD_TOP:
            skipped.add(tag)
    if not sequence:
        raise _FormatError(
            "it holds no sequence (Clone Manager alignments and other kinds of file "
            "cannot be opened yet)"
        )
    if stated_length is not None and stated_length != len(sequence):
        warn(
            Message(
                "clonemanager.length_differs",
                file=path.name,
                stated=stated_length,
                found=len(sequence),
            )
        )

    features = []
    for raw in raw_features:
        feature = _feature(raw, len(sequence), path, warn)
        if feature is not None:
            features.append(feature)
        skipped |= set(raw) - {_FEATURE_START, _FEATURE_END, _FEATURE_STRAND, _NAME}
        skipped -= _NOT_UNDERSTOOD_FEATURE
    if features:
        warn(Message("clonemanager.feature_types", file=path.name, count=len(features)))
    if skipped:
        tags = ", ".join(f"0x{tag:04x}" for tag in sorted(skipped))
        warn(Message("clonemanager.unknown_fields", file=path.name, tags=tags))

    try:
        return SequenceRecord(
            name=name or path.stem,
            sequence=sequence,
            features=tuple(features),
            description=description or "",
            history=history,
        )
    except ValueError as exc:
        raise _FormatError(str(exc)) from exc


def _feature(raw: dict[int, bytes], length: int, path: Path, warn: Warn) -> Feature | None:
    label = _text(raw.get(_NAME, b"")).replace("\\", " ").strip()
    try:
        start = _integer(raw[_FEATURE_START])
        end = _integer(raw[_FEATURE_END])
    except KeyError:
        warn(Message("clonemanager.feature_without_position", file=path.name, label=label))
        return None
    if not (1 <= start <= length and 1 <= end <= length):
        warn(Message("clonemanager.feature_outside", file=path.name, label=label))
        return None
    reverse = _integer(raw.get(_FEATURE_STRAND, b"\0\0\0\0")) == 1
    location = Location(tuple(_segments(start, end, length, reverse)))
    qualifiers = (Qualifier("label", label),) if label else ()
    return Feature("misc_feature", location, qualifiers)


def _segments(start: int, end: int, length: int, reverse: bool) -> Iterator[Segment]:
    """Segments in biological order from the 1-based 5' and 3' ends."""
    if not reverse:
        if start <= end:
            yield Segment(start - 1, end, Strand.FORWARD)
        else:
            yield Segment(start - 1, length, Strand.FORWARD)
            yield Segment(0, end, Strand.FORWARD)
    elif start >= end:
        yield Segment(end - 1, start, Strand.REVERSE)
    else:
        yield Segment(0, start, Strand.REVERSE)
        yield Segment(end - 1, length, Strand.REVERSE)


def _integer(value: bytes) -> int:
    if len(value) != 4:
        raise _FormatError("a number field has the wrong size")
    return struct.unpack("<i", value)[0]


def _text(value: bytes) -> str:
    return value.split(b"\0", 1)[0].decode("cp1252", errors="replace")
