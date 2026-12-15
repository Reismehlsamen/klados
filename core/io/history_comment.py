"""The history of a construct as a block in the GenBank ``COMMENT``.

The block has the form of an NCBI structured comment, so other programs show it as part
of the comment and keep reading the file::

    COMMENT     ##Klados-History-START##
                Format        :: 1
                Sequence-Hash :: 9f86d081884c7d65
                Step-1        :: import
                Time          :: 2026-11-18T10:02:11.123456+00:00
                Summary       :: Imported from pUC19.gb (GenBank)
                Input         :: C:\\Files\\lab\\Plasmids\\a-folder-with-a-long-nam
                +             :: e\\pUC19.gb
                ##Klados-History-END##

The rules:

- ``Step-N`` begins a step and names its operation; ``Time``, ``Summary``, ``Input``
  (once per input) and ``Change`` belong to the step above them. Steps are numbered from 1
  in order.
- ``Change`` is only there for an edit of bases: three numbers, the start and end of the
  stretch that was replaced (0-based, half-open, before the step) and how many bases took
  its place, e.g. ``Change :: 1233 1233 3`` for three bases inserted after base 1233.
  ``Summary`` says the same in GenBank notation for people.
- ``Format`` is 2 if a step has a ``Change``, otherwise 1, so a history without edits is
  written as before. Both are read.
- Every line fits the 80 columns of GenBank, so that no program wraps it. A longer value
  goes on in lines with the key ``+``, which are joined without anything in between.
- Values are escaped: ``%``, ``#``, everything outside printable ASCII and every blank
  that is not a single space between two other characters are written as ``%XX`` (UTF-8
  bytes). So a value comes back exactly as it was, and no line can look like the start or
  end of a block. Biopython reads the block as a structured comment and joins wrapped
  lines with a blank; Klados reads it from the text of the file instead.
- ``Sequence-Hash`` is the start of the SHA-256 of the sequence (upper case). If it does
  not match, the sequence was changed by another program after Klados wrote the history;
  the history is kept, and the reader says so and adds a step of its own operation
  (``import-changed``), which comes back from the block like any other.
- A block that cannot be read is not taken over in part; the reader says why.

Only GenBank carries the block. ``core.io.writer`` warns when FASTA would lose a step.
"""

from __future__ import annotations

import hashlib
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from datetime import datetime
from urllib.parse import quote, unquote

from core.model import HistoryEntry, SequenceChange

FORMAT_VERSION = 2
# Without a ``Change`` line the block is written in the first format.
_FORMATS_READ = ("1", "2")
BLOCK_NAME = "Klados-History"
START = f"##{BLOCK_NAME}-START##"
END = f"##{BLOCK_NAME}-END##"
# The name before 04.12.2026 (the program was called Virga): files written then are still read.
LEGACY_BLOCK_NAME = "Virga-History"

# GenBank lines are 80 columns; the COMMENT text starts after 12.
_LINE_WIDTH = 80 - 12
_KEY_WIDTH = len("Sequence-Hash")
_DELIMITER = " :: "
_VALUE_WIDTH = _LINE_WIDTH - _KEY_WIDTH - len(_DELIMITER)
_HASH_DIGITS = 16
_CONTINUED = "+"
# Printable ASCII that stays as it is; a blank only between two other characters.
_SAFE = "".join(chr(c) for c in range(0x21, 0x7F) if chr(c) not in "%#")


class HistoryFormatError(ValueError):
    """A history block that cannot be read."""


@dataclass(frozen=True, slots=True)
class StoredHistory:
    """What a history block holds: the steps, and whether the sequence still is the one
    the history was written for."""

    entries: tuple[HistoryEntry, ...]
    sequence_matches: bool


def sequence_hash(sequence: str) -> str:
    return hashlib.sha256(sequence.upper().encode("ascii")).hexdigest()[:_HASH_DIGITS]


def history_lines(entries: Sequence[HistoryEntry], sequence: str) -> list[str]:
    """The block for ``entries``, one string per COMMENT line; empty without entries."""
    if not entries:
        return []
    version = FORMAT_VERSION if any(entry.change for entry in entries) else 1
    lines = [START, _line("Format", str(version))]
    lines += _field("Sequence-Hash", sequence_hash(sequence))
    for number, entry in enumerate(entries, start=1):
        lines += _field(f"Step-{number}", entry.operation)
        if entry.timestamp is not None:
            lines += _field("Time", entry.timestamp.isoformat())
        lines += _field("Summary", entry.summary)
        for value in entry.inputs:
            lines += _field("Input", value)
        if entry.change is not None:
            change = entry.change
            lines += _field("Change", f"{change.start} {change.end} {change.inserted}")
    lines.append(END)
    return lines


def _locate(lines: Sequence[str]) -> tuple[int, int | None] | None:
    """Where the block starts and ends in stripped COMMENT lines (``None`` as the end if it
    has none), under its current name or the one it had before the program was renamed."""
    for name in (BLOCK_NAME, LEGACY_BLOCK_NAME):
        start, end = f"##{name}-START##", f"##{name}-END##"
        if start in lines:
            first = lines.index(start)
            return first, (lines.index(end, first + 1) if end in lines[first + 1 :] else None)
    return None


def without_history(comment_lines: Sequence[str]) -> list[str]:
    """The lines of a COMMENT without the history block, everything else as it was.

    A block without its end line is left in, so that nothing of it is lost.
    """
    block = _locate([line.strip() for line in comment_lines])
    if block is None or block[1] is None:
        return list(comment_lines)
    first, last = block
    return [*comment_lines[:first], *comment_lines[last + 1 :]]


def find_history(comment_lines: Iterable[str], sequence: str) -> StoredHistory | None:
    """Read the block from the lines of a COMMENT (without the 12 leading columns).

    Returns ``None`` if there is no block. Raises ``HistoryFormatError`` if it cannot be
    read.
    """
    lines = [line.strip() for line in comment_lines]
    block = _locate(lines)
    if block is None:
        return None
    first, last = block
    if last is None:
        raise HistoryFormatError("the history block has no end line")
    body = lines[first + 1 : last]

    fields: list[list[str]] = []
    for line in body:
        key, separator, value = line.partition("::")
        key, value = key.strip(), value.strip()
        if not separator or not key:
            raise HistoryFormatError(f"unexpected line in the history block: {line!r}")
        if key == _CONTINUED:
            if not fields:
                raise HistoryFormatError("the history block begins with a continued line")
            fields[-1][1] += value
        else:
            fields.append([key, value])

    values = [(key, _decode(value)) for key, value in fields]
    if not values or values[0][0] != "Format":
        raise HistoryFormatError("the history block does not say its format")
    version = values[0][1]
    if version not in _FORMATS_READ:
        raise HistoryFormatError(
            f"the history was written in format {version}, "
            f"this version of Klados reads formats {' and '.join(_FORMATS_READ)}"
        )
    stored_hash = ""
    entries: list[HistoryEntry] = []
    step: dict | None = None
    for key, value in values[1:]:
        if key == "Sequence-Hash":
            stored_hash = value
        elif key.startswith("Step-"):
            if key != f"Step-{len(entries) + (step is not None) + 1}":
                raise HistoryFormatError(f"step {key!r} is out of order")
            if step is not None:
                entries.append(_entry(step))
            step = {
                "operation": value,
                "summary": "",
                "inputs": [],
                "timestamp": None,
                "change": None,
            }
        elif step is None:
            raise HistoryFormatError(f"{key!r} comes before the first step")
        elif key == "Time":
            step["timestamp"] = _time(value)
        elif key == "Summary":
            step["summary"] = value
        elif key == "Input":
            step["inputs"].append(value)
        elif key == "Change" and version != "1":
            if step["change"] is not None:
                raise HistoryFormatError(f"the step {step['operation']!r} has two changes")
            step["change"] = _change(value)
        else:
            raise HistoryFormatError(f"unknown entry {key!r} in the history block")
    if step is not None:
        entries.append(_entry(step))
    return StoredHistory(tuple(entries), stored_hash == sequence_hash(sequence))


def _entry(step: dict) -> HistoryEntry:
    if step["timestamp"] is None:
        raise HistoryFormatError(f"the step {step['operation']!r} has no time")
    try:
        return HistoryEntry(
            step["operation"],
            step["summary"],
            tuple(step["inputs"]),
            step["timestamp"],
            step["change"],
        )
    except ValueError as exc:
        raise HistoryFormatError(str(exc)) from exc


def _change(value: str) -> SequenceChange:
    parts = value.split(" ")
    if len(parts) != 3 or not all(part.isdigit() for part in parts):
        raise HistoryFormatError(f"{value!r} is not a change of bases")
    try:
        return SequenceChange(*(int(part) for part in parts))
    except ValueError as exc:
        raise HistoryFormatError(f"{value!r} is not a change of bases") from exc


def _time(value: str) -> datetime:
    try:
        timestamp = datetime.fromisoformat(value)
    except ValueError as exc:
        raise HistoryFormatError(f"{value!r} is not a time") from exc
    if timestamp.tzinfo is None:
        raise HistoryFormatError(f"the time {value!r} has no time zone")
    return timestamp


def _line(key: str, value: str) -> str:
    return f"{key:<{_KEY_WIDTH}}{_DELIMITER}{value}".rstrip()


def _field(key: str, value: str) -> list[str]:
    """The lines for one value: the first with its key, the rest continued."""
    encoded = _encode(value)
    pieces = []
    while len(encoded) > _VALUE_WIDTH:
        cut = _VALUE_WIDTH
        # Never inside an escape, and never next to a blank, which would be lost at the
        # end or the start of a line.
        while cut > 1 and (
            "%" in encoded[max(cut - 2, 0) : cut] or encoded[cut - 1] == " " or encoded[cut] == " "
        ):
            cut -= 1
        pieces.append(encoded[:cut])
        encoded = encoded[cut:]
    pieces.append(encoded)
    return [_line(key, pieces[0]), *(_line(_CONTINUED, piece) for piece in pieces[1:])]


def _encode(value: str) -> str:
    out = []
    for index, char in enumerate(value):
        if char == " " and _single_space(value, index):
            out.append(char)
        else:
            out.append(quote(char, safe=_SAFE))
    return "".join(out)


def _single_space(value: str, index: int) -> bool:
    return 0 < index < len(value) - 1 and value[index - 1] != " " and value[index + 1] != " "


def _decode(value: str) -> str:
    try:
        return unquote(value, errors="strict")
    except UnicodeDecodeError as exc:
        raise HistoryFormatError(f"{value!r} is not escaped as expected") from exc
