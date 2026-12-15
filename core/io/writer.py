"""Writing model records to sequence files."""

from __future__ import annotations

import contextlib
import io
import os
import uuid
import warnings
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

from Bio import SeqIO

from core.io._biopython import record_to_biopython
from core.io.formats import (
    FileFormat,
    SequenceFileError,
    UnsupportedFormatError,
    format_for_suffix,
    writable_formats,
)
from core.io.history_comment import history_lines
from core.messages import Message
from core.model import IMPORT_OPERATIONS, SequenceRecord

_FASTA_LINE_WIDTH = 70


@dataclass(frozen=True, slots=True)
class ExportResult:
    """What happened when writing a file.

    ``warnings`` lists everything the chosen format could not store, in a form fit to
    show to users.
    """

    path: Path
    format: FileFormat
    warnings: tuple[str, ...] = ()


def write_file(
    records: Iterable[SequenceRecord],
    path: Path | str,
    file_format: FileFormat | None = None,
) -> ExportResult:
    """Write records to a file, replacing it only once the new content is complete.

    Args:
        records: one or more records.
        path: the file to write.
        file_format: the format; taken from the file suffix if not given.

    Raises:
        UnsupportedFormatError: if the format is unknown or cannot be written.
        SequenceFileError: if there is nothing to write or the file cannot be written.
    """
    path = Path(path)
    records = tuple(records)
    if not records:
        raise SequenceFileError("There is nothing to write.")

    fmt = file_format or format_for_suffix(path)
    if fmt is None or not fmt.can_write:
        writable = ", ".join(f.label for f in writable_formats())
        what = f"{fmt.label} files" if fmt else f"files of type {path.suffix or '(none)'!r}"
        raise UnsupportedFormatError(f"Cannot write {what}. Writable formats: {writable}.")

    messages: list[str] = []
    if fmt is FileFormat.GENBANK:
        text = _genbank_text(records, messages)
    else:
        text = _fasta_text(records, messages)

    write_text_atomically(path, text)
    return ExportResult(path, fmt, tuple(dict.fromkeys(messages)))


def _genbank_text(records: tuple[SequenceRecord, ...], messages: list[str]) -> str:
    bio_records = []
    for record in records:
        bio_record = record_to_biopython(record, name=_identifier(record, "GenBank", messages))
        # The history goes first in the COMMENT, as a block of its own (history_comment).
        history = history_lines(record.history, record.sequence)
        if history:
            comment = bio_record.annotations.get("comment", "")
            bio_record.annotations["comment"] = "\n".join(
                [*history, *([comment] if comment else [])]
            )
        bio_records.append(bio_record)
    buffer = io.StringIO()
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            SeqIO.write(bio_records, buffer, "genbank")
    except (ValueError, TypeError) as exc:
        raise SequenceFileError(f"Could not create the GenBank file: {exc}") from exc
    messages.extend(str(caught_warning.message) for caught_warning in caught)
    return buffer.getvalue()


def _fasta_text(records: tuple[SequenceRecord, ...], messages: list[str]) -> str:
    lines = []
    for record in records:
        name = _identifier(record, "FASTA", messages)
        description = " ".join(record.description.split())
        lines.append(f">{name} {description}".rstrip())
        lines.extend(
            record.sequence[start : start + _FASTA_LINE_WIDTH]
            for start in range(0, len(record.sequence), _FASTA_LINE_WIDTH)
        )
        if record.features or record.is_circular:
            messages.append(Message("io.fasta_sequence_only", record=record.name))
        steps = [entry for entry in record.history if entry.operation not in IMPORT_OPERATIONS]
        if steps:
            # Where a file was read from is no loss: the file says so itself. Any other
            # step is.
            messages.append(Message("io.fasta_drops_history", record=record.name, steps=len(steps)))
    return "\n".join(lines) + "\n"


def protein_fasta(name: str, description: str, protein: str) -> str:
    """A protein as FASTA. The stop at its end is left out, one inside stays."""
    header = f">{'_'.join(name.split()) or 'protein'} {' '.join(description.split())}".rstrip()
    chain = protein.rstrip("*")
    lines = [
        chain[start : start + _FASTA_LINE_WIDTH]
        for start in range(0, len(chain), _FASTA_LINE_WIDTH)
    ]
    return "\n".join([header, *lines]) + "\n"


def _identifier(record: SequenceRecord, format_label: str, messages: list[str]) -> str:
    """The record name in a form the format accepts: without whitespace, never empty."""
    identifier = "_".join(record.name.split()) or "untitled"
    if identifier != record.name:
        messages.append(
            Message(
                "io.name_changed",
                record=record.name or "(unnamed)",
                identifier=identifier,
                format=format_label,
            )
        )
    return identifier


def write_text_atomically(path: Path, text: str) -> None:
    """Write text as UTF-8, as ``write_bytes_atomically`` does.

    Line endings are ``\\n`` on every platform, so files do not differ between machines.
    """
    write_bytes_atomically(path, text.encode("utf-8"))


def write_bytes_atomically(path: Path, data: bytes) -> None:
    """Write to a temporary file next to the target, then move it into place.

    A crash or a full disk therefore never leaves a half-written sequence file behind.
    """
    temporary = path.with_name(f"{path.name}.{uuid.uuid4().hex[:8]}.tmp")
    try:
        with temporary.open("xb") as handle:
            handle.write(data)
            handle.flush()
            os.fsync(handle.fileno())
        temporary.replace(path)
    except OSError as exc:
        with contextlib.suppress(OSError):
            temporary.unlink()
        raise SequenceFileError(f"Cannot write {path.name}: {exc.strerror or exc}.") from exc
