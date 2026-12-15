"""Reading sequence files into model records."""

from __future__ import annotations

import dataclasses
import io
import warnings
from dataclasses import dataclass
from pathlib import Path

from Bio import SeqIO

from core.io._biopython import record_from_bases, record_from_biopython
from core.io._clonemanager import read_clone_manager
from core.io._snapgene import repair_reverse_origin_segments
from core.io.formats import FileFormat, SequenceFileError, detect_format
from core.io.history_comment import HistoryFormatError, find_history, without_history
from core.messages import Message
from core.model import OPERATION_IMPORT, HistoryEntry, SequenceRecord
from core.model.history import CHANGED_OUTSIDE, OPERATION_IMPORT_CHANGED

_UTF8_BOM = b"\xef\xbb\xbf"


@dataclass(frozen=True, slots=True)
class ImportResult:
    """What came out of reading a file.

    ``warnings`` lists everything that could not be carried over faithfully, in a form
    fit to show to users. An import never drops data silently.
    """

    path: Path
    format: FileFormat
    records: tuple[SequenceRecord, ...]
    warnings: tuple[str, ...] = ()


def read_file(path: Path | str, file_format: FileFormat | None = None) -> ImportResult:
    """Read all sequence records from a file.

    Args:
        path: the file to read.
        file_format: the format, if known; detected from content and suffix otherwise.

    Raises:
        SequenceFileError: if the file cannot be read, is not in a supported format or
            contains no usable sequence.
    """
    path = Path(path)
    try:
        data = path.read_bytes()
    except OSError as exc:
        raise SequenceFileError(f"Cannot read {path.name}: {exc.strerror or exc}.") from exc

    if not data.removeprefix(_UTF8_BOM).strip():
        raise SequenceFileError(f"{path.name} is empty; it contains no sequence records.")

    fmt = file_format or detect_format(path, data)
    messages: list[str] = []

    provenance = HistoryEntry(
        OPERATION_IMPORT,
        f"Imported from {path.name} ({fmt.label})",
        inputs=(str(path),),
    )
    if fmt is FileFormat.CLONE_MANAGER:
        record = read_clone_manager(data, path, (provenance,), messages.append)
        return ImportResult(path, fmt, (record,), tuple(dict.fromkeys(messages)))

    if fmt is FileFormat.ABI:
        return _read_abif_record(data, path, fmt, provenance, messages)

    if fmt.is_binary:
        handle: io.IOBase = io.BytesIO(data)
    else:
        text = _decode(data, path, messages)
        if fmt is FileFormat.PLAIN:
            # The header line only gives the parser something to hold on to; the name
            # is set from the file name below.
            text = ">plain\n" + text
        elif fmt is FileFormat.FASTA and not text.lstrip().startswith(">"):
            raise SequenceFileError(
                f"{path.name} could not be read as a FASTA file: "
                "the first line must start with '>'."
            )
        handle = io.StringIO(text)
    parser = FileFormat.FASTA.value if fmt is FileFormat.PLAIN else fmt.value

    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            bio_records = list(SeqIO.parse(handle, parser))
    except Exception as exc:
        # The parsers fail in many ways (ValueError, struct.error, XML errors, ...);
        # whatever it is, the file is not usable as this format.
        raise SequenceFileError(
            f"{path.name} could not be read as a {fmt.label} file: {_first_paragraph(exc)}"
        ) from exc
    messages.extend(
        Message("io.in_file", file=path.name, message=str(caught_warning.message))
        for caught_warning in caught
    )

    if not bio_records:
        raise SequenceFileError(f"{path.name} contains no sequence records.")

    # The history block is read from the text: Biopython joins its lines in a way that
    # loses blanks (core/io/history_comment.py).
    comments = _genbank_comments(text) if fmt is FileFormat.GENBANK else []
    records = []
    for index, bio_record in enumerate(bio_records):
        if fmt is FileFormat.SNAPGENE:
            # SnapGene files carry no name of their own; Biopython would otherwise make
            # one up from the first word of the description.
            bio_record.name = path.stem
        elif fmt is FileFormat.PLAIN:
            bio_record.name = bio_record.id = path.stem
            bio_record.description = ""
        record = record_from_biopython(
            bio_record,
            fallback_name=path.stem,
            warn=messages.append,
            description_includes_id=fmt is FileFormat.FASTA,
            clean_sequence_text=fmt in (FileFormat.FASTA, FileFormat.PLAIN),
            history=(provenance,),
        )
        if fmt is FileFormat.SNAPGENE:
            record = repair_reverse_origin_segments(record, data)
        if fmt is FileFormat.GENBANK and index < len(comments):
            history = _stored_history(record, comments[index], provenance, path, messages)
            # Biopython takes structured comments (``##Assembly-Data-START##`` ...) out
            # of the comment; taken from the text, they stay where they were. Only the
            # history block is left out: it lives in ``history``.
            comment = "\n".join(line.rstrip() for line in without_history(comments[index]))
            metadata = dataclasses.replace(record.metadata, comment=comment.strip())
            record = dataclasses.replace(record, history=history, metadata=metadata)
        records.append(record)

    return ImportResult(path, fmt, tuple(records), tuple(dict.fromkeys(messages)))


def _read_abif_record(
    data: bytes, path: Path, fmt: FileFormat, provenance: HistoryEntry, messages: list[str]
) -> ImportResult:
    """The base calls of an ABIF file as a record. The tags are read by ``core/io/abif.py``,
    which copes with what Biopython's parser does not (a missing ``PBAS2``, say); what it
    reports about the base calls is passed on, what it says about curves and qualities is
    not, because the record has neither."""
    from core.io._abif_directory import read_directory
    from core.io.abif import trace_from_tags

    try:
        tags, damaged = read_directory(data)
    except SequenceFileError as exc:
        raise SequenceFileError(f"{path.name}: {exc}") from exc
    messages.extend(Message("io.in_file", file=path.name, message=problem) for problem in damaged)
    trace_messages: list[str] = []
    trace = trace_from_tags(tags, path.stem, path.name, trace_messages.append)
    messages.extend(message for message in trace_messages if _about_base_calls(message))
    record = record_from_bases(
        trace.bases, name=path.stem, warn=messages.append, history=(provenance,)
    )
    messages.append(Message("io.abif_as_sequence", file=path.name))
    return ImportResult(path, fmt, (record,), tuple(dict.fromkeys(messages)))


def _about_base_calls(message: str) -> bool:
    """Whether a message of ``trace_from_tags`` concerns the bases (and so the record)."""
    return "base calls" in message


def _genbank_comments(text: str) -> list[list[str]]:
    """The COMMENT lines of every record of a GenBank file, without the 12 columns of
    the keyword, in the order of the records."""
    comments: list[list[str]] = [[]]
    in_comment = False
    for line in text.split("\n"):
        if line.startswith("//"):
            comments.append([])
            in_comment = False
        elif line.startswith("COMMENT"):
            in_comment = True
            comments[-1].append(line[12:])
        elif in_comment and line.startswith(" " * 12):
            comments[-1].append(line[12:])
        elif line[:1].strip():
            in_comment = False
    return comments


def _stored_history(
    record: SequenceRecord,
    comment_lines: list[str],
    provenance: HistoryEntry,
    path: Path,
    messages: list[str],
) -> tuple[HistoryEntry, ...]:
    """The history a GenBank record carries, or else the import alone.

    A file Klados wrote carries the whole history, so opening it adds no step. If another
    program changed the sequence since, the import is added as a step, with a warning.
    """
    try:
        stored = find_history(comment_lines, record.sequence)
    except HistoryFormatError as exc:
        messages.append(
            Message("io.history_unreadable", file=path.name, record=record.name, reason=str(exc))
        )
        return (provenance,)
    if stored is None:
        return (provenance,)
    if stored.sequence_matches:
        return stored.entries
    messages.append(Message("io.history_sequence_changed", file=path.name, record=record.name))
    changed = HistoryEntry(
        OPERATION_IMPORT_CHANGED,
        provenance.summary + CHANGED_OUTSIDE,
        provenance.inputs,
        provenance.timestamp,
    )
    return (*stored.entries, changed)


def _first_paragraph(exc: Exception) -> str:
    """The gist of a parser error; some run on for paragraphs of advice to programmers."""
    paragraph = str(exc).strip().split("\n\n", 1)[0]
    return " ".join(paragraph.split()) or type(exc).__name__


def _decode(data: bytes, path: Path, messages: list[str]) -> str:
    """Decode a text file and normalise its line endings.

    Sequence files are nominally ASCII, but notes and comments often contain characters
    in whatever encoding the writing program used.
    """
    data = data.removeprefix(_UTF8_BOM)
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError:
        text = data.decode("cp1252", errors="replace")
        messages.append(Message("io.not_utf8", file=path.name))
    return text.replace("\r\n", "\n").replace("\r", "\n")
