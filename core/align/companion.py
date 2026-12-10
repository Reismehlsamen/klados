"""The alignments of a sequence file, kept in a file beside it.

The alignments made while a file is shown are listed under its tab
(``gui/alignment_history.py``). So that they are there again when the file is opened next
time, they are written to ``<file name>.alignments`` in the same folder (``pUC19.gb`` gives
``pUC19.gb.alignments``), as JSON in UTF-8. The sequence file itself is not touched, so it
stays readable for any other program.

Rules:

- **Sanger reads** are kept as the file they were read from, their name and a hash of their
  bases (which tells reads of the same name in one file apart); opening reads the file
  again (``read_traces``). The path is kept relative to the folder and absolute,
  so that the reads are found when the folder moves as a whole and when only the sequence
  file moves. A read whose file is gone or no longer holds a read of that name is left out
  with a warning; so is one whose name occurs more than once there and whose bases match
  none of them, because which of them was meant is not known.
- **Pairwise** and **multiple** alignments are kept whole: the sources with their letters,
  and the columns (pairwise) or rows with gaps (multiple). Nothing is aligned again.
- A source taken from a record of the file keeps its origin as the number of that record
  (the first with the same sequence when written), so that a click selects bases again.
  One from another file, or from a record changed since, keeps none: it is shown but
  selects nothing.
- An entry that cannot be read back is left out with a warning; the others are kept. A file
  of a newer version, or no JSON, is not read, with a warning.
- Writing goes to a temporary file that then replaces the old one, so that a failed write
  leaves the old one whole. Without alignments the file is removed.
"""

from __future__ import annotations

import contextlib
import json
import os
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from core.align.multiple import MultipleAlignment
from core.align.pairwise import (
    AlignMode,
    PairwiseSettings,
    SequenceKind,
    pairwise_from_columns,
)
from core.align.sources import AlignSource, PairwiseRun, SourceOrigin
from core.io import SequenceFileError, read_traces
from core.io.history_comment import sequence_hash
from core.messages import Message
from core.model import SequenceRecord, Strand, Trace
from core.model.location import Segment

SUFFIX = ".alignments"
FORMAT = "klados-alignments"
# The name before 04.12.2026 (the program was called Virga): files written then are still read.
_LEGACY_FORMAT = "virga-alignments"
VERSION = 1

Content = tuple[Trace, ...] | PairwiseRun | MultipleAlignment


@dataclass(frozen=True, slots=True)
class StoredAlignment:
    """One alignment of the list; ``made`` is when it was made, as ISO 8601 text."""

    content: Content
    made: str = ""


def companion_path(path: Path) -> Path:
    """The file beside ``path`` that holds its alignments."""
    return path.with_name(path.name + SUFFIX)


# ---------------------------------------------------------------------- writing


def write_companion(
    path: Path, alignments: Sequence[StoredAlignment], records: Sequence[SequenceRecord]
) -> None:
    """Keep the alignments of the sequence file at ``path``, newest first; ``records`` are
    its records, to which sources may point.

    Raises:
        OSError: if the file cannot be written or removed.
    """
    target = companion_path(path)
    if not alignments:
        target.unlink(missing_ok=True)
        return
    data = {
        "format": FORMAT,
        "version": VERSION,
        "alignments": [_entry(stored, records, target.parent) for stored in alignments],
    }
    temporary = target.with_name(target.name + ".tmp")
    temporary.write_text(json.dumps(data, ensure_ascii=False), encoding="utf-8")
    temporary.replace(target)


def _entry(stored: StoredAlignment, records: Sequence[SequenceRecord], folder: Path) -> dict:
    content = stored.content
    if isinstance(content, PairwiseRun):
        alignment = content.alignment
        settings = alignment.settings
        return {
            "kind": "pairwise",
            "made": stored.made,
            "settings": {
                "kind": settings.kind.value,
                "mode": settings.mode.value,
                "matrix": settings.matrix,
                "gap_open": settings.gap_open,
                "gap_extend": settings.gap_extend,
                "match": settings.match,
                "mismatch": settings.mismatch,
            },
            "score": alignment.score,
            "first": _source(content.first, records),
            "second": _source(content.second, records),
            "first_columns": list(alignment.first_columns),
            "second_columns": list(alignment.second_columns),
            "notes": list(content.notes),
        }
    if isinstance(content, MultipleAlignment):
        return {
            "kind": "multiple",
            "made": stored.made,
            "sequence_kind": content.kind.value,
            "sources": [_source(source, records) for source in content.sources],
            "rows": list(content.rows),
            "notes": list(content.notes),
        }
    return {
        "kind": "sequencing",
        "made": stored.made,
        "reads": [_read(read, folder) for read in content],
    }


def _read(read: Trace, folder: Path) -> dict:
    entry = {"name": read.name, "hash": sequence_hash(read.bases), "path": read.source}
    if read.source:
        with contextlib.suppress(ValueError):  # another drive under Windows: absolute only
            entry["relative"] = Path(os.path.relpath(read.source, folder)).as_posix()
    return entry


def _source(source: AlignSource, records: Sequence[SequenceRecord]) -> dict:
    entry: dict = {
        "name": source.name,
        "sequence": source.sequence,
        "kind": source.kind.value,
        "circular": source.circular,
        "rotation": source.rotation,
        "reverse": source.reverse,
    }
    origin = source.origin
    if origin is not None:
        index = next(
            (i for i, record in enumerate(records) if record.sequence == origin.record.sequence),
            None,
        )
        if index is not None:
            entry["origin"] = {
                "record": index,
                "pieces": [[piece.start, piece.end, int(piece.strand)] for piece in origin.pieces],
                "unit": origin.unit,
                "offset": origin.offset,
            }
    return entry


# ---------------------------------------------------------------------- reading


def read_companion(
    path: Path, records: Sequence[SequenceRecord]
) -> tuple[list[StoredAlignment], list[str]]:
    """The alignments kept beside the sequence file at ``path``, newest first, and the
    warnings to show; none if there is no such file."""
    source = companion_path(path)
    if not source.is_file():
        return [], []
    try:
        data = json.loads(source.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        return [], [f"{source.name}: the alignments could not be read ({exc})."]
    if (
        not isinstance(data, dict)
        or data.get("format") not in (FORMAT, _LEGACY_FORMAT)
        or not isinstance(data.get("alignments", []), list)
    ):
        return [], [f"{source.name}: not a list of alignments; nothing was read."]
    if not isinstance(data.get("version"), int) or data["version"] > VERSION:
        return [], [f"{source.name}: written by a newer Klados; nothing was read."]
    stored: list[StoredAlignment] = []
    warnings: list[str] = []
    traces: dict[Path, tuple[Trace, ...] | None] = {}
    for number, entry in enumerate(data.get("alignments", ()), start=1):
        try:
            content = _content(entry, records, source.parent, traces, warnings)
        except (KeyError, TypeError, ValueError, IndexError) as exc:
            warnings.append(
                Message(
                    "companion.alignment_unreadable",
                    file=source.name,
                    number=number,
                    reason=str(exc),
                )
            )
            continue
        if content is not None:
            stored.append(StoredAlignment(content, str(entry.get("made", ""))))
    return stored, warnings


def _content(
    entry: dict,
    records: Sequence[SequenceRecord],
    folder: Path,
    traces: dict[Path, tuple[Trace, ...] | None],
    warnings: list[str],
) -> Content | None:
    kind = entry["kind"]
    if kind == "pairwise":
        given = entry["settings"]
        settings = PairwiseSettings(
            SequenceKind(given["kind"]),
            AlignMode(given["mode"]),
            str(given["matrix"]),
            float(given["gap_open"]),
            float(given["gap_extend"]),
            float(given["match"]),
            float(given["mismatch"]),
        )
        first = _read_source(entry["first"], records)
        second = _read_source(entry["second"], records)
        alignment = pairwise_from_columns(
            first.sequence,
            second.sequence,
            settings,
            float(entry["score"]),
            [int(column) for column in entry["first_columns"]],
            [int(column) for column in entry["second_columns"]],
        )
        return PairwiseRun(alignment, first, second, tuple(map(str, entry.get("notes", ()))))
    if kind == "multiple":
        sources = tuple(_read_source(source, records) for source in entry["sources"])
        rows = tuple(str(row) for row in entry["rows"])
        if len(rows) != len(sources) or len(sources) < 2 or len({len(row) for row in rows}) > 1:
            raise ValueError("rows and sequences do not match")
        if any(
            row.replace("-", "") != source.sequence
            for row, source in zip(rows, sources, strict=True)
        ):
            raise ValueError("a row does not hold the letters of its sequence")
        return MultipleAlignment(
            sources,
            rows,
            SequenceKind(entry["sequence_kind"]),
            tuple(map(str, entry.get("notes", ()))),
        )
    if kind == "sequencing":
        reads = []
        for read in entry["reads"]:
            found = _find_read(read, folder, traces)
            if found is None:
                warnings.append(
                    Message("companion.read_missing", read=read["name"], path=read["path"])
                    if read.get("path")
                    else Message("companion.read_missing_no_path", read=read["name"])
                )
            else:
                reads.append(found)
        return tuple(reads) or None
    raise ValueError(f"unknown kind {kind!r}")


def _read_source(entry: dict, records: Sequence[SequenceRecord]) -> AlignSource:
    origin = None
    given = entry.get("origin")
    if given is not None:
        index = int(given["record"])
        if index < 0:
            raise ValueError("a source names no record of the file")
        record = records[index]
        pieces = tuple(Segment(int(a), int(b), Strand(int(c))) for a, b, c in given["pieces"])
        if any(piece.end > len(record) for piece in pieces):
            raise ValueError("a source lies outside its record")
        origin = SourceOrigin(record, pieces, int(given["unit"]), int(given["offset"]))
    return AlignSource(
        str(entry["name"]),
        str(entry["sequence"]),
        SequenceKind(entry["kind"]),
        origin,
        bool(entry["circular"]),
        int(entry["rotation"]),
        bool(entry["reverse"]),
    )


def _find_read(
    entry: dict, folder: Path, traces: dict[Path, tuple[Trace, ...] | None]
) -> Trace | None:
    candidates = []
    if entry.get("relative"):
        candidates.append(folder / entry["relative"])
    if entry.get("path"):
        candidates.append(Path(entry["path"]))
    for candidate in candidates:
        if candidate not in traces:
            try:
                traces[candidate] = read_traces(candidate).traces if candidate.is_file() else None
            except SequenceFileError:
                traces[candidate] = None
        named = [t for t in traces[candidate] or () if t.name == entry["name"]]
        # Reads of the same name in one file are told apart by their bases; with several of
        # them and no match, the read is left out rather than guessed.
        found = next(
            (t for t in named if sequence_hash(t.bases) == entry.get("hash")),
            named[0] if len(named) == 1 else None,
        )
        if found is not None:
            return found
    return None
