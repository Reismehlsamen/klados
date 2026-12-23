"""Annotating and converting a whole folder of sequence files.

``readable_files`` lists what a folder holds; ``process_files`` works through such a list
and yields one :class:`FileOutcome` per file, so a caller can show progress, stop between
files and report afterwards what happened to each of them. ``target_path`` says where one
file would go, for a caller that wants to name the consequences before the run.

Where the result goes is the one decision here that cannot be undone, so ``destination``
is a keyword without a default: ``None`` means writing back into the files themselves and
has to be written down. Before the first file is written, every target path is worked out,
and two files falling on one target name are refused rather than written over each other.

A file is only written when there is something to write: with a format chosen it is always
written (that is the conversion), with annotation alone only when a feature was added.
A run that neither annotates nor converts is a programming error.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Callable, Iterable, Iterator, Sequence
from dataclasses import dataclass
from pathlib import Path

from core.annotation import (
    DEFAULT_MIN_COVERAGE,
    DEFAULT_MIN_IDENTITY,
    FeatureLibrary,
    annotate,
    detect_features,
)
from core.io import (
    FileFormat,
    SequenceFileError,
    format_for_suffix,
    read_file,
    readable_formats,
    write_file,
)
from core.messages import Message


@dataclass(frozen=True, slots=True)
class FileOutcome:
    """What happened to one file of a run. Nothing happened where everything is at zero.

    ``warnings`` are the warnings of reading and writing it, ``error`` the reason it was
    skipped or could not be written; both are fit to show to users.
    """

    source: Path
    records: int = 0
    added: int = 0
    written: Path | None = None
    written_as: FileFormat | None = None
    warnings: tuple[str, ...] = ()
    error: str | None = None


def readable_files(folder: Path) -> tuple[list[Path], list[Path]]:
    """The files of ``folder`` Klados can read and the files it cannot, both by name.

    Only the file names are looked at, not their content: choosing a folder of a thousand
    files should not read them all. A file whose suffix promises more than its content
    holds fails in the run, where the reason is reported; one that cannot be looked at at
    all counts as a file Klados cannot read.

    Raises:
        OSError: if the folder itself cannot be read.
    """
    readable: list[Path] = []
    skipped: list[Path] = []
    for path in sorted(folder.iterdir(), key=lambda path: path.name.lower()):
        try:
            if not path.is_file():
                continue
        except OSError:
            # One file that cannot even be looked at (locked, no rights on a share) must
            # not hide the rest of the folder; it is listed as one Klados cannot use.
            skipped.append(path)
            continue
        suffix_format = format_for_suffix(path)
        if suffix_format is not None and suffix_format in readable_formats():
            readable.append(path)
        else:
            skipped.append(path)
    return readable, skipped


def process_files(
    files: Iterable[Path],
    *,
    libraries: Sequence[FeatureLibrary] = (),
    min_identity: float = DEFAULT_MIN_IDENTITY,
    min_coverage: float = DEFAULT_MIN_COVERAGE,
    write_format: FileFormat | None = None,
    destination: Path | None,
    cancelled: Callable[[], bool] | None = None,
) -> Iterator[FileOutcome]:
    """Annotate and convert ``files``, one outcome per file as it is done.

    Args:
        files: the files to work through, in the order they are given.
        libraries: feature libraries to annotate from; empty annotates nothing.
        min_identity: lowest identity of a hit, as in ``detect_features``.
        min_coverage: lowest share of an entry that has to be found.
        write_format: the format to write every file in; ``None`` keeps each file's own
            format, which fails for a format Klados cannot write.
        destination: the folder the results go into, or ``None`` to write back into the
            files themselves. The folder is made if it does not exist.
        cancelled: called between files and between library entries; once it returns true
            the run stops without writing the file it is in the middle of.

    Raises:
        ValueError: if there is nothing to do (no libraries and no format).
    """
    files = [Path(path) for path in files]
    if not libraries and write_format is None:
        raise ValueError(
            "nothing to do: give libraries to annotate with, a format to write, or both"
        )

    targets = {path: target_path(path, write_format, destination) for path in files}
    # Names that differ only in case are one file on Windows and on macOS as it is set up
    # by default; a case-sensitive file system loses the pair instead of a file.
    taken = Counter(str(target).lower() for target in targets.values())
    for path in files:
        if cancelled is not None and cancelled():
            return
        if taken[str(targets[path]).lower()] > 1:
            yield FileOutcome(
                path, error=Message("batch.name_taken", file=path.name, name=targets[path].name)
            )
            continue
        yield _one_file(
            path, targets[path], libraries, min_identity, min_coverage, write_format, cancelled
        )


def target_path(path: Path, write_format: FileFormat | None, destination: Path | None) -> Path:
    """Where ``process_files`` writes the result of ``path``, with the same arguments.

    Public so that a caller can say what a run will do before it starts without working
    the rule out a second time: a chosen format changes the suffix, so the target of
    ``clone.fasta`` written as GenBank is ``clone.gb``, in its own folder or in
    ``destination``.
    """
    name = (path.stem + write_format.extensions[0]) if write_format else path.name
    return (destination or path.parent) / name


def _one_file(
    path: Path,
    target: Path,
    libraries: Sequence[FeatureLibrary],
    min_identity: float,
    min_coverage: float,
    write_format: FileFormat | None,
    cancelled: Callable[[], bool] | None,
) -> FileOutcome:
    try:
        result = read_file(path)
    except SequenceFileError as exc:
        return FileOutcome(path, error=str(exc))

    records = list(result.records)
    added = 0
    if libraries:
        for index, record in enumerate(records):
            detections = [
                detection
                for detection in detect_features(
                    record,
                    libraries,
                    min_identity=min_identity,
                    min_coverage=min_coverage,
                    cancelled=cancelled,
                )
                if not detection.already_annotated
            ]
            records[index] = annotate(record, detections)
            added += len(detections)

    if cancelled is not None and cancelled():
        return FileOutcome(path)  # stopped in the middle of this file: it stays as it is
    if write_format is None and not added:
        return FileOutcome(path, len(records), warnings=result.warnings)

    try:
        target.parent.mkdir(parents=True, exist_ok=True)
        export = write_file(records, target, write_format or result.format)
    except (SequenceFileError, OSError) as exc:
        return FileOutcome(path, len(records), added, warnings=result.warnings, error=str(exc))
    return FileOutcome(
        path,
        len(records),
        added,
        export.path,
        export.format,
        result.warnings + export.warnings,
    )
