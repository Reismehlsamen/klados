"""Guessing what a sequence is: a primer, a sequencing read, or anything else.

These are rules of thumb, not measurements. The result always comes with the reason, so
that it can be shown to the user, who can overrule it. Nothing in the record is changed.

- A **primer** is short, linear DNA without annotations.
- A **sequencing read** is linear, unannotated, of typical read length, and gives itself
  away by its name, its file type or by unread bases (``N``). A block of at least
  :data:`PLACEHOLDER_MIN_LENGTH` ``N`` inside the sequence is a placeholder for an
  unknown stretch (a spacer, a gap between contigs), not a base caller giving up, and
  does not count. Unread bases at the ends or scattered through the read do.
- Everything else is a plain **sequence**: plasmids, fragments, genes.
"""

from __future__ import annotations

import enum
import re
from dataclasses import dataclass

from core.model.record import SequenceRecord

PRIMER_MAX_LENGTH = 70
READ_MIN_LENGTH = PRIMER_MAX_LENGTH + 1
READ_MAX_LENGTH = 2500
PLACEHOLDER_MIN_LENGTH = 5

# File types that sequencing services deliver.
_READ_SUFFIXES = frozenset({".seq", ".ab1", ".abi", ".scf", ".phd", ".fastq", ".fq"})
# Words that mark a name as a sequencing result.
_READ_WORDS = re.compile(
    r"(?<![a-z])(seq|sequencing|sanger|read|reads|trace|premix|ab1)(?![a-z])", re.IGNORECASE
)
# Names of common sequencing primers. Services append the primer to the sample name, so
# it only counts at the end: "clone3_M13F" is a read, "pET-T7-insert" is not.
_SEQUENCING_PRIMERS = re.compile(
    r"(?<![a-z0-9])(m13|t7|t3|sp6|bgh|cmv|pjet|sv40|u6|lko)"
    r"[ _-]?(f|r|fw|fwd|rv|rev|for|forward|reverse|term|uni)?\s*$",
    re.IGNORECASE,
)
# Plate positions such as A01 or H12, set off from the rest of the name.
_PLATE_WELL = re.compile(r"(?<![a-z0-9])[a-h](0[1-9]|1[0-2])(?![a-z0-9])", re.IGNORECASE)
_N_RUN = re.compile("N+")


class RecordKind(enum.Enum):
    SEQUENCE = "sequence"
    PRIMER = "primer"
    SEQUENCING_READ = "sequencing_read"


@dataclass(frozen=True, slots=True)
class Classification:
    kind: RecordKind
    reason: str  # why, in a few words; fit to show to users


def classify(record: SequenceRecord, file_name: str = "") -> Classification:
    """Guess what a record is.

    Args:
        record: the record.
        file_name: name of the file it came from; its suffix and wording count as hints.
    """
    length = len(record)
    annotated = any(feature.type != "source" for feature in record.features)

    if record.is_circular:
        return Classification(RecordKind.SEQUENCE, "circular")
    if annotated:
        return Classification(RecordKind.SEQUENCE, "has annotated features")
    if length == 0:
        return Classification(RecordKind.SEQUENCE, "empty")

    if length <= PRIMER_MAX_LENGTH:
        if record.is_rna:
            return Classification(RecordKind.SEQUENCE, "RNA")
        return Classification(RecordKind.PRIMER, f"{length} nt, linear, no features")

    if READ_MIN_LENGTH <= length <= READ_MAX_LENGTH:
        hints = _read_hints(record, file_name)
        if hints:
            return Classification(RecordKind.SEQUENCING_READ, "; ".join(hints))
    return Classification(RecordKind.SEQUENCE, "no sign of a primer or a sequencing read")


def _read_hints(record: SequenceRecord, file_name: str) -> list[str]:
    hints = []
    suffix = file_name[file_name.rfind(".") :].lower() if "." in file_name else ""
    if suffix in _READ_SUFFIXES:
        hints.append(f"file type {suffix}")

    stem = file_name[: file_name.rfind(".")] if "." in file_name else file_name
    for text in (record.name, record.description, stem):
        found = (
            _READ_WORDS.search(text) or _SEQUENCING_PRIMERS.search(text) or _PLATE_WELL.search(text)
        )
        if found:
            hints.append(f"name contains {found.group(0).strip(' _-')!r}")
            break

    unread = _unread_bases(record.sequence)
    if unread:
        hints.append(f"{unread} unread bases (N)")
    return hints


def _unread_bases(sequence: str) -> int:
    """How many ``N`` look like unread bases rather than a placeholder block."""
    unread = 0
    for run in _N_RUN.finditer(sequence):
        inside = run.start() > 0 and run.end() < len(sequence)
        if not (inside and len(run.group()) >= PLACEHOLDER_MIN_LENGTH):
            unread += len(run.group())
    return unread
