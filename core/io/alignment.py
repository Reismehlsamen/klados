"""Reading and writing alignments as aligned FASTA, in the Clustal format and for Clone Manager.

Clone Manager alignments (``.am4``) are described in ``core/io/_clonemanager.py``; their
rows go through the same checks, but keep their names as they are.

The other two take rows of equal length, a name and the letters with ``-`` in gaps:

- **FASTA**: one record per row, the gaps kept, 60 letters per line.
- **Clustal**: the header ``CLUSTAL W (1.83) multiple sequence alignment``, then blocks
  of 60 columns, one line per row with its name in front, and under each block the
  conservation line (``*`` identical, ``:`` similar, blank otherwise) if one is given.
  Names are padded to a common width; Clustal names cannot contain blanks.

Names must not be empty and cannot contain blanks in either of the two; such names are
written with ``_`` and two rows of the same name get ``_2``, ``_3``; each change is
returned as a warning, as everywhere in ``core/io``. Files are written atomically.

Read is what other programs write, too: which format it is says the content, not the
suffix (Clustal files start with ``CLUSTAL`` or, from MUSCLE, with ``MUSCLE``). Rows must
be equally long and there must be at least two, otherwise the file is no alignment. ``.``
and ``~`` are read as gaps, as a warning says, letters become upper case, and rows of
nothing but gaps are left out with a warning. A FASTA name is the whole title line. In
Clustal, the counts some programs write at the end of a line and the conservation lines
are not needed and left out; the rows of every block must be the same in the same order,
so that two rows of one name stay two rows.
"""

from __future__ import annotations

import enum
import re
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from core.io._clonemanager import (
    clone_manager_alignment,
    clone_manager_alignment_rows,
    is_clone_manager_alignment,
)
from core.io.formats import SequenceFileError
from core.io.writer import write_bytes_atomically, write_text_atomically
from core.messages import Message

CLONE_MANAGER_ALIGNMENT_SUFFIX = ".am4"
LINE = 60
CLUSTAL_HEADER = "CLUSTAL W (1.83) multiple sequence alignment"


class AlignmentFormat(enum.Enum):
    FASTA = "fasta"
    CLUSTAL = "clustal"
    CLONE_MANAGER = "clonemanager"

    @property
    def extensions(self) -> tuple[str, ...]:
        return {
            AlignmentFormat.FASTA: (".fasta", ".fa", ".fas"),
            AlignmentFormat.CLUSTAL: (".aln", ".clustal"),
            AlignmentFormat.CLONE_MANAGER: (CLONE_MANAGER_ALIGNMENT_SUFFIX,),
        }[self]


def readable_alignment_suffixes() -> tuple[str, ...]:
    """File name suffixes of the alignments ``read_alignment`` reads, with the dot."""
    return tuple(s for fmt in AlignmentFormat for s in fmt.extensions)


def is_alignment_file(path: Path) -> bool:
    """Whether a file is an alignment in a format only alignments come in (Clone Manager).

    FASTA files are left to the caller: they hold sequences as often as alignments.
    """
    try:
        with Path(path).open("rb") as handle:
            return is_clone_manager_alignment(handle.read(16))
    except OSError:
        return False


def alignment_format_for_suffix(suffix: str) -> AlignmentFormat | None:
    suffix = suffix.lower()
    for fmt in AlignmentFormat:
        if suffix in fmt.extensions:
            return fmt
    return None


def _names(names: Sequence[str]) -> tuple[list[str], list[str]]:
    written: list[str] = []
    warnings: list[str] = []
    seen: dict[str, int] = {}
    for name in names:
        identifier = "_".join(name.split()) or "untitled"
        count = seen.get(identifier, 0) + 1
        seen[identifier] = count
        if count > 1:
            identifier = f"{identifier}_{count}"
        if identifier != name:
            warnings.append(
                Message("alignment.name_changed", name=name or "(unnamed)", identifier=identifier)
            )
        written.append(identifier)
    return written, warnings


def _check(rows: Sequence[tuple[str, str]]) -> None:
    if not rows:
        raise ValueError("an alignment needs at least one row")
    lengths = {len(letters) for _, letters in rows}
    if len(lengths) > 1:
        raise ValueError("the rows of an alignment must be equally long")


def fasta_alignment_text(rows: Sequence[tuple[str, str]]) -> tuple[str, list[str]]:
    """The rows as aligned FASTA, and warnings about changed names."""
    _check(rows)
    names, warnings = _names([name for name, _ in rows])
    lines: list[str] = []
    for name, (_, letters) in zip(names, rows, strict=True):
        lines.append(f">{name}")
        lines.extend(letters[i : i + LINE] for i in range(0, len(letters), LINE))
        if not letters:
            lines.append("")
    return "\n".join(lines) + "\n", warnings


def clustal_text(
    rows: Sequence[tuple[str, str]], conservation: str | None = None
) -> tuple[str, list[str]]:
    """The rows in the Clustal format, and warnings about changed names."""
    _check(rows)
    length = len(rows[0][1])
    if conservation is not None and len(conservation) != length:
        raise ValueError("the conservation line must be as long as the rows")
    names, warnings = _names([name for name, _ in rows])
    width = max(len(name) for name in names) + 6
    lines = [CLUSTAL_HEADER, "", ""]
    for start in range(0, length, LINE):
        for name, (_, letters) in zip(names, rows, strict=True):
            lines.append(name.ljust(width) + letters[start : start + LINE])
        if conservation is not None:
            lines.append(" " * width + conservation[start : start + LINE])
        lines.append("")
    return "\n".join(lines) + "\n", warnings


def write_alignment(
    path: Path,
    rows: Sequence[tuple[str, str]],
    fmt: AlignmentFormat,
    conservation: str | None = None,
) -> list[str]:
    """Write the rows to a file; returns the warnings.

    Raises:
        ValueError: if the rows are not an alignment.
        SequenceFileError: if the file cannot be written.
    """
    if fmt is AlignmentFormat.CLONE_MANAGER:
        _check(rows)
        data, warnings = clone_manager_alignment(rows)
        write_bytes_atomically(Path(path), data)
        return warnings
    if fmt is AlignmentFormat.FASTA:
        text, warnings = fasta_alignment_text(rows)
    else:
        text, warnings = clustal_text(rows, conservation)
    write_text_atomically(Path(path), text)
    return warnings


# ---------------------------------------------------------------------- reading

_CLUSTAL_START = re.compile(r"(?:CLUSTAL|MUSCLE)\b", re.IGNORECASE)
_CLUSTAL_ROW = re.compile(r"(\S+)\s+([A-Za-z*.~-]+)(?:\s+\d+)?\s*")
_CONSERVATION = re.compile(r"[\s*:.]*")
_OTHER_GAPS = str.maketrans(".~", "--")


@dataclass(frozen=True, slots=True)
class ReadAlignmentResult:
    """The rows of an alignment file, a name and the letters with ``-`` in gaps."""

    rows: tuple[tuple[str, str], ...]
    warnings: tuple[str, ...] = ()


def is_clustal(text: str) -> bool:
    return _CLUSTAL_START.match(text.lstrip()) is not None


def parse_alignment(text: str) -> ReadAlignmentResult:
    """The alignment in the text of a FASTA or Clustal file.

    Raises:
        ValueError: if the text is not an alignment; the message says why.
    """
    if is_clustal(text):
        found = _clustal_rows(text)
    elif text.lstrip().startswith(">"):
        found = _fasta_rows(text)
    else:
        raise ValueError("this is neither an aligned FASTA nor a Clustal file")
    return _checked(found, [])


def _checked(found: list[tuple[str, str]], warnings: list[str]) -> ReadAlignmentResult:
    """The rows if they make an alignment, with ``.`` and ``~`` as gaps."""
    rows: list[tuple[str, str]] = []
    other_gaps = 0
    for name, letters in found:
        odd = sorted({c for c in letters if not (c.isascii() and c.isalpha()) and c not in "-.~*"})
        if odd:
            raise ValueError(f"{name}: unexpected " + ", ".join(repr(c) for c in odd))
        other_gaps += sum(letters.count(c) for c in ".~")
        rows.append((name, letters.translate(_OTHER_GAPS).upper()))
    lengths = sorted({len(letters) for _, letters in rows})
    if len(lengths) > 1:
        raise ValueError(
            f"the rows are not equally long ({lengths[0]} to {lengths[-1]} columns), so this "
            "is not an alignment"
        )
    if other_gaps:
        warnings.append(Message("alignment.gaps_read", count=other_gaps))
    empty = [name for name, letters in rows if not letters.strip("-")]
    for name in empty:
        warnings.append(Message("alignment.only_gaps", name=name))
    rows = [row for row in rows if row[1].strip("-")]
    if len(rows) < 2:
        raise ValueError("an alignment needs at least two sequences")
    return ReadAlignmentResult(tuple(rows), tuple(warnings))


def _fasta_rows(text: str) -> list[tuple[str, str]]:
    rows: list[tuple[str, list[str]]] = []
    for line in text.splitlines():
        if line.startswith(">"):
            rows.append((line[1:].strip() or "untitled", []))
        elif rows:
            rows[-1][1].append("".join(line.split()))
    return [(name, "".join(lines)) for name, lines in rows]


def _clustal_rows(text: str) -> list[tuple[str, str]]:
    blocks: list[list[tuple[str, str]]] = [[]]
    for line in text.lstrip().splitlines()[1:]:
        # The conservation line before the rows, since it may begin with a blank or not.
        if _CONSERVATION.fullmatch(line):
            if not line.strip() and blocks[-1]:
                blocks.append([])
            continue
        row = _CLUSTAL_ROW.fullmatch(line)
        if row is None:
            raise ValueError(f"not a line of a Clustal alignment: {line.strip()!r}")
        blocks[-1].append((row[1], row[2]))
    blocks = [block for block in blocks if block]
    if not blocks:
        raise ValueError("there is no sequence in the file")
    names = [name for name, _ in blocks[0]]
    for block in blocks[1:]:
        if [name for name, _ in block] != names:
            raise ValueError("the blocks of the Clustal alignment do not hold the same sequences")
    return [
        (name, "".join(block[index][1] for block in blocks)) for index, name in enumerate(names)
    ]


def read_alignment(path: Path) -> ReadAlignmentResult:
    """The alignment in a FASTA, Clustal or Clone Manager file.

    Raises:
        SequenceFileError: if the file cannot be read or is not an alignment.
    """
    path = Path(path)
    try:
        data = path.read_bytes()
        if is_clone_manager_alignment(data):
            return _checked(*clone_manager_alignment_rows(data))
        text = data.decode("utf-8-sig")
    except (OSError, UnicodeDecodeError) as error:
        raise SequenceFileError(f"{path.name}: {error}") from error
    except ValueError as error:
        raise SequenceFileError(f"{path.name}: {error}") from error
    try:
        return parse_alignment(text)
    except ValueError as error:
        raise SequenceFileError(f"{path.name}: {error}") from error
