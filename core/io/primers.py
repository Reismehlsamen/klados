"""The lab's list of primers, kept as a FASTA file.

One entry per primer: ``>name description`` and the sequence 5'->3' on the following
lines, so that the file can be opened in any program and pasted into an order form.
FASTA because labs already keep primers that way and every tool reads it.

Reading is forgiving where nothing can go wrong and strict where it could: blanks and
line breaks inside a sequence are dropped, but an entry with anything other than IUPAC
DNA codes, an empty sequence or no name is left out with a warning, never guessed at.
Two primers may have the same name (lists grow over years); the names are only shown.

The same list goes in and out of a spreadsheet as CSV, with one column per field a
:class:`~core.model.primer.Primer` carries: ``name``, ``sequence`` and ``description``.
Length and Tm are no columns; both are computed, and the Tm belongs to the conditions it
was computed under. The first row names the columns, which may stand in any order, may
be spelled in any case and may have others among them; ``description`` may be missing. A
file without such a row is refused rather than read by position. Columns are separated by
commas or by semicolons, as a German Excel writes them; written are commas and a byte
order mark, which is what makes Excel read the file as UTF-8.
"""

from __future__ import annotations

import csv
import io
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from core.io.formats import SequenceFileError
from core.io.writer import write_text_atomically
from core.messages import Message
from core.model.primer import Primer

LINE_LENGTH = 70

#: The columns of the CSV form of the list, in the order they are written.
CSV_COLUMNS = ("name", "sequence", "description")


@dataclass(frozen=True, slots=True)
class PrimerList:
    primers: tuple[Primer, ...]
    warnings: tuple[str, ...] = ()


def primers_from_fasta(text: str, source: str = "the primer list") -> PrimerList:
    """Read primers from FASTA text; see the module header for what is left out."""
    primers: list[Primer] = []
    warnings: list[str] = []
    header: str | None = None
    lines: list[str] = []

    def finish() -> None:
        if header is None:
            return
        name, _, description = header.strip().replace("\t", " ").partition(" ")
        try:
            primers.append(Primer(name, "".join(lines), description.strip()))
        except ValueError as exc:
            warnings.append(
                Message(
                    "primers.entry_left_out",
                    source=source,
                    name=name or "(no name)",
                    reason=str(exc),
                )
            )

    for line_number, line in enumerate(text.splitlines(), start=1):
        stripped = line.strip()
        if stripped.startswith(">"):
            finish()
            header, lines = stripped[1:], []
        elif stripped and header is None:
            warnings.append(
                Message("primers.text_before_first_entry", source=source, line=line_number)
            )
        elif stripped:
            lines.append("".join(stripped.split()))
    finish()
    return PrimerList(tuple(primers), tuple(warnings))


def primers_to_fasta(primers: Sequence[Primer]) -> str:
    parts = []
    for primer in primers:
        header = primer.name if not primer.description else f"{primer.name} {primer.description}"
        parts.append(f">{header}")
        sequence = primer.sequence
        parts.extend(sequence[i : i + LINE_LENGTH] for i in range(0, len(sequence), LINE_LENGTH))
    return "\n".join(parts) + ("\n" if parts else "")


def primers_from_csv(text: str, source: str = "the primer list") -> PrimerList:
    """Read primers from CSV text; see the module header for the columns."""
    text = text.lstrip("\ufeff")
    rows = list(csv.reader(io.StringIO(text), delimiter=_delimiter(text)))
    header = [cell.strip().lower() for cell in rows[0]] if rows else []
    columns = {name: header.index(name) for name in CSV_COLUMNS if name in header}
    if "name" not in columns or "sequence" not in columns:
        return PrimerList((), (Message("primers.csv_no_header", source=source),))

    primers: list[Primer] = []
    warnings: list[str] = []
    for number, row in enumerate(rows[1:], start=2):
        if not any(cell.strip() for cell in row):
            continue  # a blank row, as a spreadsheet leaves at the end
        values = {
            name: row[index].strip() if index < len(row) else ""
            for name, index in columns.items()
        }
        try:
            primers.append(
                Primer(
                    values["name"],
                    "".join(values["sequence"].split()),
                    values.get("description", ""),
                )
            )
        except ValueError as exc:
            warnings.append(
                Message("primers.csv_row_left_out", source=source, row=number, reason=str(exc))
            )
    return PrimerList(tuple(primers), tuple(warnings))


def primers_to_csv(primers: Sequence[Primer]) -> str:
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(CSV_COLUMNS)
    for primer in primers:
        writer.writerow([primer.name, primer.sequence, primer.description])
    return out.getvalue()


def _delimiter(text: str) -> str:
    """What separates the columns, read off the header row."""
    first = text.partition("\n")[0]
    return ";" if first.count(";") > first.count(",") else ","


def read_primer_list(path: Path | str) -> PrimerList:
    """Read a primer list. A file that does not exist is an empty list.

    Raises:
        SequenceFileError: if the file exists but cannot be read as text.
    """
    path = Path(path)
    if not path.exists():
        return PrimerList(())
    return primers_from_fasta(_read_text(path), path.name)


def read_primer_csv(path: Path | str) -> PrimerList:
    """Read primers from a CSV file. Raises ``SequenceFileError``."""
    path = Path(path)
    return primers_from_csv(_read_text(path), path.name)


def _read_text(path: Path) -> str:
    try:
        return path.read_text(encoding="utf-8-sig")
    except (OSError, UnicodeDecodeError) as exc:
        raise SequenceFileError(f"Cannot read {path.name}: {exc}.") from exc


def write_primer_list(path: Path | str, primers: Sequence[Primer]) -> None:
    """Write a primer list, replacing the file. Raises ``SequenceFileError``."""
    _write(Path(path), primers_to_fasta(primers))


def write_primer_csv(path: Path | str, primers: Sequence[Primer]) -> None:
    """Write primers as CSV, replacing the file. Raises ``SequenceFileError``."""
    # The byte order mark is for Excel, which otherwise reads a CSV as Windows-1252.
    _write(Path(path), "\ufeff" + primers_to_csv(primers))


def _write(path: Path, text: str) -> None:
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise SequenceFileError(f"Cannot write {path.name}: {exc}.") from exc
    write_text_atomically(path, text)
