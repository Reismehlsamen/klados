"""The lab's list of primers, kept as a FASTA file.

One entry per primer: ``>name description`` and the sequence 5'->3' on the following
lines, so that the file can be opened in any program and pasted into an order form.
FASTA because labs already keep primers that way and every tool reads it.

Reading is forgiving where nothing can go wrong and strict where it could: blanks and
line breaks inside a sequence are dropped, but an entry with anything other than IUPAC
DNA codes, an empty sequence or no name is left out with a warning, never guessed at.
Two primers may have the same name (lists grow over years); the names are only shown.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from core.io.formats import SequenceFileError
from core.io.writer import write_text_atomically
from core.messages import Message
from core.model.primer import Primer

LINE_LENGTH = 70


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


def read_primer_list(path: Path | str) -> PrimerList:
    """Read a primer list. A file that does not exist is an empty list.

    Raises:
        SequenceFileError: if the file exists but cannot be read as text.
    """
    path = Path(path)
    if not path.exists():
        return PrimerList(())
    try:
        text = path.read_text(encoding="utf-8-sig")
    except (OSError, UnicodeDecodeError) as exc:
        raise SequenceFileError(f"Cannot read {path.name}: {exc}.") from exc
    return primers_from_fasta(text, path.name)


def write_primer_list(path: Path | str, primers: Sequence[Primer]) -> None:
    """Write a primer list, replacing the file. Raises ``SequenceFileError``."""
    path = Path(path)
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise SequenceFileError(f"Cannot write {path.name}: {exc}.") from exc
    write_text_atomically(path, primers_to_fasta(primers))
