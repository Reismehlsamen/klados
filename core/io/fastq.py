"""Reading Sanger reads from FASTQ files.

A FASTQ read has base calls and a quality per base, but no chromatogram: it gives a
:class:`~core.model.Trace` with qualities, without peaks and curves. Only the common
layout is read: four lines per record (``@name``, bases, ``+``, qualities); a record
whose bases or qualities run over several lines is reported as damaged. Everything is
decided over the whole file, so a read is never judged differently from its neighbours.

- **Quality encoding.** The quality characters are Phred scores plus an offset, and the
  offset depends on the program that wrote the file: 33 (Sanger, Illumina 1.8 and later,
  Nanopore, PacBio) or 64 (Illumina 1.3 to 1.7; Solexa, whose scores are no Phred scores,
  also 64). The characters tell the two apart only at the edges: anything below ``;``
  (59) or above ``h`` (104) cannot be an offset of 64, so the file has 33. A file whose
  characters all lie between could be either, and a wrong guess would shift every
  quality by 31: it is **not read**, and the message says why. Characters below ``!``
  (33) or above ``~`` (126) are no quality in any encoding and make a record damaged.
- **Damaged records.** A record that does not fit the layout, whose qualities are not as
  many as its bases, or that ends the file early stops the reading there: what lies
  behind cannot be placed with confidence. The records before it are kept, with a
  warning naming the record. An empty read is left out with a warning.
- **Bases** are upper-cased, U becomes T, characters that are no nucleotide codes (a
  ``.`` or ``-`` in older files) are read as N, with a warning. The name of a read is the
  first word of its ``@`` line.
"""

from __future__ import annotations

from pathlib import Path

from core.io.formats import SequenceFileError
from core.messages import Message
from core.model import IUPAC_DNA, Trace

FASTQ_SUFFIXES = (".fastq", ".fq")

_LOWEST = 33  # "!", the lowest quality character
_HIGHEST = 126  # "~"
_NOT_PHRED_64_BELOW = 59  # ";": the lowest character of Solexa+64
_NOT_PHRED_64_ABOVE = 104  # "h": the highest of Illumina 1.3 to 1.7


def looks_like_fastq(path: Path, head: bytes) -> bool:
    """Whether a file is meant as FASTQ: by its suffix, or because its first line is an
    ``@`` line (no other supported format starts with one)."""
    return path.suffix.lower() in FASTQ_SUFFIXES or head.removeprefix(b"\xef\xbb\xbf")[:1] == b"@"


def parse_fastq(data: bytes, path: Path, warn) -> tuple[Trace, ...]:
    """The reads of a FASTQ file.

    Raises:
        SequenceFileError: if the file holds no usable read, or the encoding of its
            qualities cannot be told.
    """
    source = path.name
    text = data.removeprefix(b"\xef\xbb\xbf").decode("utf-8", errors="replace")
    records = _records(text.splitlines(), source, warn)
    if not records:
        raise SequenceFileError(f"{source} contains no reads.")
    characters = [ord(character) for _, _, quality in records for character in set(quality)]
    offset = _offset(min(characters), max(characters), source)

    traces: list[Trace] = []
    invented = 0
    for name, bases, quality in records:
        clean, unknown = _bases(bases)
        invented += unknown
        traces.append(
            Trace(
                name, clean, tuple(ord(character) - offset for character in quality), (), (), source
            )
        )
    if invented:
        warn(Message("reads.unknown_bases", source=source, count=invented))
    warn(Message("fastq.no_chromatogram", source=source))
    return tuple(traces)


def _records(lines: list[str], source: str, warn) -> list[tuple[str, str, str]]:
    records: list[tuple[str, str, str]] = []
    empty = 0
    index = 0
    while True:
        while index < len(lines) and not lines[index].strip():
            index += 1
        if index >= len(lines):
            break
        number = len(records) + empty + 1
        block = lines[index : index + 4]
        problem = _problem(block)
        if problem:
            warn(
                Message(
                    "fastq.record_broken",
                    source=source,
                    number=number,
                    problem=problem,
                    kept=len(records),
                )
            )
            break
        header, bases, _, quality = (line.rstrip("\r") for line in block)
        index += 4
        words = header[1:].split(None, 1)
        if not bases.strip():
            empty += 1
            continue
        records.append((words[0] if words else f"read{number}", bases.strip(), quality.strip()))
    if empty:
        warn(Message("fastq.empty_reads", source=source, count=empty))
    return records


def _problem(block: list[str]) -> Message | None:
    if len(block) < 4:
        return Message("fastq.cut_off")
    header, bases, plus, quality = (line.rstrip("\r") for line in block)
    if not header.startswith("@") or not plus.startswith("+"):
        return Message("fastq.not_four_lines")
    if len(bases.strip()) != len(quality.strip()):
        return Message(
            "fastq.length_mismatch", bases=len(bases.strip()), qualities=len(quality.strip())
        )
    if any(not _LOWEST <= ord(character) <= _HIGHEST for character in quality.strip()):
        return Message("fastq.bad_quality_characters")
    return None


def _offset(lowest: int, highest: int, source: str) -> int:
    if lowest < _NOT_PHRED_64_BELOW or highest > _NOT_PHRED_64_ABOVE:
        return 33
    raise SequenceFileError(
        f"{source}: the encoding of the quality values cannot be told (Phred+33 or Phred+64): "
        f"all quality characters lie between '{chr(lowest)}' and '{chr(highest)}'. The file is "
        "not read, because a wrong guess would shift every quality by 31."
    )


def _bases(text: str) -> tuple[str, int]:
    bases = text.upper().replace("U", "T")
    unknown = sum(1 for base in bases if base not in IUPAC_DNA)
    if unknown:
        bases = "".join(base if base in IUPAC_DNA else "N" for base in bases)
    return bases, unknown
