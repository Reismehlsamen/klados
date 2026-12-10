"""Supported sequence file formats and how to recognise them."""

from __future__ import annotations

import enum
from dataclasses import dataclass
from pathlib import Path


class SequenceFileError(Exception):
    """A sequence file could not be read or written. The message is fit to show to users."""


class UnsupportedFormatError(SequenceFileError):
    """The format of a file is unknown, or cannot be used for the requested operation."""


class FileFormat(enum.Enum):
    """File formats; the value is the format name Biopython uses.

    ``PLAIN`` is bare sequence text without any header, as some sequencing services
    deliver their ``.seq`` files. Biopython has no reader for it; it is read as FASTA
    under the file name.

    ``CLONE_MANAGER`` is a Clone Manager sequence file (``.cm5``). Biopython has no
    reader for it; ``core/io/_clonemanager.py`` reads it.

    ``ABI`` is the chromatogram of a Sanger read (ABIF, ``.ab1``). Read as a record it
    gives the base calls only; ``core/io/abif.py`` reads the whole trace.
    """

    GENBANK = "genbank"
    FASTA = "fasta"
    EMBL = "embl"
    SNAPGENE = "snapgene"
    CLONE_MANAGER = "clonemanager"
    ABI = "abi"
    PLAIN = "plain"

    @property
    def label(self) -> str:
        return _INFO[self].label

    @property
    def extensions(self) -> tuple[str, ...]:
        """File name suffixes in lower case, including the dot; the first is the default."""
        return _INFO[self].extensions

    @property
    def can_write(self) -> bool:
        return _INFO[self].can_write

    @property
    def is_binary(self) -> bool:
        return _INFO[self].is_binary

    @property
    def states_topology(self) -> bool:
        """Whether a file says if a molecule is circular and what it is (DNA, RNA).

        FASTA, bare sequence text and Clone Manager files do not: their records are read
        as linear, and ``core.analysis.properties`` guesses instead.
        """
        return _INFO[self].states_topology


@dataclass(frozen=True, slots=True)
class _FormatInfo:
    label: str
    extensions: tuple[str, ...]
    can_write: bool = False
    is_binary: bool = False
    states_topology: bool = True


_INFO = {
    # .ape files written by ApE are GenBank flat files.
    FileFormat.GENBANK: _FormatInfo(
        "GenBank", (".gb", ".gbk", ".genbank", ".gbff", ".ape"), can_write=True
    ),
    FileFormat.FASTA: _FormatInfo(
        "FASTA", (".fasta", ".fa", ".fas", ".fna", ".ffn"), can_write=True, states_topology=False
    ),
    FileFormat.EMBL: _FormatInfo("EMBL", (".embl", ".emb")),
    FileFormat.SNAPGENE: _FormatInfo("SnapGene", (".dna",), is_binary=True),
    # Clone Manager files do not say whether the molecule is circular (core/io/_clonemanager.py).
    FileFormat.CLONE_MANAGER: _FormatInfo(
        "Clone Manager", (".cm5",), is_binary=True, states_topology=False
    ),
    FileFormat.ABI: _FormatInfo("ABI chromatogram", (".ab1", ".abi"), is_binary=True),
    FileFormat.PLAIN: _FormatInfo("Plain sequence", (".seq",), states_topology=False),
}

_BY_SUFFIX = {suffix: fmt for fmt, info in _INFO.items() for suffix in info.extensions}

_UTF8_BOM = b"\xef\xbb\xbf"
_SNIFF_BYTES = 4096
# What bare sequence text may consist of: nucleotide codes, position numbers as in a
# numbered listing, and alignment gaps. Anything else is not a plain sequence.
_PLAIN_SEQUENCE_CHARACTERS = frozenset("ACGTURYSWKMBDHVNacgturyswkmbdhvn0123456789-. \t")


def readable_formats() -> tuple[FileFormat, ...]:
    return tuple(FileFormat)


def writable_formats() -> tuple[FileFormat, ...]:
    return tuple(fmt for fmt in FileFormat if fmt.can_write)


def format_for_suffix(path: Path) -> FileFormat | None:
    """The format a file name suggests, or ``None`` if the suffix is unknown."""
    return _BY_SUFFIX.get(path.suffix.lower())


def detect_format(path: Path, head: bytes | None = None) -> FileFormat:
    """Work out the format of a file from its content, falling back to its suffix.

    Content wins over the suffix, because files are often saved under the wrong
    extension.

    Args:
        path: the file.
        head: the first bytes of the file, if the caller has already read them.

    Raises:
        UnsupportedFormatError: if neither content nor suffix identify a format.
        OSError: if ``head`` is not given and the file cannot be opened.
    """
    if head is None:
        with path.open("rb") as handle:
            head = handle.read(_SNIFF_BYTES)
    detected = _sniff(head[:_SNIFF_BYTES]) or format_for_suffix(path)
    if detected is None:
        raise UnsupportedFormatError(
            f"{path.name}: unknown file format. Supported are "
            + ", ".join(fmt.label for fmt in readable_formats())
            + "."
        )
    return detected


def _sniff(head: bytes) -> FileFormat | None:
    # A SnapGene file starts with a packet of type 0x09 whose payload begins "SnapGene".
    if head[:1] == b"\x09" and head[5:13] == b"SnapGene":
        return FileFormat.SNAPGENE
    if head[:4] == b"\x1aSES":
        return FileFormat.CLONE_MANAGER
    if head[:4] == b"ABIF":
        return FileFormat.ABI

    text = head.removeprefix(_UTF8_BOM).decode("latin-1")
    lines = [line for line in text.splitlines() if line.strip()]
    if not lines:
        return None
    first = lines[0]
    if first.startswith(">"):
        return FileFormat.FASTA
    if first.startswith("ID   "):
        return FileFormat.EMBL
    # GenBank release files carry a preamble before the first LOCUS line.
    if any(line.startswith("LOCUS ") for line in lines):
        return FileFormat.GENBANK
    if all(set(line) <= _PLAIN_SEQUENCE_CHARACTERS for line in lines) and any(
        character.isalpha() for character in first
    ):
        return FileFormat.PLAIN
    return None
