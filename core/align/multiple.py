"""Multiple alignment with MAFFT, run as a program of its own.

MAFFT (Katoh and Standley 2013) is not linked; it is started as a separate process, as
THIRD_PARTY_NOTICES.md says. The rules:

- **Finding MAFFT.** In this order: a program the user named (the ``mafft.bat`` or the
  folder of the Windows package, or any ``mafft`` executable), the Windows package the
  installer puts next to Klados (``mafft-win``), and ``mafft`` on the search path (Linux,
  macOS, a developer's machine). Without one, :func:`find_mafft` gives ``None`` and the
  window says so; nothing else depends on it.
- **The Windows package** is MAFFT with a part of MSYS (``bash.exe`` and Unix tools). It
  is started as its ``mafft.bat`` does, without the batch file: ``usr/bin/bash.exe
  /usr/bin/mafft`` with ``/usr/bin`` first on the path and ``MAFFT_BINARIES`` set, so
  that no console window and no code page change are involved.
- **The call.** ``mafft --auto --quiet --thread -1`` (MAFFT picks the method by size; all
  physical cores), ``--nuc`` for DNA, ``--amino --anysymbol`` for protein (otherwise MAFFT
  stops at U, O or ``*``). Instead of ``--auto`` a method can be named (:class:`MafftMethod`);
  the options are those of MAFFT's manual. The input is written to a temporary folder as
  ``input.fasta`` and given by that relative name, with the folder as working directory, so
  that no Windows path has to pass through MSYS. Sequences are named ``s0``, ``s1``, ...; names
  of the user's never reach MAFFT.
- **Reading the result.** MAFFT writes DNA in lower case and may turn letters it does not
  know into others. Each aligned row is checked to hold exactly as many residues as its
  sequence, in the same order of names, and the letters are then put back from the
  sequence itself: the alignment only contributes where the gaps are. Anything else is an
  error, never a silently changed sequence.
- **Circular DNA.** Like the pairwise alignment, circular molecules can be turned onto the
  first circular one before aligning (``orient_circular``: rotation and strand), so that
  plasmids written from different origins line up.
- **Strands.** With ``adjust_direction`` MAFFT (``--adjustdirection``, 6-mers against the
  first sequence) reads DNA on the other strand where that fits better and marks the
  sequence with ``_R_``; the source is then turned the same way (``AlignSource.oriented``),
  so that its positions are still those of the original, and a note says so.
- **Consensus.** Per column the residue that more than half of all sequences have (gaps
  count as sequences without it); for DNA without such a majority, the IUPAC code of the
  bases present; for protein ``X``; ``-`` where more than half have a gap. A column is
  **conserved** (``*``) when every sequence has the same certain residue there.
- **Identity** of two sequences is the share of identical columns among the columns where
  at least one of them has a residue, so that a sequence that is only part of another is
  not counted as identical (as EMBOSS counts for a pair).
"""

from __future__ import annotations

import enum
import os
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Final

from core.align.pairwise import SequenceKind, guess_kind, orient_circular
from core.align.sources import AlignSource
from core.model.alphabet import IUPAC_BASES

MAFFT_FOLDER: Final = "mafft-win"
HOMEBREW_PATH: Final = "/opt/homebrew/bin:/usr/local/bin"  # Apple silicon, Intel
INPUT_NAME: Final = "input.fasta"
DEFAULT_TIMEOUT: Final = 600.0
MIN_SEQUENCES: Final = 2

_DEFINITE_DNA: Final = frozenset("ACGT")
_INVERSE_IUPAC: Final = {frozenset(bases): code for code, bases in IUPAC_BASES.items()}


class MafftMethod(enum.Enum):
    """How MAFFT aligns. The last three are its accurate methods, for up to some 200
    sequences; they differ in what they expect of the sequences."""

    AUTO = "auto"  # MAFFT picks by the size of the input
    FAST = "FFT-NS-2"  # progressive only
    LOCAL = "L-INS-i"  # one alignable stretch, different ends
    GLOBAL = "G-INS-i"  # alignable from end to end, similar lengths
    LARGE_GAPS = "E-INS-i"  # several stretches with long gaps between, as cDNA and genome

    @property
    def arguments(self) -> list[str]:
        return list(_METHOD_ARGUMENTS[self])


_METHOD_ARGUMENTS: Final = {
    MafftMethod.AUTO: ("--auto",),
    MafftMethod.FAST: ("--retree", "2", "--maxiterate", "0"),
    MafftMethod.LOCAL: ("--localpair", "--maxiterate", "1000"),
    MafftMethod.GLOBAL: ("--globalpair", "--maxiterate", "1000"),
    MafftMethod.LARGE_GAPS: ("--ep", "0", "--genafpair", "--maxiterate", "1000"),
}
REVERSED_PREFIX: Final = "_R_"


class MultipleAlignmentError(RuntimeError):
    """MAFFT could not be run, or gave something that is not an alignment of the input."""


@dataclass(frozen=True, slots=True)
class MafftProgram:
    """How to start MAFFT: an executable, or the Windows package (``root`` holds
    ``usr/bin/bash.exe`` and ``usr/bin/mafft``)."""

    executable: Path
    root: Path | None = None

    @property
    def is_package(self) -> bool:
        return self.root is not None

    def command(self, arguments: Sequence[str]) -> list[str]:
        if self.root is not None:
            return [str(self.root / "usr" / "bin" / "bash.exe"), "/usr/bin/mafft", *arguments]
        return [str(self.executable), *arguments]

    def environment(self, base: Mapping[str, str]) -> dict[str, str]:
        environment = dict(base)
        if self.root is not None:
            # As mafft.bat sets it up; MSYS maps /usr/bin to the package's own folder.
            environment["PATH"] = "/usr/bin/" + os.pathsep + environment.get("PATH", "")
            environment["MAFFT_BINARIES"] = "/usr/lib/mafft"
        return environment


def _package_root(path: Path) -> Path | None:
    """The folder of the Windows package that ``path`` is, or is the mafft.bat of."""
    folder = path if path.is_dir() else path.parent
    if (folder / "usr" / "bin" / "bash.exe").is_file() and (
        folder / "usr" / "bin" / "mafft"
    ).is_file():
        return folder
    return None


def find_mafft(configured: Path | None = None, bundled: Sequence[Path] = ()) -> MafftProgram | None:
    """The MAFFT to run; see the head of this module. ``bundled`` are the folders the
    Windows package may lie in (next to the program)."""
    if configured is not None and str(configured):
        configured = Path(configured)
        root = _package_root(configured)
        if root is not None:
            return MafftProgram(root / "mafft.bat", root)
        if configured.is_file():
            return MafftProgram(configured)
    for folder in bundled:
        root = _package_root(Path(folder) / MAFFT_FOLDER)
        if root is not None:
            return MafftProgram(root / "mafft.bat", root)
    found = shutil.which("mafft")
    if found is None and sys.platform == "darwin":
        # A program started from the Finder has the search path of the system, not Homebrew's.
        found = shutil.which("mafft", path=HOMEBREW_PATH)
    if found and not (sys.platform == "win32" and found.lower().endswith(".bat")):
        return MafftProgram(Path(found))
    return None


def mafft_arguments(
    kind: SequenceKind,
    method: MafftMethod = MafftMethod.AUTO,
    *,
    adjust_direction: bool = False,
) -> list[str]:
    arguments = [*method.arguments, "--quiet", "--thread", "-1"]
    if adjust_direction and kind is SequenceKind.DNA:
        arguments.append("--adjustdirection")
    arguments += ["--nuc"] if kind is SequenceKind.DNA else ["--amino", "--anysymbol"]
    return [*arguments, INPUT_NAME]


def input_text(sources: Sequence[AlignSource]) -> str:
    """The FASTA text MAFFT gets: the sequences named s0, s1, ... in order."""
    return "".join(f">s{index}\n{source.sequence}\n" for index, source in enumerate(sources))


# ---------------------------------------------------------------------- the result


@dataclass(frozen=True, slots=True)
class MultipleAlignment:
    """Sequences aligned column by column; ``rows`` hold the letters of each source (as
    aligned, with ``-`` in gaps). ``notes`` say what was done to the sources."""

    sources: tuple[AlignSource, ...]
    rows: tuple[str, ...]
    kind: SequenceKind
    notes: tuple[str, ...] = ()
    _cache: dict = field(default_factory=dict, compare=False, repr=False)

    def __len__(self) -> int:
        return len(self.rows[0]) if self.rows else 0

    def forget(self) -> None:
        """Drop what was calculated; it is calculated again when it is asked for."""
        self._cache.clear()

    @property
    def names(self) -> tuple[str, ...]:
        return tuple(source.name for source in self.sources)

    def residue_indices(self, row: int) -> tuple[int, ...]:
        """Per column the position in the sequence of ``row`` (``-1`` in a gap)."""
        key = ("indices", row)
        if key not in self._cache:
            indices, count = [], 0
            for letter in self.rows[row]:
                if letter == "-":
                    indices.append(-1)
                else:
                    indices.append(count)
                    count += 1
            self._cache[key] = tuple(indices)
        return self._cache[key]

    def consensus(self) -> str:
        """See the head of this module."""
        if "consensus" not in self._cache:
            self._cache["consensus"] = "".join(
                _consensus_letter(column, self.kind) for column in zip(*self.rows, strict=True)
            )
        return self._cache["consensus"]

    def conservation(self) -> str:
        """``*`` where every sequence has the same certain residue, a blank elsewhere."""
        if "conservation" not in self._cache:
            self._cache["conservation"] = "".join(
                "*" if _conserved(column, self.kind) else " "
                for column in zip(*self.rows, strict=True)
            )
        return self._cache["conservation"]

    @property
    def conserved_columns(self) -> int:
        return self.conservation().count("*")

    def differs_from_consensus(self, row: int) -> tuple[bool, ...]:
        """Per column, whether ``row`` has something else than the consensus there."""
        key = ("differs", row)
        if key not in self._cache:
            consensus = self.consensus()
            self._cache[key] = tuple(
                _canonical(letter) != _canonical(common)
                for letter, common in zip(self.rows[row], consensus, strict=True)
            )
        return self._cache[key]

    def identity(self, first: int, second: int) -> float:
        """See the head of this module; 1 for a sequence with itself."""
        identical = covered = 0
        for x, y in zip(self.rows[first], self.rows[second], strict=True):
            if x == "-" and y == "-":
                continue
            covered += 1
            if x != "-" and _canonical(x) == _canonical(y) and _certain(x, self.kind):
                identical += 1
        return identical / covered if covered else 0.0


def _canonical(letter: str) -> str:
    return "T" if letter == "U" else letter


def _certain(letter: str, kind: SequenceKind) -> bool:
    letter = _canonical(letter)
    return letter in _DEFINITE_DNA if kind is SequenceKind.DNA else letter not in "X-"


def _conserved(column: Sequence[str], kind: SequenceKind) -> bool:
    first = _canonical(column[0])
    return _certain(first, kind) and all(_canonical(letter) == first for letter in column)


def _consensus_letter(column: Sequence[str], kind: SequenceKind) -> str:
    counts = Counter(_canonical(letter) for letter in column)
    letter, count = counts.most_common(1)[0]
    if 2 * count > len(column):
        return letter
    if 2 * counts.get("-", 0) > len(column):
        return "-"
    if kind is SequenceKind.PROTEIN:
        return "X"
    bases: set[str] = set()
    for code in counts:
        if code != "-":
            bases |= set(IUPAC_BASES.get(code, "ACGT"))
    return _INVERSE_IUPAC.get(frozenset(bases), "N") if bases else "-"


def parse_output(
    text: str, sources: Sequence[AlignSource], kind: SequenceKind, notes: Sequence[str] = ()
) -> MultipleAlignment:
    """The alignment from MAFFT's FASTA output, with the letters of the sources.

    Raises:
        MultipleAlignmentError: if the output is not an alignment of exactly these
            sequences.
    """
    rows: dict[str, list[str]] = {}
    order: list[str] = []
    turned: set[str] = set()
    current: list[str] | None = None
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0] if line[1:].split() else ""
            if kind is SequenceKind.DNA and name.startswith(REVERSED_PREFIX):
                name = name.removeprefix(REVERSED_PREFIX)
                turned.add(name)
            current = rows.setdefault(name, [])
            order.append(name)
        elif line and current is not None:
            current.append(line)
    expected = [f"s{index}" for index in range(len(sources))]
    if sorted(order) != sorted(expected) or len(order) != len(expected):
        raise MultipleAlignmentError(
            f"MAFFT returned {len(order)} sequences for {len(sources)}; the output is not "
            "an alignment of the input"
        )
    aligned: list[str] = []
    shown: list[AlignSource] = []
    notes = list(notes)
    width = None
    for name, source in zip(expected, sources, strict=True):
        if name in turned:
            source = source.oriented(source.rotation, not source.reverse)
            notes.append(f"{source.name} is read on its other strand")
        shown.append(source)
        row = "".join(rows[name])
        if width is None:
            width = len(row)
        elif len(row) != width:
            raise MultipleAlignmentError("the rows MAFFT returned are not equally long")
        residues = len(row) - row.count("-")
        if residues != len(source.sequence):
            raise MultipleAlignmentError(
                f"MAFFT returned {residues} residues for {source.name}, which has "
                f"{len(source.sequence)}"
            )
        letters = iter(source.sequence)
        aligned.append("".join("-" if c == "-" else next(letters) for c in row))
    return MultipleAlignment(tuple(shown), tuple(aligned), kind, tuple(notes))


def alignment_from_rows(
    rows: Sequence[tuple[str, str]], notes: Sequence[str] = ()
) -> MultipleAlignment:
    """An alignment read from a file (``core/io/alignment.py``): names and letters with
    gaps. DNA or protein is guessed from all rows together. The sources have no origin.

    Raises:
        ValueError: if the rows are fewer than two, unequally long or without residues.
    """
    if len(rows) < MIN_SEQUENCES:
        raise ValueError("an alignment needs at least two sequences")
    if len({len(letters) for _, letters in rows}) > 1:
        raise ValueError("the rows of an alignment must be equally long")
    residues = [letters.replace("-", "") for _, letters in rows]
    if not all(residues):
        raise ValueError("each row of an alignment needs a residue")
    kind = guess_kind("".join(residues))
    sources = tuple(
        AlignSource(name, letters, kind) for (name, _), letters in zip(rows, residues, strict=True)
    )
    return MultipleAlignment(sources, tuple(letters for _, letters in rows), kind, tuple(notes))


# ---------------------------------------------------------------------- preparing and running


def prepare_sources(
    sources: Sequence[AlignSource], kind: SequenceKind, *, match_origins: bool = True
) -> tuple[list[AlignSource], list[str]]:
    """Check the sources and, for circular DNA, turn them onto the first circular one.
    Returns the sources to align and notes about what was done.

    Raises:
        ValueError: with fewer than two sequences, or one of the wrong kind.
    """
    if len(sources) < MIN_SEQUENCES:
        raise ValueError("a multiple alignment needs at least two sequences")
    for source in sources:
        if not source.sequence:
            raise ValueError(f"{source.name} has no sequence")
        if source.kind is not kind:
            raise ValueError(
                f"{source.name} is {'DNA' if source.kind is SequenceKind.DNA else 'a protein'}; "
                f"all sequences must be {'DNA' if kind is SequenceKind.DNA else 'proteins'}"
            )
    prepared = list(sources)
    notes: list[str] = []
    if match_origins and kind is SequenceKind.DNA:
        anchor = next((source for source in prepared if source.circular), None)
        for index, source in enumerate(prepared):
            if anchor is None or source is anchor or not source.circular:
                continue
            orientation = orient_circular(anchor.sequence, source.original)
            if not orientation.votes:
                notes.append(f"{source.name}: no stretch in common with {anchor.name}")
                continue
            if orientation.rotation or orientation.reverse:
                turned = source.oriented(orientation.rotation, orientation.reverse)
                prepared[index] = turned
                strand = " on its other strand" if orientation.reverse else ""
                notes.append(
                    f"{source.name} is read{strand} from base {turned.original_index(0) + 1}, "
                    f"to match {anchor.name}"
                )
    return prepared, notes


def write_input(folder: Path, sources: Sequence[AlignSource]) -> Path:
    path = Path(folder) / INPUT_NAME
    path.write_text(input_text(sources), encoding="utf-8", newline="\n")
    return path


def run_mafft(
    program: MafftProgram,
    sources: Sequence[AlignSource],
    kind: SequenceKind,
    *,
    method: MafftMethod = MafftMethod.AUTO,
    match_origins: bool = True,
    adjust_direction: bool = False,
    timeout: float = DEFAULT_TIMEOUT,
) -> MultipleAlignment:
    """Align the sources with MAFFT and wait for it. The window starts MAFFT itself, so
    that it can be cancelled; this is for scripts and tests.

    Raises:
        ValueError: for sources that cannot be aligned together.
        MultipleAlignmentError: if MAFFT fails, takes too long or gives no alignment.
    """
    prepared, notes = prepare_sources(sources, kind, match_origins=match_origins)
    with tempfile.TemporaryDirectory(prefix="klados-mafft-") as folder:
        write_input(Path(folder), prepared)
        try:
            done = subprocess.run(
                program.command(mafft_arguments(kind, method, adjust_direction=adjust_direction)),
                cwd=folder,
                env=program.environment(os.environ),
                capture_output=True,
                timeout=timeout,
                check=False,
                **_hidden_window(),
            )
        except subprocess.TimeoutExpired as error:
            raise MultipleAlignmentError(f"MAFFT took longer than {timeout:.0f} s") from error
        except OSError as error:
            raise MultipleAlignmentError(f"MAFFT could not be started: {error}") from error
    output = done.stdout.decode("utf-8", errors="replace")
    if done.returncode != 0 or not output.strip():
        message = done.stderr.decode("utf-8", errors="replace").strip().splitlines()
        raise MultipleAlignmentError(
            f"MAFFT stopped (exit {done.returncode})" + (f": {message[-1]}" if message else "")
        )
    return parse_output(output, prepared, kind, notes)


def _hidden_window() -> dict:
    """On Windows, no console window flashes up for MAFFT."""
    if sys.platform == "win32":
        return {"creationflags": subprocess.CREATE_NO_WINDOW}
    return {}
