"""Secondary structure: how a stretch of DNA or RNA folds on itself.

This module is the only place that imports ViennaRNA (Python module ``RNA``). Klados does not
come with it and does not ask for it, because its licence (redistribution only without a fee)
is probably not compatible with the GPL. Without it everything else works, the window leaves
its commands out, :func:`is_available` says so and :func:`fold` raises
:class:`StructureUnavailable`. The module returns :class:`Fold`, never a
ViennaRNA object, so that the library can be replaced.

What is computed
================

The minimum free energy structure (Zuker), as ViennaRNA 2 computes it (Lorenz et al. 2011,
Algorithms Mol. Biol. 6, 26): for RNA with the Turner 2004 nearest neighbour energies, for
DNA with the DNA set of the Mathews group (2004), both as ViennaRNA ships them, with its
default dangling ends (``-d2``). Conditions are the temperature and the concentration of
monovalent ions, through ViennaRNA's salt correction; 1021 mM is the standard state of the
energy tables and needs no correction. Mg2+ is not part of the model: callers convert it
to an equivalent of Na+ with :func:`sodium_equivalent_mm`, as Klados does for Tm (von Ahsen
et al. 2001), which is an approximation for folding. One structure is returned; pseudoknots are not
considered.

How sure that structure is comes from the partition function over all structures (McCaskill
1990) under the same conditions: for each base the probability of the state it has in the
structure shown (paired with that partner, or unpaired), and the share of the whole
structure in the ensemble. The structure with the lowest energy is often only a few percent
of the ensemble (yeast tRNA-Phe: about 6 %); the probabilities show which parts are sure. Primers
are not folded here: their hairpins and dimers come from primer3 in
``core/analysis/primer.py``.

Rules
=====

- Whether a stretch is DNA or RNA is the caller's decision (from the record), never a
  guess from the letters: for RNA every T becomes U, for DNA every U becomes T.
- Only A, C, G and T/U are folded, in any case; other IUPAC codes are refused and named.
  At most :data:`MAX_LENGTH` bases.
- Temperatures: RNA from 0 to :data:`MAX_RNA_TEMPERATURE` °C. DNA only up to
  :data:`MAX_DNA_TEMPERATURE` °C: parts of ViennaRNA's DNA set lack enthalpies, so above
  about 45 °C its energies stop rising with the temperature (measured on 40 random
  sequences on 27.11.2026: up to 0.04 kcal/mol too low at 40 °C, 0.3 at 45, 3.2 at 60),
  which no real structure does. RNA showed this only above 90 °C.
- Na+ from :data:`MIN_SODIUM_MM` to :data:`MAX_SODIUM_MM` mM; below 10 mM the correction
  leaves hardly any structure, above 1021 mM the tables were not measured.
- The open chain has a free energy of 0; a stretch that cannot do better stays unfolded:
  ΔG 0, no pairs.
- Positions are 0-based in the folded stretch; ``pairs`` holds (i, j) with i < j, sorted.
  ΔG is in kcal/mol, rounded to 0.01; probabilities are rounded to 0.0001, pair
  probabilities below :data:`PROBABILITY_CUTOFF` are left out of the sums.

Running time
============

ViennaRNA holds Python's interpreter lock while it folds, so a thread would freeze the
program. The user interface therefore runs the fold as a separate process through
:func:`main` (``python -m core.analysis.structure IN OUT``, or the packaged program with
``--fold-worker IN OUT``), which can also be stopped. :func:`estimate_seconds` gives the
expected time from a table measured with ViennaRNA 2.8.0 (27.11.2026, development
container, one random sequence per length, structure and partition function together; the
partition function is most of it); :func:`calibrate` measures how much faster or slower the
computer at hand is.
"""

from __future__ import annotations

import itertools
import json
import math
import random
import re
import sys
import time
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Final

try:
    import RNA
except ImportError:  # Klados does not come with ViennaRNA: see is_available()
    RNA = None

MAX_LENGTH: Final = 3000
DEFAULT_TEMPERATURE: Final = 37.0
MIN_TEMPERATURE: Final = 0.0
MAX_RNA_TEMPERATURE: Final = 85.0
MAX_DNA_TEMPERATURE: Final = 45.0
STANDARD_SODIUM_MM: Final = 1021.0
MIN_SODIUM_MM: Final = 10.0
MAX_SODIUM_MM: Final = STANDARD_SODIUM_MM

CREDIT: Final = (
    "Secondary structures: ViennaRNA Package 2 (Lorenz et al. 2011), Institute for "
    "Theoretical Chemistry, University of Vienna"
)

PROBABILITY_CUTOFF: Final = 1e-5

_NOT_FOLDABLE = re.compile("[^ACGTU]")


class StructureError(ValueError):
    """A stretch that cannot be folded; the message says why, fit to show to users."""


class StructureUnavailable(StructureError):
    """ViennaRNA is not installed, so nothing can be folded at all."""


def is_available() -> bool:
    """Whether ViennaRNA is installed; Klados does not come with it."""
    return RNA is not None


def sodium_equivalent_mm(monovalent_mm: float, divalent_mm: float, dntp_mm: float) -> float:
    """Monovalent ions plus Mg2+ counted as 120 * sqrt([Mg2+] - [dNTP]) (von Ahsen 2001)."""
    return monovalent_mm + 120.0 * math.sqrt(max(divalent_mm - dntp_mm, 0.0))


@dataclass(frozen=True, slots=True)
class Fold:
    """The minimum free energy structure of one stretch."""

    sequence: str  # as folded: upper case, U for RNA, T for DNA
    is_rna: bool
    temperature: float
    sodium_mm: float
    delta_g: float
    pairs: tuple[tuple[int, int], ...]
    probabilities: tuple[float, ...]  # per base: of being in the state shown
    ensemble_share: float  # of the structure shown, among all structures

    @property
    def length(self) -> int:
        return len(self.sequence)

    @property
    def model(self) -> str:
        """The energy parameters, in a few words."""
        return "RNA, Turner 2004" if self.is_rna else "DNA, Mathews 2004"

    @property
    def partner(self) -> tuple[int | None, ...]:
        """For each base the base it pairs with, or None."""
        partner: list[int | None] = [None] * len(self.sequence)
        for i, j in self.pairs:
            partner[i] = j
            partner[j] = i
        return tuple(partner)

    @property
    def dot_bracket(self) -> str:
        """One character per base: ``(`` pairs with a later ``)``, ``.`` is unpaired."""
        marks = ["."] * len(self.sequence)
        for i, j in self.pairs:
            marks[i] = "("
            marks[j] = ")"
        return "".join(marks)

    def to_json(self) -> dict:
        return {
            "sequence": self.sequence,
            "is_rna": self.is_rna,
            "temperature": self.temperature,
            "sodium_mm": self.sodium_mm,
            "delta_g": self.delta_g,
            "pairs": [list(pair) for pair in self.pairs],
            "probabilities": list(self.probabilities),
            "ensemble_share": self.ensemble_share,
        }

    @classmethod
    def from_json(cls, data: dict) -> Fold:
        return cls(
            sequence=str(data["sequence"]),
            is_rna=bool(data["is_rna"]),
            temperature=float(data["temperature"]),
            sodium_mm=float(data["sodium_mm"]),
            delta_g=float(data["delta_g"]),
            pairs=tuple((int(i), int(j)) for i, j in data["pairs"]),
            probabilities=tuple(float(value) for value in data["probabilities"]),
            ensemble_share=float(data["ensemble_share"]),
        )


def prepare(sequence: str, *, is_rna: bool) -> str:
    """The sequence as it is folded, or :class:`StructureError` saying why it cannot be."""
    sequence = "".join(sequence.split()).upper()
    if not sequence:
        raise StructureError("There are no bases to fold.")
    if len(sequence) > MAX_LENGTH:
        raise StructureError(
            f"{len(sequence)} bases are too many to fold; at most {MAX_LENGTH} can be folded."
        )
    others = sorted(set(_NOT_FOLDABLE.findall(sequence)))
    if others:
        raise StructureError(
            "Only A, C, G and T or U can be folded; the stretch contains " + ", ".join(others) + "."
        )
    return sequence.replace("T", "U") if is_rna else sequence.replace("U", "T")


def check_conditions(*, is_rna: bool, temperature: float, sodium_mm: float) -> None:
    """:class:`StructureError` if the model does not hold under these conditions."""
    if not is_rna and temperature > MAX_DNA_TEMPERATURE:
        raise StructureError(
            f"DNA can only be folded up to {MAX_DNA_TEMPERATURE:g} °C: above that, the DNA "
            "energies of ViennaRNA are not reliable."
        )
    if not MIN_TEMPERATURE <= temperature <= MAX_RNA_TEMPERATURE:
        raise StructureError(
            f"The temperature must lie between {MIN_TEMPERATURE:g} and {MAX_RNA_TEMPERATURE:g} °C."
        )
    if not MIN_SODIUM_MM <= sodium_mm <= MAX_SODIUM_MM:
        raise StructureError(f"Na+ must lie between {MIN_SODIUM_MM:g} and {MAX_SODIUM_MM:g} mM.")


def fold(
    sequence: str,
    *,
    is_rna: bool,
    temperature: float = DEFAULT_TEMPERATURE,
    sodium_mm: float = STANDARD_SODIUM_MM,
) -> Fold:
    """The minimum free energy structure of ``sequence`` at ``temperature`` °C and
    ``sodium_mm`` mM Na+. :class:`StructureUnavailable` without ViennaRNA."""
    if RNA is None:
        raise StructureUnavailable("Secondary structures need ViennaRNA, which is not installed.")
    check_conditions(is_rna=is_rna, temperature=temperature, sodium_mm=sodium_mm)
    sequence = prepare(sequence, is_rna=is_rna)
    compound = _fold_compound(sequence, is_rna, temperature, sodium_mm)
    structure, energy = compound.mfe()
    if not math.isfinite(energy) or energy >= 0:
        structure, energy = "." * len(sequence), 0.0
    pairs = _pairs(structure)
    probabilities, share = _certainty(compound, structure, energy, pairs)
    return Fold(
        sequence, is_rna, temperature, sodium_mm, round(energy, 2), pairs, probabilities, share
    )


def _certainty(
    compound, structure: str, energy: float, pairs: tuple[tuple[int, int], ...]
) -> tuple[tuple[float, ...], float]:
    """Per base the probability of its state in ``structure``, and the structure's share."""
    compound.exp_params_rescale(energy)  # keeps the partition function in range
    compound.pf()
    paired = [0.0] * len(structure)
    pair_probability: dict[tuple[int, int], float] = {}
    for entry in compound.plist_from_probs(PROBABILITY_CUTOFF):
        i, j = entry.i - 1, entry.j - 1
        paired[i] += entry.p
        paired[j] += entry.p
        pair_probability[(i, j)] = entry.p
    probabilities = [min(max(1.0 - p, 0.0), 1.0) for p in paired]
    for i, j in pairs:
        probabilities[i] = probabilities[j] = pair_probability.get((i, j), 0.0)
    share = min(max(compound.pr_structure(structure), 0.0), 1.0)
    return tuple(round(p, 4) for p in probabilities), round(share, 4)


def _fold_compound(sequence: str, is_rna: bool, temperature: float, sodium_mm: float):
    # The energy set is global in ViennaRNA: load the right one before every fold.
    if is_rna:
        RNA.params_load_RNA_Turner2004()
    else:
        RNA.params_load_DNA_Mathews2004()
    details = RNA.md()
    details.temperature = temperature
    details.salt = sodium_mm / 1000.0
    return RNA.fold_compound(sequence, details)


def _pairs(dot_bracket: str) -> tuple[tuple[int, int], ...]:
    open_positions: list[int] = []
    pairs = []
    for position, mark in enumerate(dot_bracket):
        if mark == "(":
            open_positions.append(position)
        elif mark == ")":
            pairs.append((open_positions.pop(), position))
    return tuple(sorted(pairs))


# --- Running time -----------------------------------------------------------------------

# Seconds per fold by length, structure and partition function together.
REFERENCE_SECONDS: Final[dict[bool, tuple[tuple[int, float], ...]]] = {
    True: (
        (100, 0.044),
        (300, 0.413),
        (500, 1.172),
        (1000, 6.086),
        (1500, 16.222),
        (2000, 35.904),
        (3000, 119.051),
    ),
    False: (
        (100, 0.029),
        (300, 0.326),
        (500, 1.074),
        (1000, 5.844),
        (1500, 17.154),
        (2000, 35.607),
        (3000, 118.393),
    ),
}


def estimate_seconds(length: int, *, is_rna: bool, speed: float = 1.0) -> float:
    """Expected seconds to fold ``length`` bases on a computer ``speed`` times as slow as
    the one the table was measured on (see :func:`calibrate`).

    Between the measured lengths the time is interpolated on a log-log scale; below them it
    falls with the cube of the length, above them it grows as between the last two.
    """
    table = REFERENCE_SECONDS[is_rna]
    length = max(length, 1)
    first_length, first_seconds = table[0]
    if length <= first_length:
        return speed * first_seconds * (length / first_length) ** 3
    # The two measured lengths around ``length``, or the last two above the table.
    segment = next((pair for pair in itertools.pairwise(table) if length <= pair[1][0]), table[-2:])
    (short, short_seconds), (long, long_seconds) = segment
    slope = math.log(long_seconds / short_seconds) / math.log(long / short)
    return speed * short_seconds * (length / short) ** slope


CALIBRATION_SEQUENCE: Final = "".join(random.Random(200).choices("ACGU", k=200))
# Seconds the calibration fold took where the table was measured (best of two, as
# calibrate() measures).
CALIBRATION_SECONDS: Final = 0.08


def calibrate() -> float:
    """How many times as long a fold takes here as where the table was measured.

    Folds a fixed RNA of 200 bases twice, with its partition function (about 0.16 s), and
    keeps the faster run.
    """
    best = math.inf
    for _ in range(2):
        start = time.perf_counter()
        fold(CALIBRATION_SEQUENCE, is_rna=True)
        best = min(best, time.perf_counter() - start)
    return best / CALIBRATION_SECONDS


# --- Worker -----------------------------------------------------------------------------


def main(argv: Sequence[str]) -> int:
    """Fold what the JSON file ``argv[0]`` asks for and write the answer to ``argv[1]``.

    Input: ``{"sequence": str, "is_rna": bool, "temperature": float, "sodium_mm": float}``.
    Output: ``{"fold": Fold.to_json(), "seconds": float}``, or ``{"error": str}`` with exit
    code 1.
    """
    source, target = Path(argv[0]), Path(argv[1])
    try:
        request = json.loads(source.read_text(encoding="utf-8"))
        start = time.perf_counter()
        result = fold(
            str(request["sequence"]),
            is_rna=bool(request["is_rna"]),
            temperature=float(request["temperature"]),
            sodium_mm=float(request.get("sodium_mm", STANDARD_SODIUM_MM)),
        )
        answer = {"fold": result.to_json(), "seconds": time.perf_counter() - start}
        code = 0
    except StructureError as error:
        answer, code = {"error": str(error)}, 1
    except Exception as error:  # reported to the window instead of lost with the process
        answer, code = {"error": f"{type(error).__name__}: {error}"}, 1
    target.write_text(json.dumps(answer), encoding="utf-8")
    return code


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
