"""Oligonucleotide primers."""

from __future__ import annotations

from dataclasses import dataclass

from core.model.alphabet import normalize_nucleotides


@dataclass(frozen=True, slots=True)
class Primer:
    """A primer, written 5'->3'.

    Binding sites are not stored here: they depend on the template and are computed by
    the analysis code.
    """

    name: str
    sequence: str
    description: str = ""

    def __post_init__(self) -> None:
        # The primer list is FASTA, where a blank ends the name: "M13 fwd" becomes "M13_fwd".
        object.__setattr__(self, "name", "_".join(self.name.split()))
        if not self.name:
            raise ValueError("a primer needs a name")
        sequence = normalize_nucleotides(self.sequence)
        if not sequence:
            raise ValueError(f"primer {self.name!r} has no sequence")
        if "U" in sequence:
            raise ValueError(f"primer {self.name!r} contains U; primers are DNA")
        object.__setattr__(self, "sequence", sequence)

    def __len__(self) -> int:
        return len(self.sequence)
