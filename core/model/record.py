"""A sequence with its topology, annotations and provenance."""

from __future__ import annotations

import datetime
import enum
from dataclasses import dataclass, field

from core.model.alphabet import normalize_nucleotides, reverse_complement
from core.model.feature import Feature
from core.model.history import HistoryEntry
from core.model.location import Location, Strand


class Topology(enum.Enum):
    LINEAR = "linear"
    CIRCULAR = "circular"


@dataclass(frozen=True, slots=True)
class Reference:
    """A literature reference from a file header."""

    authors: str = ""
    title: str = ""
    journal: str = ""
    consortium: str = ""
    pubmed_id: str = ""
    medline_id: str = ""
    comment: str = ""
    # Stretches of the sequence the reference applies to, 0-based half-open.
    spans: tuple[tuple[int, int], ...] = ()

    def __post_init__(self) -> None:
        object.__setattr__(self, "spans", tuple((int(s), int(e)) for s, e in self.spans))


@dataclass(frozen=True, slots=True)
class Metadata:
    """Header information that travels with a record but does not affect the sequence."""

    accession: str = ""
    version: int | None = None
    keywords: tuple[str, ...] = ()
    source: str = ""
    organism: str = ""
    taxonomy: tuple[str, ...] = ()
    division: str = ""
    date: datetime.date | None = None
    comment: str = ""
    references: tuple[Reference, ...] = ()
    db_xrefs: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        for name in ("keywords", "taxonomy", "references", "db_xrefs"):
            object.__setattr__(self, name, tuple(getattr(self, name)))


@dataclass(frozen=True, slots=True)
class SequenceRecord:
    """A nucleotide sequence with topology, features and header metadata.

    Records are immutable. An edit produces a new record (``dataclasses.replace``),
    which keeps undo/redo and the construct history simple and makes it safe to hand a
    record to a background task.

    ``molecule_type`` keeps the label from the file (``"DNA"``, ``"ds-DNA"``,
    ``"mRNA"``, ...). Use :attr:`is_rna` instead of comparing the string.

    ``history`` is provenance, not content: two records with the same sequence and
    annotations compare equal even if they were imported from different files.
    """

    name: str
    sequence: str
    topology: Topology = Topology.LINEAR
    molecule_type: str = "DNA"
    features: tuple[Feature, ...] = ()
    description: str = ""
    metadata: Metadata = field(default_factory=Metadata)
    history: tuple[HistoryEntry, ...] = field(default=(), compare=False)

    def __post_init__(self) -> None:
        sequence = normalize_nucleotides(self.sequence)
        object.__setattr__(self, "sequence", sequence)
        object.__setattr__(self, "topology", Topology(self.topology))
        object.__setattr__(self, "features", tuple(self.features))
        object.__setattr__(self, "history", tuple(self.history))
        if "U" in sequence and not self.is_rna:
            raise ValueError(f"sequence contains U but the molecule type is {self.molecule_type!r}")
        for feature in self.features:
            self._check_bounds(feature.location, f"feature {feature.label!r}")

    def __len__(self) -> int:
        return len(self.sequence)

    @property
    def is_circular(self) -> bool:
        return self.topology is Topology.CIRCULAR

    @property
    def is_rna(self) -> bool:
        return "RNA" in self.molecule_type.upper()

    @property
    def is_single_stranded(self) -> bool:
        """True for RNA and for DNA declared single-stranded (``ss-DNA``)."""
        return self.is_rna or self.molecule_type.lower().startswith("ss-")

    def extract(self, location: Location) -> str:
        """The sequence a location describes, read 5'->3' on its own strand.

        Segments are concatenated in biological order, so features that span the origin
        of a circular molecule and features on the reverse strand come out as the
        feature itself reads.
        """
        self._check_bounds(location, "location")
        parts = []
        for segment in location.segments:
            piece = self.sequence[segment.start : segment.end]
            if segment.strand is Strand.REVERSE:
                piece = reverse_complement(piece, rna=self.is_rna)
            parts.append(piece)
        return "".join(parts)

    def _check_bounds(self, location: Location, what: str) -> None:
        if location.end > len(self.sequence):
            raise ValueError(
                f"{what} at {location.to_insdc()} lies outside the sequence "
                f"({len(self.sequence)} bases)"
            )
