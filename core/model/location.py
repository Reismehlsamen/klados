"""Positions of features on a sequence.

Coordinates are 0-based and half-open, like Python slices: the first ten bases are
``start=0, end=10``. File formats and the user interface use 1-based inclusive
coordinates; the conversion happens at those borders, never in between.

A feature that runs across the origin of a circular molecule is stored as two segments
(the stretch up to the end of the sequence, then the stretch from position 0), never as
one segment with ``start > end``.
"""

from __future__ import annotations

import enum
from dataclasses import dataclass


class Strand(enum.IntEnum):
    FORWARD = 1
    REVERSE = -1


class JoinOperator(enum.Enum):
    """How the segments of a compound location relate (INSDC ``join`` or ``order``)."""

    JOIN = "join"
    ORDER = "order"


@dataclass(frozen=True, slots=True)
class Segment:
    """One contiguous stretch on one strand.

    ``start == end`` is allowed and denotes the site *between* two bases (INSDC
    ``60^61``), for example a cut site.

    ``fuzzy_start`` and ``fuzzy_end`` mark that the true extent continues beyond the
    given coordinate (INSDC ``<`` and ``>``). They refer to the coordinates, not to the
    5' or 3' end of the feature.
    """

    start: int
    end: int
    strand: Strand = Strand.FORWARD
    fuzzy_start: bool = False
    fuzzy_end: bool = False

    def __post_init__(self) -> None:
        if self.start < 0:
            raise ValueError(f"segment start must not be negative, got {self.start}")
        if self.end < self.start:
            raise ValueError(
                f"segment end ({self.end}) lies before its start ({self.start}); "
                "store origin-spanning features as two segments"
            )
        object.__setattr__(self, "strand", Strand(self.strand))

    @property
    def length(self) -> int:
        return self.end - self.start

    def _to_insdc(self) -> str:
        if self.start == self.end:
            return f"{self.start}^{self.end + 1}"
        start = f"{'<' if self.fuzzy_start else ''}{self.start + 1}"
        end = f"{'>' if self.fuzzy_end else ''}{self.end}"
        if self.length == 1 and not (self.fuzzy_start or self.fuzzy_end):
            return start
        return f"{start}..{end}"


@dataclass(frozen=True, slots=True)
class Location:
    """Where a feature lies: one or more segments in biological (5'->3') order.

    For a feature on the reverse strand the segments are therefore listed from the
    highest coordinates to the lowest.
    """

    segments: tuple[Segment, ...]
    operator: JoinOperator = JoinOperator.JOIN

    def __post_init__(self) -> None:
        segments = tuple(self.segments)
        if not segments:
            raise ValueError("a location needs at least one segment")
        object.__setattr__(self, "segments", segments)
        object.__setattr__(self, "operator", JoinOperator(self.operator))

    @classmethod
    def simple(cls, start: int, end: int, strand: Strand = Strand.FORWARD) -> Location:
        """Location made of a single segment."""
        return cls((Segment(start, end, strand),))

    @property
    def start(self) -> int:
        """Lowest coordinate covered (0-based)."""
        return min(segment.start for segment in self.segments)

    @property
    def end(self) -> int:
        """One past the highest coordinate covered."""
        return max(segment.end for segment in self.segments)

    @property
    def length(self) -> int:
        """Number of bases covered, summed over all segments."""
        return sum(segment.length for segment in self.segments)

    @property
    def strand(self) -> Strand | None:
        """The strand shared by all segments, or ``None`` if they differ."""
        strands = {segment.strand for segment in self.segments}
        return strands.pop() if len(strands) == 1 else None

    @property
    def is_compound(self) -> bool:
        return len(self.segments) > 1

    def on_top_strand(self) -> Location:
        """The same bases as a forward-strand location, in top-strand reading order.

        For a feature on the reverse strand the segments are listed the other way
        round, so that reading them in order follows the top strand 5'->3'. Used to
        draw a location and to copy the sequence as it is displayed.
        """
        segments = self.segments
        if self.strand is Strand.REVERSE:
            segments = tuple(reversed(segments))
        return Location(
            tuple(
                Segment(s.start, s.end, Strand.FORWARD, s.fuzzy_start, s.fuzzy_end)
                for s in segments
            ),
            self.operator,
        )

    def on_strand(self, strand: Strand) -> Location:
        """The same bases as a location that lies entirely on the given strand."""
        top = self.on_top_strand()
        if strand is Strand.FORWARD:
            return top
        return Location(
            tuple(
                Segment(s.start, s.end, Strand.REVERSE, s.fuzzy_start, s.fuzzy_end)
                for s in reversed(top.segments)
            ),
            self.operator,
        )

    def to_insdc(self) -> str:
        """The location in GenBank/EMBL notation, e.g. ``complement(join(115..120,1..6))``."""
        if self.strand is Strand.REVERSE:
            # INSDC lists the parts of a complemented join in ascending order.
            spans = [segment._to_insdc() for segment in reversed(self.segments)]
            return f"complement({self._combine(spans)})"
        spans = [
            segment._to_insdc()
            if segment.strand is Strand.FORWARD
            else f"complement({segment._to_insdc()})"
            for segment in self.segments
        ]
        return self._combine(spans)

    def _combine(self, spans: list[str]) -> str:
        if len(spans) == 1:
            return spans[0]
        return f"{self.operator.value}({','.join(spans)})"
