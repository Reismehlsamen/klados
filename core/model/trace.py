"""A Sanger read with its chromatogram: base calls, qualities, peak positions, curves.

Everything is held in the order of the read as it came off the sequencer, 5'->3' of
the sequenced strand. ``curves`` are the four analysed signal channels, one value per
scan, always in the order of :data:`TRACE_BASES` (A, C, G, T), whatever order the file
stored them in. ``peaks[i]`` is the scan at which base ``i`` was called.

A read without a chromatogram (a ``.seq`` or FASTA file) has no curves and no peaks; a
read without quality values has no qualities. Nothing is invented for what is missing.
"""

from __future__ import annotations

from dataclasses import dataclass

from core.model.alphabet import reverse_complement

TRACE_BASES = "ACGT"
_COMPLEMENT_CHANNEL = (3, 2, 1, 0)  # A<->T, C<->G in the order of TRACE_BASES


@dataclass(frozen=True, slots=True)
class Trace:
    name: str
    bases: str
    qualities: tuple[int, ...] = ()
    peaks: tuple[int, ...] = ()
    curves: tuple[tuple[int, ...], ...] = ()
    source: str = ""  # the file it came from, for messages

    def __post_init__(self) -> None:
        count = len(self.bases)
        if self.qualities and len(self.qualities) != count:
            raise ValueError(f"{len(self.qualities)} quality values for {count} bases")
        if self.peaks and len(self.peaks) != count:
            raise ValueError(f"{len(self.peaks)} peak positions for {count} bases")
        if self.curves:
            if len(self.curves) != len(TRACE_BASES):
                raise ValueError(f"a trace has {len(TRACE_BASES)} curves, not {len(self.curves)}")
            if len({len(curve) for curve in self.curves}) != 1:
                raise ValueError("the curves of a trace differ in length")
            if not self.peaks:
                raise ValueError("curves without peak positions cannot be matched to bases")
            if any(not 0 <= peak < self.scan_count for peak in self.peaks):
                raise ValueError("a peak position lies outside the curves")

    def __len__(self) -> int:
        return len(self.bases)

    @property
    def has_qualities(self) -> bool:
        return bool(self.qualities)

    @property
    def has_curves(self) -> bool:
        return bool(self.curves)

    @property
    def scan_count(self) -> int:
        return len(self.curves[0]) if self.curves else 0

    def reverse_complement(self) -> Trace:
        """The same read seen from the other strand: bases reverse-complemented,
        qualities and peaks reversed, the curves reversed and swapped A<->T, C<->G."""
        last = self.scan_count - 1
        return Trace(
            self.name,
            reverse_complement(self.bases),
            self.qualities[::-1],
            tuple(last - peak for peak in reversed(self.peaks)) if self.curves else (),
            tuple(self.curves[_COMPLEMENT_CHANNEL[i]][::-1] for i in range(4))
            if self.curves
            else (),
            self.source,
        )
