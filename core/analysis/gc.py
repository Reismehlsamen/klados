"""GC content along a sequence: the sliding window curve.

What counts as GC is what counts everywhere else in the program
(``core.analysis.composition``): G, C and S are GC, A, T, U and W are AT, and every other
code could be either, so it leaves the fraction. A window in which nothing can be counted
has no fraction at all (``None``), never 0: a stretch of N is not measured, it is unknown.

Each point of a profile covers exactly ``window`` bases, so nothing ever rests on fewer:

- On a **linear** molecule the windows that would hang over an end are left out. The first
  window starts at base 0; the last one starts at the last multiple of the step that still
  leaves a whole window, so the curve stops up to ``step - 1`` bases short of the 3' end
  (1004 bases in windows of 50 every 10 end at base 1000, and the last four are not
  measured). A flush window at the end would buy those bases at the price of the even
  spacing the view reads positions back from. A molecule shorter than the window has no
  profile at all, which is refused rather than guessed.
- On a **circle** the windows run over the origin, so that the curve closes; a curve that
  stopped at the origin would show a GC cliff that is not there. The bases are read as in
  ``find_matches``: the first ``window - 1`` bases are appended once, which spares the
  window loop any modulo arithmetic.

Where a point sits differs with the topology, so that the centres always rise from left to
right and a circle's curve closes:

- circular: point ``i`` is centred on base ``i * step`` and begins ``window // 2`` before
  it, around the origin if need be. The last gap is shorter than a step where the length
  is no multiple of it.
- linear: point ``i`` begins at ``i * step`` and is centred ``window // 2`` later.

For an odd window the centre is half a base past the one named; for an even window it is
exact.

The fractions come from two prefix sums over the bases (GC and countable), so one window
costs a subtraction whatever the step, and the whole profile costs one pass over the
sequence. That is also a path of its own: the tests check windows against
``gc_content`` of the same bases, which counts with ``str.count``.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import accumulate

from core.analysis.composition import AT_CODES, GC_CODES
from core.model.alphabet import normalize_nucleotides

_COUNTED = GC_CODES | AT_CODES

#: The windows the default picks from, in bases. Below 50 a fraction is mostly sampling
#: noise (50 bases carry about +-7 percentage points), above 1000 a plasmid is one flat line.
_WINDOWS = (50, 100, 200, 500, 1000)

#: The default window covers this share of the molecule: a hundredth, which leaves 100 to
#: 1500 points at the default step on anything from a short insert to a BAC.
_WINDOW_SHARE = 100

#: What the view lets a user ask for; shorter than 20 bases no fraction means anything.
MIN_WINDOW = 20
MAX_WINDOW = 10_000


def default_window(length: int) -> int:
    """The window a molecule of this length gets by itself, in bases.

    The smallest of 50, 100, 200, 500, 1000 that covers a hundredth of the length, and
    never more than the molecule itself.
    """
    wanted = length / _WINDOW_SHARE
    window = next((size for size in _WINDOWS if size >= wanted), _WINDOWS[-1])
    return min(window, length)


def default_step(window: int) -> int:
    """A fifth of the window: neighbouring windows share four fifths of their bases, so
    the curve is smooth and costs five points per window length."""
    return max(1, window // 5)


def _window_start(index: int, *, length: int, circular: bool, window: int, step: int) -> int:
    """The first base of window ``index``; see the module docstring."""
    if circular:
        return (index * step - window // 2) % length
    return index * step


@dataclass(frozen=True, slots=True)
class GcProfile:
    """The GC fraction of every window along one molecule; see the module docstring.

    ``fractions`` holds one value per window, in the order the windows lie along the
    molecule, ``None`` where no base of a window could be counted. Every window covers
    exactly ``window`` bases. ``overall`` is the GC fraction of the whole molecule, the
    line the curve is read against, and ``ignored`` how many of its bases count for
    neither GC nor AT.
    """

    length: int
    circular: bool
    window: int
    step: int
    fractions: tuple[float | None, ...]
    overall: float | None
    ignored: int

    def start(self, index: int) -> int:
        """The first base of a window, 0-based; on a circle it may lie before its centre,
        that is, near the end of the sequence."""
        return _window_start(
            index,
            length=self.length,
            circular=self.circular,
            window=self.window,
            step=self.step,
        )

    def center(self, index: int) -> int:
        """The base a window is centred on, 0-based (half a base early for an odd window)."""
        if self.circular:
            return index * self.step
        return index * self.step + self.window // 2


def gc_profile(sequence: str, *, circular: bool, window: int, step: int) -> GcProfile:
    """The GC content along a sequence in windows of ``window`` bases, every ``step``.

    Raises:
        ValueError: if the sequence is not a nucleotide sequence, if the window or the
            step is not positive, if the step is longer than the window (bases between
            windows would go unseen), or if the window is longer than the molecule.
    """
    sequence = normalize_nucleotides(sequence)
    length = len(sequence)
    if window < 1 or step < 1:
        raise ValueError(f"window and step must be positive, not {window} and {step}")
    if step > window:
        raise ValueError(f"a step of {step} would skip bases between windows of {window}")
    if window > length:
        raise ValueError(f"a window of {window} bases does not fit in {length} bases")

    read = sequence + sequence[: window - 1] if circular else sequence
    gc_sums = list(accumulate((base in GC_CODES for base in read), initial=0))
    counted_sums = list(accumulate((base in _COUNTED for base in read), initial=0))
    points = len(range(0, length if circular else length - window + 1, step))
    fractions: list[float | None] = []
    for index in range(points):
        start = _window_start(index, length=length, circular=circular, window=window, step=step)
        counted = counted_sums[start + window] - counted_sums[start]
        gc = gc_sums[start + window] - gc_sums[start]
        fractions.append(gc / counted if counted else None)
    counted_total = counted_sums[length]
    return GcProfile(
        length=length,
        circular=circular,
        window=window,
        step=step,
        fractions=tuple(fractions),
        overall=gc_sums[length] / counted_total if counted_total else None,
        ignored=length - counted_total,
    )
