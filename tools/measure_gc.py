"""Measure how long the GC curve of a large construct takes.

    python tools/measure_gc.py [--length 200000] [--runs 5]

The construct is a made-up random circular sequence (seed 7). Measured separately,
median of ``--runs``:

- the profile itself (``core.analysis.gc.gc_profile``) at the window the length gets by
  itself, which is what opening the tab and every edit of the source costs;
- the same at a step of one base, the most a user can ask for, which is where the prefix
  sums pay off;
- the layout of the curve for a panel 1200 px wide (``gui.gc_layout.layout_curve``), which
  is what every repaint and every resize costs.

Drawing itself is not measured: the layout hands the view at most one column per pixel,
so the painter draws a path of a thousand points whatever the molecule is.

Numbers vary between machines; Windows is often slower than Linux.
"""

from __future__ import annotations

import argparse
import random
import statistics
import sys
import time
from collections.abc import Callable
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from core.analysis.gc import default_step, default_window, gc_profile  # noqa: E402
from gui.gc_layout import layout_curve  # noqa: E402

PANEL_WIDTH = 1200


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--length", type=int, default=200_000)
    parser.add_argument("--runs", type=int, default=5)
    args = parser.parse_args()

    generator = random.Random(7)
    sequence = "".join(generator.choice("ACGT") for _ in range(args.length))
    window = default_window(args.length)
    step = default_step(window)

    default, profile = _median(
        args.runs, lambda: gc_profile(sequence, circular=True, window=window, step=step)
    )
    every_base, fine = _median(
        args.runs, lambda: gc_profile(sequence, circular=True, window=window, step=1)
    )
    drawn, _ = _median(
        args.runs, lambda: layout_curve(profile, width=PANEL_WIDTH, height=300)
    )
    drawn_fine, _ = _median(args.runs, lambda: layout_curve(fine, width=PANEL_WIDTH, height=300))

    print(f"{args.length:,} bp, circular, {args.runs} runs")
    print(
        f"profile, window {window} bp step {step} bp: {default * 1000:.0f} ms, "
        f"{len(profile.fractions):,} points"
    )
    print(
        f"profile, window {window} bp step 1 bp: {every_base * 1000:.0f} ms, "
        f"{len(fine.fractions):,} points"
    )
    print(f"layout for {PANEL_WIDTH} px: {drawn * 1000:.1f} ms")
    print(f"layout for {PANEL_WIDTH} px, step 1 bp: {drawn_fine * 1000:.1f} ms")
    return 0


def _median(runs: int, work: Callable[[], object]) -> tuple[float, object]:
    durations = []
    for _ in range(runs):
        started = time.perf_counter()
        result = work()
        durations.append(time.perf_counter() - started)
    return statistics.median(durations), result


if __name__ == "__main__":
    sys.exit(main())
