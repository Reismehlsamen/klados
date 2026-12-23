"""Measure how long annotating a large construct takes.

    python tools/measure_annotation.py [--length 200000] [--parts 20] [--runs 3]

The construct is a made-up random circular sequence (seed 7) with the first ``--parts``
entries of the standard library written into it at even intervals, so that the search
really finds something: a hit costs a local alignment on top of the word search, and a
sequence with no hit at all would report too little. Which entries those are is arbitrary;
they only have to be there.

Reported per run, median of ``--runs``: the DNA search over the standard library and the
protein search over the standard proteins, each on its own. Both are in ``core/``, so this
measures them directly instead of through the Annotate dialog, which only waits for them.
Annotating is started by the user and runs in no edit, so this is a wait someone asked
for, not one the window imposes.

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

from core.annotation import LibraryEntry, detect_features, standard_library  # noqa: E402
from core.annotation.protein import detect_proteins, standard_proteins  # noqa: E402
from core.model import SequenceRecord, Topology  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--length", type=int, default=200_000)
    parser.add_argument("--parts", type=int, default=20, help="library entries to plant")
    parser.add_argument("--runs", type=int, default=3)
    args = parser.parse_args()

    library = standard_library()
    proteins = standard_proteins()
    record = SequenceRecord(
        "random", _with_parts(args.length, library.entries[: args.parts]), Topology.CIRCULAR
    )

    dna = _median(args.runs, lambda: detect_features(record, [library]))
    protein = _median(args.runs, lambda: detect_proteins(record, [proteins]))

    print(f"{args.length:,} bp, circular, {args.parts} planted parts, {args.runs} runs")
    print(
        f"DNA search: {dna[0] * 1000:.0f} ms, {len(dna[1])} hits ({len(library.entries)} entries)"
    )
    print(
        f"protein search: {protein[0] * 1000:.0f} ms, {len(protein[1])} hits "
        f"({len(proteins.entries)} entries)"
    )
    return 0


def _with_parts(length: int, parts: list[LibraryEntry]) -> str:
    """``length`` random bases with the sequence of each part written over them."""
    generator = random.Random(7)
    bases = [generator.choice("ACGT") for _ in range(length)]
    step = length // (len(parts) + 1)
    for index, part in enumerate(parts, start=1):
        at = index * step
        bases[at : at + len(part.sequence)] = part.sequence
    return "".join(bases[:length])


def _median(runs: int, search: Callable[[], list]) -> tuple[float, list]:
    """The median duration of ``runs`` searches, and what the last one found."""
    durations = []
    for _ in range(runs):
        started = time.perf_counter()
        found = search()
        durations.append(time.perf_counter() - started)
    return statistics.median(durations), found


if __name__ == "__main__":
    sys.exit(main())
