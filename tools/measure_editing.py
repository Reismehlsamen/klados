"""Measure how long one edit of a large construct keeps the main window busy.

    python tools/measure_editing.py [--length 200000] [--edits 20] [--profile]

The construct is a made-up random circular sequence (seed 7): the enzyme selection is
"Commercial, 6+", ORFs are shown, unique cutters (or, with ``--cut-filter all``, all cut sites) are
listed and five digest lanes are on
the gel, so every analysis the window runs after an edit has work to do. One base is
inserted at a different place for each edit.

Reported per edit, median and worst case: from the call that edits until the window has
handled every event that follows, with all results (cut sites, ORFs, digests) in the
views. Everything runs on the main thread, so this is how long the window does not react.

Runs with the offscreen platform unless QT_QPA_PLATFORM says otherwise. Numbers vary
between machines; Windows is often slower than Linux.
"""

from __future__ import annotations

import argparse
import cProfile
import os
import pstats
import random
import statistics
import sys
import tempfile
import time
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import QSettings, QStandardPaths  # noqa: E402
from PySide6.QtWidgets import QApplication  # noqa: E402

from core.io import write_file  # noqa: E402
from core.model import SequenceRecord, Topology  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--length", type=int, default=200_000)
    parser.add_argument("--edits", type=int, default=20)
    parser.add_argument(
        "--cut-filter",
        choices=("unique", "all"),
        default="unique",
        help="list unique cutters (the default of the window) or all enzymes that cut",
    )
    parser.add_argument("--profile", action="store_true", help="print a profile of the edits")
    args = parser.parse_args()

    QStandardPaths.setTestModeEnabled(True)
    app = QApplication.instance() or QApplication([])
    with tempfile.TemporaryDirectory() as folder:
        QSettings.setPath(QSettings.Format.IniFormat, QSettings.Scope.UserScope, folder)
        return _measure(app, Path(folder), args)


def _measure(app: QApplication, folder: Path, args: argparse.Namespace) -> int:
    from core.analysis import rebase_enzymes
    from gui.enzymes import CutFilter
    from gui.main_window import MainWindow

    generator = random.Random(7)
    sequence = "".join(generator.choice("ACGT") for _ in range(args.length))
    path = folder / "random.gb"
    write_file([SequenceRecord("random", sequence, Topology.CIRCULAR)], path)

    window = MainWindow()
    window.resize(1280, 800)
    window.show()
    started = time.perf_counter()
    window.load_file(path)
    app.processEvents()
    opened = time.perf_counter() - started

    enzymes = rebase_enzymes()
    lanes = [
        (),
        (enzymes.get("EcoRI"),),
        (enzymes.get("BamHI"),),
        (enzymes.get("HindIII"),),
        (enzymes.get("EcoRI"), enzymes.get("BamHI"), enzymes.get("HindIII")),
    ]
    window.set_cut_filter(CutFilter.ALL if args.cut_filter == "all" else CutFilter.UNIQUE)
    window.set_orfs_shown(True)
    # The digest follows the edits in its own tab, as in use: the file stays in front.
    digest = window.open_task("digest", window.open_files.current)
    digest.set_lanes(lanes)
    window.show_source(digest)
    app.processEvents()

    durations = []
    profile = cProfile.Profile() if args.profile else None
    for _ in range(args.edits):
        position = generator.randrange(len(window.current_record))
        window.selection.select_range(position, position)
        if profile:
            profile.enable()
        started = time.perf_counter()
        window.insert_bases("A")
        app.processEvents()
        durations.append(time.perf_counter() - started)
        if profile:
            profile.disable()

    cuts = len(window.shown_cut_sites())
    print(
        f"{args.length:,} bp, circular, {args.cut_filter} cutters: {cuts:,} cut sites shown, "
        f"{len(window.orfs)} ORFs"
    )
    print(f"opening the file: {opened * 1000:.0f} ms")
    print(
        f"one edit: median {statistics.median(durations) * 1000:.1f} ms, "
        f"worst {max(durations) * 1000:.1f} ms  ({len(durations)} edits)"
    )
    if profile:
        pstats.Stats(profile).sort_stats("cumulative").print_stats(25)
    window.may_discard_changes = lambda: True
    window.close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
