"""Application start-up."""

from __future__ import annotations

import argparse
import datetime
import locale
import os
import sys
import tempfile
import traceback
from collections.abc import Sequence
from pathlib import Path

from PySide6.QtCore import QCoreApplication, QLocale
from PySide6.QtGui import QFontDatabase
from PySide6.QtWidgets import QApplication, QMessageBox

from core import __version__
from core.align import (
    AlignSource,
    PairwiseSettings,
    SequenceKind,
    align_pair,
    align_read,
    find_mafft,
    run_mafft,
)
from core.analysis import rebase_enzymes, standard_ladders, standard_lanes
from core.analysis.primer import hairpin, melting_temperature
from core.annotation import standard_library
from core.io import FileFormat, read_file, write_file
from core.model import (
    Feature,
    Location,
    Metadata,
    Qualifier,
    Segment,
    SequenceRecord,
    Topology,
    Trace,
)
from gui.appinfo import APP_NAME, EXECUTABLE_NAME
from gui.fonts import BASES_FAMILY, FIGURE_FAMILY, apply_ui_font, load_fonts
from gui.i18n import install_translators, resolve_language
from gui.icons import app_icon
from gui.main_window import MainWindow
from gui.migration import failure_text, take_over_old_data
from gui.multiple import bundled_folders
from gui.settings import language
from gui.structure_run import FoldRun
from gui.structure_run import is_available as structure_is_available
from gui.theme import apply_theme


def main(argv: Sequence[str] | None = None) -> int:
    """Run the application and return its exit code."""
    argv = list(sys.argv if argv is None else argv)
    _ensure_standard_streams()

    parser = argparse.ArgumentParser(prog=EXECUTABLE_NAME)
    parser.add_argument("file", nargs="?", type=Path, help="sequence file to open")
    parser.add_argument("--version", action="version", version=f"{APP_NAME} {__version__}")
    parser.add_argument(
        "--smoke-test",
        action="store_true",
        help="start without showing a window, round-trip a built-in construct and exit; "
        "used to check that a packaged build works",
    )
    arguments, qt_arguments = parser.parse_known_args(argv[1:])

    app = QApplication([argv[0], *qt_arguments])
    apply_theme(app)
    load_fonts()
    apply_ui_font(app)
    # Qt adopts the system locale; C libraries such as primer3 then read "50.0" as
    # illegal where the decimal separator is a comma. The GUI formats through QLocale.
    locale.setlocale(locale.LC_NUMERIC, "C")
    app.setApplicationName(APP_NAME)
    app.setApplicationVersion(__version__)
    if not (sys.platform == "darwin" and getattr(sys, "frozen", False)):
        # The Mac app has its icon in the Dock from the bundle, in the size of the others there.
        app.setWindowIcon(app_icon())

    # What the program saved under its former name comes first: the language is read next.
    taken_over = take_over_old_data()
    install_translators(app, resolve_language(language(), QLocale.system()))
    if taken_over.failed:
        QMessageBox.warning(
            None,
            APP_NAME,
            QCoreApplication.translate(
                "app",
                "Some settings and data of the former version could not be taken over:\n\n{0}",
            ).format(failure_text(taken_over)),
        )
    window = MainWindow()
    if arguments.smoke_test:
        return _run_smoke_test(window)

    sys.excepthook = _report_unexpected_error
    window.show_where_it_was()
    if arguments.file is not None:
        window.open_path(arguments.file)
    window.offer_whats_new_at_start()  # before the check, which leaves its own trace
    window.check_for_updates_at_start()
    return app.exec()


def _ensure_standard_streams() -> None:
    """Windowed builds on Windows have no console: stdout and stderr are ``None`` there."""
    if sys.stdout is None:
        sys.stdout = open(os.devnull, "w", encoding="utf-8")  # noqa: SIM115, PTH123
    if sys.stderr is None:
        sys.stderr = open(os.devnull, "w", encoding="utf-8")  # noqa: SIM115, PTH123


def _report_unexpected_error(exc_type, exc, tb) -> None:
    """Show unexpected errors instead of losing them: a windowed app has no console."""
    if issubclass(exc_type, KeyboardInterrupt):
        sys.__excepthook__(exc_type, exc, tb)
        return
    details = "".join(traceback.format_exception(exc_type, exc, tb))
    sys.stderr.write(details)
    box = QMessageBox(
        QMessageBox.Icon.Critical,
        APP_NAME,
        QCoreApplication.translate(
            "app",
            "An unexpected error occurred. The program keeps running, but please save "
            "your work under a new name and report the details below.",
        ),
    )
    box.setDetailedText(details)
    box.exec()


def _run_smoke_test(window: MainWindow) -> int:
    """Write, load, save and reload a small construct through the real window."""
    record = SequenceRecord(
        name="smoke_test",
        sequence="ATGACCATGATTACGCCAAGCTTGCATGCC",
        topology=Topology.CIRCULAR,
        features=(
            Feature(
                "misc_feature",
                Location((Segment(25, 30), Segment(0, 5))),
                (Qualifier("label", "spans origin"),),
            ),
        ),
        metadata=Metadata(date=datetime.date(2026, 1, 1)),
    )
    try:
        # The fonts are data files, easily left out of the bundle.
        missing = {FIGURE_FAMILY, BASES_FAMILY} - set(QFontDatabase.families())
        if missing:
            raise RuntimeError(f"bundled fonts missing: {', '.join(sorted(missing))}")
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "smoke_test.gb"
            copy = Path(directory) / "copy.gb"
            write_file([record], source)
            loaded = window.load_file(source)
            window.save_as(copy, FileFormat.GENBANK)
            reloaded = read_file(copy)
        if not (loaded.records == reloaded.records == (record,)):
            raise RuntimeError("records changed on the way through the application")
        if window.feature_model.rowCount() != 1:
            raise RuntimeError("the feature table does not show the feature")
        if window.map_view.grab().isNull() or window.sequence_view.grab().isNull():
            raise RuntimeError("the map or the sequence view could not be drawn")
        window.feature_view.selectRow(0)
        if window.selected_sequence() != "ATGCCATGAC":
            raise RuntimeError("selecting the feature does not select its bases")
        window.selection.select_range(10, 10)
        window.insert_bases("ACGT")
        if len(window.current_record) != 34 or window.find("GAACGTTT") is None:
            raise RuntimeError("inserting bases or searching does not work")
        window.undo_action.trigger()
        if window.current_record != record:
            raise RuntimeError("undo does not restore the record")
        window.set_translation(6)
        if window.sequence_view.grab().isNull():
            raise RuntimeError("the translation could not be drawn")
        # Data files are easily left out of the bundle; reading a missing one raises.
        if len(standard_library()) == 0:
            raise RuntimeError("the standard feature library is empty")
        if not standard_ladders():
            raise RuntimeError("there are no ladders")
        # The construct has one HindIII site: the digest opens the circle.
        tab = window.open_task("digest", window.open_files.current)
        tab.set_lanes(standard_lanes([rebase_enzymes().get("HindIII")]))
        if [cut.sizes for cut in tab.digests] != [[30], [30]]:
            raise RuntimeError("the virtual digest gives the wrong fragments")
        if not tab.gel_ladders() or tab.gel.grab().isNull():
            raise RuntimeError("the gel could not be drawn")
        # Sanger reads are aligned with Biopython's compiled aligner.
        read = align_read(Trace("read", record.sequence[2:28]), record.sequence, circular=True)
        if not read.is_placed or read.problems:
            raise RuntimeError("aligning a sequencing read does not work")
        # Pairwise alignments read their scores from Biopython's matrix files.
        protein = align_pair("MKVLW", "MKILW", PairwiseSettings(kind=SequenceKind.PROTEIN))
        if protein.identities != 4 or align_pair("ACGT", "ACGT").score != 20:
            raise RuntimeError("the scores of the pairwise alignment are missing")
        # The packaged program for Windows brings MAFFT; it must run from where it lies.
        program = find_mafft(None, bundled_folders())
        if getattr(sys, "frozen", False) and sys.platform == "win32" and program is None:
            raise RuntimeError("the bundled MAFFT is missing")
        if program is not None:
            pair = [
                AlignSource(n, s, SequenceKind.DNA)
                for n, s in (("a", "ACGTACGTAAACCC"), ("b", "ACGTACGTAACCC"))
            ]
            if run_mafft(program, pair, SequenceKind.DNA, timeout=120).rows[0] != "ACGTACGTAAACCC":
                raise RuntimeError("MAFFT does not align")
        # primer3 needs its parameter files: without them structures come out empty.
        if not hairpin("GCCGGCATCACCGGCGCC").found or melting_temperature("ACGTACGTACGT") <= 0:
            raise RuntimeError("primer3 does not work")
        # Secondary structures are folded in a second process, which the packaged program
        # brings as a program of its own.
        if structure_is_available():
            _check_structure_fold()
        elif getattr(sys, "frozen", False):
            raise RuntimeError("the fold program is missing")
    except Exception:
        traceback.print_exc()
        print("smoke test FAILED", file=sys.stderr)
        return 1
    print("smoke test passed")
    return 0


def _check_structure_fold() -> None:
    """Raise unless the second process folds yeast tRNA-Phe into its cloverleaf."""
    run = FoldRun()
    answers: list[object] = []
    run.finished.connect(answers.append)
    run.failed.connect(answers.append)
    # Yeast tRNA-Phe must come out as its cloverleaf (ViennaRNA's compiled module).
    run.start(
        "GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCACCA",
        is_rna=True,
        temperature=37.0,
        sodium_mm=1021.0,
    )
    cloverleaf = "(((((((..((((........)))).(((((.......))))).....(((((.......))))))))))))...."
    if not run.wait(120_000) or [getattr(a, "dot_bracket", a) for a in answers] != [cloverleaf]:
        raise RuntimeError(f"folding a secondary structure does not work: {answers}")
