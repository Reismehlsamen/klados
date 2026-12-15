"""Render the main window with a demo construct into PNG files.

    python tools/screenshots.py OUTPUT_DIR [--dark]

Used to look at the interface on a platform one does not have at hand. The demo
construct is made up here; it is not a real plasmid.
"""

from __future__ import annotations

import argparse
import faulthandler
import random
import shutil
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

import shiboken6  # noqa: E402
from PySide6.QtCore import QEvent, QLocale, QPoint, QSettings, Qt  # noqa: E402
from PySide6.QtGui import QKeyEvent  # noqa: E402
from PySide6.QtTest import QTest  # noqa: E402
from PySide6.QtWidgets import QApplication, QWidget  # noqa: E402

from core.analysis.structure import is_available as structure_available  # noqa: E402
from core.io import AlignmentFormat, write_alignment, write_file  # noqa: E402
from core.model import (  # noqa: E402
    Feature,
    Location,
    Qualifier,
    Segment,
    SequenceRecord,
    Strand,
    Topology,
)


def demo_record() -> SequenceRecord:
    """A made-up circular construct with features of every colour class."""
    length = 4361
    generator = random.Random(3)
    sequence = "".join(generator.choice("ACGT") for _ in range(length))

    def feature(kind: str, start: int, end: int, label: str, reverse: bool = False) -> Feature:
        strand = Strand.REVERSE if reverse else Strand.FORWARD
        return Feature(kind, Location((Segment(start, end, strand),)), (Qualifier("label", label),))

    return SequenceRecord(
        name="pDemo-EGFP",
        sequence=sequence,
        topology=Topology.CIRCULAR,
        description="Made-up demo construct with EGFP under the lac promoter",
        features=(
            Feature("source", Location((Segment(0, length, Strand.FORWARD),)), ()),
            feature("promoter", 40, 145, "AmpR promoter"),
            feature("CDS", 145, 1006, "AmpR"),
            feature("rep_origin", 1200, 1789, "ori", reverse=True),
            feature("primer_bind", 2050, 2067, "M13 rev"),
            feature("CDS", 2100, 2820, "lacZ alpha", reverse=True),
            feature("misc_feature", 2300, 2360, "MCS"),
            feature("promoter", 2820, 2851, "lac promoter", reverse=True),
            feature("protein_bind", 2860, 2877, "CAP site"),
            feature("primer_bind", 2900, 2917, "M13 fwd", reverse=True),
            feature("terminator", 3000, 3087, "rrnB T1 terminator"),
            feature("RBS", 3280, 3295, "RBS"),
            feature("CDS", 3300, 4020, "EGFP"),
            feature("repeat_region", 4100, 4250, "repeat"),
        ),
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("output", type=Path)
    parser.add_argument("--dark", action="store_true", help="the dark theme")
    arguments = parser.parse_args()
    # A crash in Qt would otherwise end the process without a word.
    faulthandler.enable()

    output: Path = arguments.output
    output.mkdir(parents=True, exist_ok=True)
    # Settings of whoever runs this, such as the recent files, stay out of the pictures,
    # and the pictures stay out of the settings.
    settings_folder = output / "settings"
    shutil.rmtree(settings_folder, ignore_errors=True)
    QSettings.setPath(QSettings.Format.IniFormat, QSettings.Scope.UserScope, str(settings_folder))

    app = QApplication([sys.argv[0]])
    # Numbers as in the English interface, whatever this computer is set to.
    QLocale.setDefault(QLocale(QLocale.Language.English, QLocale.Country.UnitedStates))
    from gui.fonts import apply_ui_font, load_fonts
    from gui.theme import apply_theme

    # As gui/app.py starts the program, so that the pictures show what users see.
    apply_theme(app, dark=arguments.dark)
    load_fonts()
    apply_ui_font(app)

    from core.analysis import classify, rebase_enzymes, standard_lanes
    from core.analysis.properties import guess_properties
    from gui.dialogs import FeatureDialog
    from gui.main_window import MainWindow
    from gui.map_view import MapMode
    from gui.properties_dialog import PropertiesDialog, PropertyQuestion

    prefix = f"fusion-{'dark' if arguments.dark else 'light'}"

    from gui.selection_bar import FADE_MS

    def shot(widget: QWidget, name: str) -> None:
        # Long enough for the selection bar to have faded in.
        QTest.qWait(FADE_MS + 50)
        widget.grab().save(str(output / f"{prefix}-{name}.png"))

    window = MainWindow()
    window.resize(1280, 800)
    window.show()
    shot(window, "1-welcome")

    construct = output / "pDemo.gb"
    write_file([demo_record()], construct)
    window.load_file(construct)
    window.feature_view.selectRow(2)
    shot(window, "2-circular")

    # The work area wide (A, B and C side by side) and on a laptop (C open over A and B).
    for width, height in ((1600, 1000), (1280, 800)):
        window.resize(width, height)
        app.processEvents()
        window.work_area.open_tools()
        shot(window, f"2a-shell-{width}x{height}")
    window.work_area.close_tools()

    # Panel C opened over the views, with the enzymes in front.
    window.work_area.open_tools()
    window.tool_panel.set_current("enzymes")
    shot(window, "2b-circular-tables")
    window.tool_panel.set_current("features")
    window.work_area.close_tools()

    # A range in the sequence: the selection bar over it, the menu of a right-click,
    # and the field that typing opens at the caret.
    window.selection.select_range(300, 345)
    shot(window, "2c-selection-bar")
    window.show_context_menu(window.sequence_view.mapToGlobal(QPoint(120, 120)))
    menu = window.context_menu_shown
    if menu is not None:
        shot(menu, "2d-context-menu")
        menu.close()
    window.selection.select_range(320, 320)
    window._ask_for_bases("GAATTC")
    shot(window, "2e-insert-field")
    if window.insert_field is not None:
        QApplication.sendEvent(
            window.insert_field,
            QKeyEvent(QEvent.Type.KeyPress, Qt.Key.Key_Escape, Qt.KeyboardModifier.NoModifier),
        )

    window.set_map_mode(MapMode.LINEAR)
    window.set_translation(3)
    window.find_bar.open_bar()
    window.find_bar.pattern_edit.setText("GGATCC")
    window.find("GGATCC")
    shot(window, "3-linear-translation-find")

    window.load_file(PROJECT_ROOT / "tests" / "reference" / "two_fragments.fasta")
    window.header.record_combo.setCurrentIndex(1)
    shot(window, "4-records-primer")

    # The start page as the first tab, with both files open in theirs.
    window.show_start_page()
    shot(window, "4b-start-page-tab")

    # Asked when opening a FASTA file whose sequences may be circular.
    unsure = [
        SequenceRecord("construct_7", "ACGT" * 800, description="assembled from three parts"),
        SequenceRecord("linker", "GCGGCCGCAGGCCG"),
        SequenceRecord("clone3", "ACGT" * 1200, description="pcDNA3.1 with insert"),
    ]
    properties = PropertiesDialog(
        "clones.fasta",
        [
            PropertyQuestion(i, record, guess_properties(record), classify(record))
            for i, record in enumerate(unsure)
        ],
    )
    properties.show()
    shot(properties, "4c-properties-dialog")
    properties.close()

    window.load_file(construct)
    record = window.current_record
    dialog = FeatureDialog(len(record), record.is_circular, feature=record.features[2])
    dialog.show()
    shot(dialog, "5-feature-dialog")
    dialog.close()

    # The virtual digest: uncut, two single digests and the double digest, with the
    # ladders the settings choose for these fragment sizes.
    enzymes = [rebase_enzymes().get(name) for name in ("EcoRI", "PstI")]
    gel = window.open_task("digest", window.open_files.current)
    gel.set_lanes(standard_lanes(enzymes))
    gel.select_fragment(3, 0)
    shot(window, "6-digest")
    window.show_source(gel)
    window.close_task(gel)

    # Settings and management, tabs of the window without a source file.
    shown = window.open_files.current
    settings = window.show_settings()
    shot(window, "7-settings")
    window.close_task(settings)
    window.show_manage("ladders")
    shot(window, "7-manage")
    window.show_manage("map_styles")
    shot(window, "7-manage-map-styles")
    window.close_task(window._shown_task)
    window.show_file(shown)

    # The map editor, a tab of the window: with a feature picked, and with nothing picked.
    editor = window.show_map_editor()
    app.processEvents()
    session = editor.session
    feature = next(e.group for e in session.drawing.elements if e.key.endswith(":shape"))
    session.select([feature])
    shot(window, "9-map-editor-selection")
    session.select([])
    editor.inspector.details_button.setChecked(True)
    shot(window, "9-map-editor-picture")
    window.close_task(editor)

    # The multiple alignment and the secondary structure, tabs of the window.
    bases = demo_record().sequence[:96]
    other = "A" if bases[60] != "A" else "C"
    rows = [
        ("pDemo", bases),
        ("clone_1", bases[:30] + "---" + bases[33:]),
        ("clone_2", bases[:60] + other + bases[61:]),
        ("clone_3", "--" + bases[2:80] + other * 2 + bases[82:]),
    ]
    write_alignment(output / "clones.aln", rows, AlignmentFormat.CLUSTAL)
    multiple = window.show_multiple_alignment()
    multiple.open_alignment(output / "clones.aln")
    shot(window, "10-multiple-alignment")
    window.close_task(multiple)
    if structure_available():
        folded = window.open_task("structure", None)
        hairpin = "GGGAGGTCGTTACATCTGGGTAACACCGGTACTGATCCGGTGACCTCCC"
        folded.fold("hairpin", hairpin, is_rna=False, temperature=37.0, sodium_mm=150.0)
        folded.run.wait(60_000)
        app.processEvents()
        shot(window, "11-secondary-structure")
        window.close_task(folded)

    # A new window starts on the welcome page, which now lists the files opened above.
    welcome = MainWindow()
    welcome.resize(1280, 800)
    welcome.show()
    shot(welcome, "8-welcome-recent")
    welcome.close()

    window.may_discard_changes = lambda: True
    window.close()
    # Delete the windows while the application still exists, not at interpreter exit.
    shiboken6.delete(dialog)
    shiboken6.delete(properties)
    shiboken6.delete(window)
    shiboken6.delete(welcome)
    app.processEvents()
    print(f"written to {output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
