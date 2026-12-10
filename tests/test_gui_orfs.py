"""ORFs in the main window: shown in map and sequence, settings, annotating an ORF.

Expected ORFs of pUC19 (L09137.2) come from tests/test_orf.py, where they are checked
against the annotation of pBR322 and the lac operon.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from PySide6.QtCore import QCoreApplication, QEvent, QPointF, Qt
from PySide6.QtGui import QMouseEvent
from PySide6.QtPrintSupport import QPrinter
from PySide6.QtWidgets import QWidget

from core.analysis import RecordKind
from core.io import write_file
from core.model import SequenceRecord, Topology
from gui.main_window import MainWindow
from gui.map_view import MapMode
from gui.settings import OrfSettings, orf_settings, orfs_shown, settings
from gui.settings_dialog import SettingsDialog

REFERENCE = Path(__file__).parent / "reference"


@pytest.fixture
def puc19(window: MainWindow) -> MainWindow:
    assert window.open_path(REFERENCE / "pUC19_L09137.2.gb")
    return window


def _locations(orfs) -> set[str]:
    return {orf.location.to_insdc() for orf in orfs}


def _click(widget: QWidget, point: QPointF) -> None:
    event = QMouseEvent(
        QEvent.Type.MouseButtonPress,
        point,
        widget.mapToGlobal(point),
        Qt.MouseButton.LeftButton,
        Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.NoModifier,
    )
    widget.mousePressEvent(event)


@pytest.fixture
def holder(qapp):
    widget = QWidget()
    yield widget
    widget.deleteLater()
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)


def test_orfs_are_shown_in_map_and_sequence_when_asked(puc19: MainWindow) -> None:
    # bla and lacZ alpha at the default minimum of 100 codons (test_orf.py).
    assert {"complement(1626..2486)", "complement(146..469)"} <= _locations(puc19.orfs)
    assert not puc19.show_orfs_action.isChecked()
    assert puc19.map_view.orfs == () and puc19.sequence_view.orfs == ()

    puc19.set_orfs_shown(True)
    assert puc19.map_view.orfs == puc19.orfs
    assert puc19.sequence_view.orfs == puc19.orfs
    assert orfs_shown()  # kept for the next session
    layout = puc19.sequence_view.layout_
    assert layout is not None
    assert any(bar.feature_index < 0 for row in range(layout.row_count) for bar in layout.bars(row))
    for mode in MapMode:
        puc19.set_map_mode(mode)
        assert puc19.map_view.orf_points()

    puc19.set_orfs_shown(False)
    assert puc19.map_view.orfs == () and not orfs_shown()


def test_clicking_an_orf_selects_it_and_it_can_become_a_feature(puc19: MainWindow) -> None:
    puc19.set_orfs_shown(True)
    puc19.set_map_mode(MapMode.CIRCULAR)
    bla = next(o for o in puc19.orfs if o.location.to_insdc() == "complement(1626..2486)")
    index = puc19.orfs.index(bla)
    point = next(p for i, p in puc19.map_view.orf_points() if i == index)
    assert puc19.map_view.orf_at(point) == index

    _click(puc19.map_view, point)
    assert puc19.selection.location == bla.location
    assert puc19.add_orf_action.isEnabled()

    features = len(puc19.current_record.features)
    puc19.add_orf_as_feature()
    record = puc19.current_record
    assert len(record.features) == features + 1
    added = [f for f in record.features if f.type == "CDS"]
    assert len(added) == 1
    cds = added[0]
    assert cds.location == bla.location
    assert cds.qualifier("translation") == bla.protein
    assert cds.qualifier("codon_start") == "1"
    assert "286" in cds.label

    puc19.document.undo_stack.undo()
    assert len(puc19.current_record.features) == features


def test_orf_settings_change_the_search_and_are_kept(puc19: MainWindow) -> None:
    before = len(puc19.orfs)
    puc19.set_orf_settings(OrfSettings(min_codons=25))
    assert len(puc19.orfs) > before
    assert orf_settings() == OrfSettings(min_codons=25)

    puc19.set_orf_settings(OrfSettings(min_codons=25, starts="any"))
    assert all(orf.codons >= 25 for orf in puc19.orfs)
    assert orf_settings().starts == "any"


def test_nonsense_in_the_settings_file_falls_back_to_the_defaults(qapp) -> None:
    store = settings()
    store.setValue("orfs/min_codons", "many")
    store.setValue("orfs/start_codons", "gtg")
    store.setValue("orfs/genetic_code", 7)
    store.setValue("orfs/include_open_ends", "perhaps")
    assert orf_settings() == OrfSettings()
    store.setValue("orfs/min_codons", 3)  # below the floor
    assert orf_settings().min_codons == OrfSettings().min_codons


def test_settings_dialog_has_an_orf_page(window: MainWindow, holder: QWidget) -> None:
    chosen = OrfSettings(min_codons=50, starts="alternative", table=11, include_open_ends=True)
    dialog = SettingsDialog(window.ladder_defaults(), [], holder, orf_settings=chosen)
    assert dialog.orf_settings() == chosen
    dialog.orf_length_box.setValue(75)
    dialog.orf_starts_combo.setCurrentIndex(dialog.orf_starts_combo.findData("atg"))
    assert dialog.orf_settings() == OrfSettings(75, "atg", 11, True)


def test_primers_and_reads_have_no_orfs(window: MainWindow, tmp_path: Path) -> None:
    path = tmp_path / "primer.fasta"
    path.write_text(">M13fwd\nGTAAAACGACGGCCAGT\n", encoding="utf-8")
    assert window.open_path(path)
    assert window.record_kind().kind is RecordKind.PRIMER
    assert window.orfs == ()


def test_orfs_are_printed_with_the_sequence(puc19: MainWindow, tmp_path: Path) -> None:
    puc19.set_orfs_shown(True)
    target = tmp_path / "orfs.pdf"
    printer = QPrinter(QPrinter.PrinterMode.HighResolution)
    printer.setOutputFormat(QPrinter.OutputFormat.PdfFormat)
    printer.setOutputFileName(str(target))
    assert puc19.print_sequence(printer) >= 1
    assert target.read_bytes().startswith(b"%PDF")


def test_a_frame_without_stop_is_named(window: MainWindow, tmp_path: Path) -> None:
    # GCA repeated: frame +1 reads Ala all round, no frame of this ring has a stop on
    # the top strand; the bottom strand reads TGC (Cys) GCT (Ala) CTG (Leu): none either.
    path = tmp_path / "gca.gb"
    write_file([SequenceRecord("gca", "GCA" * 200, Topology.CIRCULAR)], path)
    assert window.open_path(path)
    window.set_orfs_shown(True)
    assert window.orfs == ()
    assert window.analysis.open_frames == (1, 2, 3, -1, -2, -3)
    label = window.header.orf_notice_label
    assert label.isVisibleTo(window) and "+1" in label.text() and "-3" in label.text()
    window.set_orfs_shown(False)
    assert not label.isVisibleTo(window)
