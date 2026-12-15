from __future__ import annotations

import datetime
import random
import subprocess
import sys
import time
from pathlib import Path

import pytest
from PySide6.QtCore import QEvent, QLocale, QPointF, QRectF, Qt
from PySide6.QtGui import QImage, QMouseEvent, QPalette
from PySide6.QtWidgets import QApplication, QWidget

from core.analysis import RecordKind
from core.io import FileFormat, SequenceFileError, read_file, write_file
from core.model import (
    Feature,
    Location,
    Metadata,
    Qualifier,
    Segment,
    SequenceRecord,
    Strand,
    Topology,
)
from gui.feature_style import FeatureClass, Theme, class_of, feature_class, is_displayed
from gui.feature_table import FeatureTableModel
from gui.main_window import MainWindow
from gui.map_view import MapMode, MapWidget, export_map
from gui.selection import Selection
from gui.sequence_view import SequenceView

PROJECT_ROOT = Path(__file__).parent.parent

# Rows of the feature table for tests/reference/synthetic_circular.gb
SOURCE, CDS, FORWARD_BLOCK, REV_A, SPANS_ORIGIN, SPANS_ORIGIN_REVERSE = 0, 1, 2, 3, 4, 5
CUT_SITE = 7


def _row(model: FeatureTableModel, row: int) -> list:
    return [model.data(model.index(row, column)) for column in range(model.columnCount())]


def _mouse(
    widget: QWidget,
    kind: QEvent.Type,
    point: QPointF,
    modifiers: Qt.KeyboardModifier = Qt.KeyboardModifier.NoModifier,
) -> None:
    held = (
        Qt.MouseButton.NoButton
        if kind == QEvent.Type.MouseButtonRelease
        else Qt.MouseButton.LeftButton
    )
    button = Qt.MouseButton.NoButton if kind == QEvent.Type.MouseMove else Qt.MouseButton.LeftButton
    event = QMouseEvent(kind, point, widget.mapToGlobal(point), button, held, modifiers)
    QApplication.sendEvent(widget, event)


def _click(widget: QWidget, point: QPointF, **kwargs) -> None:
    _mouse(widget, QEvent.Type.MouseButtonPress, point, **kwargs)
    _mouse(widget, QEvent.Type.MouseButtonRelease, point, **kwargs)


def _sampled_colours(image: QImage, step: int = 3) -> set[int]:
    return {
        image.pixel(x, y)
        for y in range(0, image.height(), step)
        for x in range(0, image.width(), step)
    }


def _drawn_fills(widget: QWidget) -> set[FeatureClass]:
    """The feature classes whose fill colour shows up somewhere in a widget.

    Looks for exact colours, so it does not depend on fonts or on how edges are smoothed.
    """
    theme = Theme.from_palette(widget.palette())
    colours = _sampled_colours(widget.grab().toImage())
    return {cls for cls in FeatureClass if theme.fill(cls).rgb() in colours}


# The classes of the features in tests/reference/synthetic_circular.gb
REFERENCE_CLASSES = {FeatureClass.CODING, FeatureClass.GENE, FeatureClass.OTHER}


# --------------------------------------------------------------------------- window


def test_empty_window(window: MainWindow) -> None:
    assert window.document is None
    assert window.current_record is None
    assert window.pages.currentWidget() is window.placeholder
    assert window.messages_dock.isHidden()
    for action in (
        window.save_as_action,
        window.export_map_action,
        window.select_all_action,
        window.copy_action,
        window.copy_reverse_action,
    ):
        assert not action.isEnabled()
    assert window.selected_sequence() == ""


def test_loading_a_file_shows_its_content(loaded: MainWindow) -> None:
    window = loaded
    record = window.current_record
    assert record is not None

    # Qt shows the [*] as a marker only while there are unsaved changes
    assert window.windowTitle() == "synthetic_circular.gb[*] - Klados"
    assert not window.isWindowModified()
    assert window.save_as_action.isEnabled()
    assert window.export_map_action.isEnabled()
    assert window.pages.currentWidget() is not window.placeholder
    assert window.header.record_combo.isHidden()  # a single record needs no list
    assert window.messages_dock.isHidden()

    assert window.header.name_label.text() == "SYNTH_CIRC"
    details = window.header.details_label.text()
    assert details.startswith("120 bp")
    assert "circular" in details
    assert "DNA" in details
    assert details.endswith("Features: 11")
    assert window.header.description_label.text().startswith("Synthetic circular test construct")

    model = window.feature_model
    assert model.rowCount() == 11
    assert [
        model.headerData(column, Qt.Orientation.Horizontal) for column in range(model.columnCount())
    ] == ["Type", "Name", "Location", "Strand", "Length"]
    assert _row(model, FORWARD_BLOCK) == ["misc_feature", "forward block", "11..40", "+", 30]
    assert _row(model, REV_A) == ["gene", "revA", "complement(51..80)", "-", 30]
    assert _row(model, 9)[2:] == ["join(complement(1..5),21..25)", "+/-", 10]

    assert window.map_view.record is record
    assert window.map_view.mode is MapMode.CIRCULAR
    assert window.circular_action.isChecked()
    assert window.sequence_view.record is record
    assert window.sequence_view.bases_per_row % 10 == 0


def test_switching_between_records(window: MainWindow, reference_dir: Path) -> None:
    window.load_file(reference_dir / "two_fragments.fasta")
    assert not window.header.record_combo.isHidden()
    # the 18 bases of frag_B are taken for a primer
    assert [window.header.record_combo.itemText(i) for i in range(2)] == [
        "frag_A",
        "frag_B  (Primer)",
    ]
    assert window.header.name_label.text() == "frag_A"
    # linear molecules open with the linear map
    assert window.map_view.mode is MapMode.LINEAR
    assert window.linear_action.isChecked()

    window.selection.select_range(0, 5)
    window.header.record_combo.setCurrentIndex(1)
    assert window.header.name_label.text() == "frag_B"
    assert window.header.details_label.text().startswith("18 nt")
    assert window.feature_model.rowCount() == 0
    assert window.sequence_view.record is window.current_record
    # a selection belongs to one record and does not carry over
    assert window.selection.location is None


def test_import_warnings_are_shown(window: MainWindow, tmp_path: Path, reference_dir: Path) -> None:
    text = (reference_dir / "synthetic_circular.gb").read_text(encoding="utf-8")
    damaged = tmp_path / "damaged.gb"
    damaged.write_text(text.replace("11..40", "11..400"), encoding="utf-8")

    window.load_file(damaged)
    # listed, but the window stays closed until opened from the View menu
    assert window.messages_dock.isHidden()
    assert window.message_list.count() == 1
    assert "forward block" in window.message_list.item(0).text()
    assert window.feature_model.rowCount() == 10

    # loading a clean file clears the messages again
    window.load_file(reference_dir / "synthetic_circular.gb")
    assert window.messages_dock.isHidden()
    assert window.message_list.count() == 0


def test_save_as_writes_what_was_loaded(
    window: MainWindow, reference_dir: Path, tmp_path: Path
) -> None:
    loaded = window.load_file(reference_dir / "synthetic_circular.gb")

    genbank = tmp_path / "copy.gb"
    window.save_as(genbank, FileFormat.GENBANK)
    assert read_file(genbank).records == loaded.records
    assert window.messages_dock.isHidden()

    fasta = tmp_path / "copy.fasta"
    window.save_as(fasta, FileFormat.FASTA)
    assert read_file(fasta).records[0].sequence == loaded.records[0].sequence
    # FASTA drops features and topology, and says so
    assert not window.messages_dock.isHidden()
    assert "FASTA stores the sequence only" in window.message_list.item(0).text()


def test_failed_load_keeps_the_current_document(loaded: MainWindow, tmp_path: Path) -> None:
    broken = tmp_path / "broken.txt"
    broken.write_text("not a sequence", encoding="utf-8")
    with pytest.raises(SequenceFileError):
        loaded.load_file(broken)
    assert loaded.header.name_label.text() == "SYNTH_CIRC"


def test_save_without_document(window: MainWindow, tmp_path: Path) -> None:
    with pytest.raises(SequenceFileError, match="no file to save"):
        window.save_as(tmp_path / "x.gb", FileFormat.GENBANK)


# --------------------------------------------------------------------------- selection


def test_selection_reports_each_change_once(qapp) -> None:
    selection = Selection()
    changes = []
    selection.changed.connect(lambda: changes.append(selection.location))

    selection.select_range(10, 40)
    selection.select_range(10, 40)  # nothing new
    assert changes == [Location.simple(10, 40)]
    assert selection.feature_index is None

    location = Location.simple(50, 80, Strand.REVERSE)
    selection.select_feature(3, location)
    assert (selection.feature_index, selection.location) == (3, location)
    selection.clear()
    selection.clear()
    assert changes == [Location.simple(10, 40), location, None]


def test_selecting_in_the_table_selects_everywhere(loaded: MainWindow) -> None:
    window = loaded
    window.feature_view.selectRow(REV_A)

    assert window.selection.feature_index == REV_A
    assert window.selection.location == Location.simple(50, 80, Strand.REVERSE)
    fields = window.selection_fields.fields()
    assert fields[:3] == ["revA: complement(51..80)", "30 bp", "10 aa"]
    assert fields[3].startswith("GC ")
    assert window.copy_action.isEnabled()

    # what is copied follows the display: the top strand, left to right
    assert window.selected_sequence() == "TCCCCGGGTACCGAGCTCGAATTCACTGGC"
    assert window.selected_sequence(as_reverse_complement=True) == "GCCAGTGAATTCGAGCTCGGTACCCGGGGA"


def test_copy_puts_the_selected_bases_on_the_clipboard(loaded: MainWindow) -> None:
    window = loaded
    clipboard = QApplication.clipboard()

    window.feature_view.selectRow(SPANS_ORIGIN_REVERSE)
    window.copy_action.trigger()
    assert clipboard.text() == "GGCGTTATGACC"  # 115..120 then 1..6
    window.copy_reverse_action.trigger()
    assert clipboard.text() == "GGTCATAACGCC"

    window.feature_view.selectRow(SPANS_ORIGIN)
    window.copy_action.trigger()
    assert clipboard.text() == "CCCTGGCGTTATGACCATGA"

    # a site between two bases has nothing to copy
    window.feature_view.selectRow(CUT_SITE)
    assert window.selection_fields.fields() == ["cut site: 60^61", "0 bp"]
    assert not window.copy_action.isEnabled()
    assert not window.copy_reverse_action.isEnabled()


def test_select_all(loaded: MainWindow, reference_sequence: str) -> None:
    loaded.select_all_action.trigger()
    assert loaded.selection.location == Location.simple(0, 120)
    assert loaded.selection.feature_index is None
    fields = loaded.selection_fields.fields()
    assert fields[:3] == ["1..120", "120 bp", "40 aa"] and fields[3].startswith("GC ")
    assert loaded.selected_sequence() == reference_sequence
    # a free range deselects the table row
    assert not loaded.feature_view.selectionModel().hasSelection()


# --------------------------------------------------------------------------- map


@pytest.mark.parametrize("mode", list(MapMode))
def test_every_displayed_feature_can_be_hit_on_the_map(loaded: MainWindow, mode: MapMode) -> None:
    window = loaded
    # The map alone: beside sequence and tools it is too narrow for every label.
    window.header.view_buttons["map"].click()
    QApplication.processEvents()
    window.set_map_mode(mode)
    record = window.current_record
    assert record is not None
    map_view = window.map_view

    assert map_view.feature_anchor(SOURCE) is None  # the source feature is not drawn
    for index, feature in enumerate(record.features):
        if not is_displayed(feature):
            continue
        anchor = map_view.feature_anchor(index)
        assert anchor is not None, feature.label
        assert map_view.feature_at(anchor) == index, feature.label
    assert map_view.feature_at(QPointF(2, 2)) is None
    assert set(map_view.labelled_features()) == set(range(1, 11))


def test_clicking_the_map_selects_the_feature(loaded: MainWindow) -> None:
    window = loaded
    map_view = window.map_view

    _click(map_view, map_view.feature_anchor(FORWARD_BLOCK))
    assert window.selection.feature_index == FORWARD_BLOCK
    assert window.feature_view.currentIndex().row() == FORWARD_BLOCK
    assert window.selected_sequence() == "TTACGCCAAGCTTGCATGCCTGCAGGTCGA"

    _click(map_view, map_view.feature_anchor(REV_A))
    assert window.selection.feature_index == REV_A
    assert window.feature_view.currentIndex().row() == REV_A

    _click(map_view, QPointF(2, 2))
    assert window.selection.location is None
    assert not window.feature_view.selectionModel().hasSelection()
    assert window.selection_fields.fields() == []


def test_map_is_drawn_in_both_modes(loaded: MainWindow) -> None:
    assert _drawn_fills(loaded.map_view) >= REFERENCE_CLASSES
    loaded.feature_view.selectRow(CDS)
    loaded.set_map_mode(MapMode.LINEAR)
    assert _drawn_fills(loaded.map_view) >= REFERENCE_CLASSES


def test_map_zoom(loaded: MainWindow) -> None:
    scroll, widget = loaded.map_scroll, loaded.map_view
    scroll.resize(400, 300)
    fitted = widget.size()
    loaded.zoom_in_action.trigger()
    assert widget.width() > fitted.width() and widget.height() > fitted.height()
    loaded.set_map_mode(MapMode.LINEAR)
    assert widget.width() > fitted.width() and widget.height() <= scroll.viewport().height()
    loaded.fit_map_action.trigger()
    assert scroll.zoom == 1 and widget.width() == scroll.viewport().width()
    loaded.zoom_out_action.trigger()  # never smaller than the panel
    assert scroll.zoom == 1


@pytest.mark.parametrize("size", [(1600, 1000), (1280, 700)], ids=["tall", "low"])
def test_zoom_closes_in_on_the_ring(loaded: MainWindow, qapp, size) -> None:
    loaded.resize(*size)
    qapp.processEvents()
    scroll, widget = loaded.map_scroll, loaded.map_view

    def radius() -> float:
        return widget.ring_point(180).y() / 2 - widget.ring_point(0).y() / 2

    def in_view(angle: float) -> QPointF:
        return widget.mapToParent(widget.ring_point(angle))

    def off_middle(angle: float) -> float:
        middle = QPointF(scroll.viewport().rect().center())
        return (in_view(angle) - middle).manhattanLength()

    fitted = radius()
    for _ in range(12):  # the buttons zoom at the middle, where the plasmid is empty
        loaded.zoom_in_action.trigger()
        assert off_middle(0) <= 3  # the top of the ring, from the first step on
    assert scroll.zoom == 32
    assert radius() > 20 * fitted  # a flat arc by now
    for angle in (90, 180, -90, 0):  # every side of the ring has room to come there
        scroll.show_ring(angle)
        assert off_middle(angle) <= 3

    loaded.fit_map_action.trigger()
    assert widget.contentsMargins().isNull()  # the free room goes with the zoom
    pointed = in_view(90)  # the wheel zooms where the mouse is
    scroll.set_zoom(4, pointed)
    assert (in_view(90) - pointed).manhattanLength() <= 3


def _settle(qapp) -> None:
    for _ in range(4):  # splitter and scrollbars lay out in later passes
        qapp.processEvents()


def test_zoomed_ring_stays_in_view_when_the_map_changes_size(loaded: MainWindow, qapp) -> None:
    scroll, widget = loaded.map_scroll, loaded.map_view

    def ring_in_view() -> bool:
        _settle(qapp)
        view = widget.visibleRegion().boundingRect()
        return any(view.contains(widget.ring_point(a / 10).toPoint()) for a in range(3600))

    scroll.set_zoom(32)
    assert ring_in_view()
    loaded.work_area.grip.click()  # C closes, the map grows
    assert ring_in_view()
    loaded.work_area.grip.click()
    assert ring_in_view()
    loaded.resize(1750, 900)
    assert ring_in_view()
    loaded.set_map_mode(MapMode.LINEAR)
    _settle(qapp)
    loaded.set_map_mode(MapMode.CIRCULAR)
    assert ring_in_view()


@pytest.mark.parametrize("mode", [MapMode.CIRCULAR, MapMode.LINEAR])
def test_every_zoomed_view_has_a_position_number(window: MainWindow, qapp, tmp_path, mode) -> None:
    path = tmp_path / "plasmid.gb"
    write_file([SequenceRecord("plasmid", "ACGT" * 1000, Topology.CIRCULAR)], path)
    window.load_file(path)
    scroll, widget = window.map_scroll, window.map_view
    window.set_map_mode(mode)
    bar = scroll.horizontalScrollBar()
    for zoom in (8, 17, 32):
        scroll.set_zoom(zoom)
        for tenth in range(11):
            if mode is MapMode.LINEAR:
                bar.setValue(round(bar.maximum() * tenth / 10))
            else:  # round the circle
                aim = widget.ring_point(36 * tenth) - QPointF(scroll.viewport().rect().center())
                bar.setValue(round(aim.x()))
                scroll.verticalScrollBar().setValue(round(aim.y()))
            _settle(qapp)
            view = QRectF(widget.visibleRegion().boundingRect())
            numbers = [t.rect for t in widget._current_scene().ticks if t.rect is not None]
            # The top is where the buttons lead, "1" alone would not say how far one is.
            needed = 2 if mode is MapMode.CIRCULAR and tenth == 0 else 1
            assert sum(view.intersects(rect) for rect in numbers) >= needed, (zoom, tenth)


@pytest.mark.parametrize("size", [(1600, 1000), (1280, 800)])  # wide and laptop
def test_zoom_buttons_stay_at_the_top_of_the_plasmid(
    window: MainWindow, qapp, tmp_path, size
) -> None:
    path = tmp_path / "plasmid.gb"
    write_file([SequenceRecord("plasmid", "ACGT" * 1000, Topology.CIRCULAR)], path)
    window.load_file(path)
    window.resize(*size)
    _settle(qapp)
    scroll, widget = window.map_scroll, window.map_view
    for press in range(9):
        window.zoom_in_action.trigger()
        _settle(qapp)
        top = widget.mapToParent(widget.ring_point(0))
        # Scrollbars coming up may shift the middle by half their width, nothing adds up.
        assert abs(top.x() - scroll.viewport().width() / 2) <= 20, press


def test_map_without_features_and_without_record(qapp) -> None:
    widget = MapWidget(Selection())
    widget.resize(500, 400)
    assert widget.feature_at(QPointF(250, 200)) is None
    assert not widget.grab().isNull()

    widget.set_record(SequenceRecord("empty", ""))
    assert not widget.grab().isNull()
    widget.set_record(SequenceRecord("bare", "ACGT" * 30, Topology.CIRCULAR))
    assert widget.labelled_features() == []
    # backbone, scale and title are drawn even without features
    assert len(_sampled_colours(widget.grab().toImage())) > 2
    with pytest.raises(ValueError, match=r"cannot export a map as \.txt"):
        widget.export(Path("map.txt"))


@pytest.mark.parametrize("mode", list(MapMode))
def test_map_export(loaded: MainWindow, tmp_path: Path, mode: MapMode) -> None:
    loaded.set_map_mode(mode)
    png, svg, pdf = (tmp_path / f"map{suffix}" for suffix in (".png", ".svg", ".pdf"))
    for path in (png, svg, pdf):
        loaded.map_view.export(path)

    image = QImage(str(png))
    assert not image.isNull()
    assert image.width() >= 2000
    # exports are on white and in the light colours, whatever the screen theme
    assert image.pixelColor(2, 2).name() == "#ffffff"
    theme = Theme.for_export()
    assert {theme.fill(cls).rgb() for cls in REFERENCE_CLASSES} <= _sampled_colours(image, 5)

    # Text stays text in the SVG. Only short labels are checked: longer ones may be
    # shortened, depending on the font of the machine.
    drawing = svg.read_text(encoding="utf-8")
    assert drawing.lstrip().startswith("<?xml")
    for text in ("SYNTH_CIRC", "Coding", "Gene", "Other"):
        assert f">{text}</text>" in drawing
    # A name along an arc is text too, letter by letter.
    if mode is MapMode.CIRCULAR:
        assert all(f">{letter}</text>" in drawing for letter in "revA")
    else:
        assert ">revA</text>" in drawing
    assert drawing.count("<text") >= 15

    assert pdf.read_bytes().startswith(b"%PDF")
    assert pdf.stat().st_size > 1000


def test_export_without_a_record(qapp, tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="no map to export"):
        MapWidget(Selection()).export(tmp_path / "map.png")


def test_export_to_an_unwritable_place(loaded: MainWindow, tmp_path: Path) -> None:
    record = loaded.current_record
    assert record is not None
    for suffix in (".png", ".svg", ".pdf"):
        with pytest.raises(OSError, match="Cannot write"):
            export_map(
                record, MapMode.CIRCULAR, tmp_path / "missing" / f"map{suffix}", loaded.font()
            )


# --------------------------------------------------------------------------- sequence view


def _boundary_point(view: SequenceView, position: int) -> QPointF:
    """A point on the top strand exactly in front of a base, in viewport coordinates."""
    layout = view.layout_
    assert layout is not None
    row = layout.row_of(position)
    x = layout.x_of_boundary(row, position - layout.row_start(row))
    y = layout.strands_top(row) + layout.metrics.line_height / 2
    return QPointF(x, y - view.verticalScrollBar().value())


def test_clicking_a_feature_bar_in_the_sequence_view(loaded: MainWindow) -> None:
    view = loaded.sequence_view
    layout = view.layout_
    assert layout is not None
    bar = next(bar for bar in layout.bars(0) if bar.feature_index == FORWARD_BLOCK)
    left, top, right, bottom = layout.bar_rect(0, bar)

    _click(view.viewport(), QPointF((left + right) / 2, (top + bottom) / 2))
    assert loaded.selection.feature_index == FORWARD_BLOCK
    assert loaded.feature_view.currentIndex().row() == FORWARD_BLOCK


def test_clicking_places_the_cursor_and_dragging_selects(loaded: MainWindow) -> None:
    view = loaded.sequence_view
    viewport = view.viewport()

    # a click puts the cursor between two bases
    _mouse(viewport, QEvent.Type.MouseButtonPress, _boundary_point(view, 4))
    assert loaded.selection.location == Location.simple(4, 4)
    assert loaded.selection_fields.fields() == ["4^5", "0 bp"]
    _mouse(viewport, QEvent.Type.MouseMove, _boundary_point(view, 25))
    _mouse(viewport, QEvent.Type.MouseButtonRelease, _boundary_point(view, 25))
    assert loaded.selection.location == Location.simple(4, 25)
    assert loaded.selection.feature_index is None
    fields = loaded.selection_fields.fields()
    assert fields[:3] == ["5..25", "21 bp", "7 aa"] and fields[3].startswith("GC ")
    assert loaded.selected_sequence() == "CCATGATTACGCCAAGCTTGC"

    # dragging backwards selects the same way
    _mouse(viewport, QEvent.Type.MouseButtonPress, _boundary_point(view, 25))
    _mouse(viewport, QEvent.Type.MouseMove, _boundary_point(view, 4))
    _mouse(viewport, QEvent.Type.MouseButtonRelease, _boundary_point(view, 4))
    assert loaded.selection.location == Location.simple(4, 25)

    # shift-click extends from where the last selection started
    _click(viewport, _boundary_point(view, 10))
    _click(viewport, _boundary_point(view, 40), modifiers=Qt.KeyboardModifier.ShiftModifier)
    assert loaded.selection.location == Location.simple(10, 40)
    assert loaded.selected_sequence() == "TTACGCCAAGCTTGCATGCCTGCAGGTCGA"

    # a click beside the sequence clears the selection
    _click(viewport, QPointF(2, 2))
    assert loaded.selection.location is None


def test_holding_the_button_shows_the_position(loaded: MainWindow, qapp) -> None:
    view = loaded.sequence_view
    viewport, label = view.viewport(), view._held_position
    inside = QPointF(view.layout_.metrics.char_width / 2, 0)
    view._hold_timer.setInterval(0)

    # a click alone shows nothing, not even later
    _click(viewport, _boundary_point(view, 4) + inside)
    qapp.processEvents()
    assert not label.isVisible()

    _mouse(viewport, QEvent.Type.MouseButtonPress, _boundary_point(view, 24) + inside)
    assert not label.isVisible()
    qapp.processEvents()
    assert label.isVisible() and label.text() == "25"
    assert label.geometry().bottom() < _boundary_point(view, 24).y()
    assert viewport.rect().contains(label.geometry())

    # it follows the pointer, stays inside the view, and goes with the button
    _mouse(viewport, QEvent.Type.MouseMove, _boundary_point(view, 0) + inside)
    assert label.text() == "1"
    assert viewport.rect().contains(label.geometry())
    _mouse(viewport, QEvent.Type.MouseMove, QPointF(inside.x(), viewport.height() + 500))
    assert viewport.rect().contains(label.geometry())
    _mouse(viewport, QEvent.Type.MouseButtonRelease, _boundary_point(view, 0) + inside)
    assert not label.isVisible()

    # another record takes it away
    _mouse(viewport, QEvent.Type.MouseButtonPress, _boundary_point(view, 4) + inside)
    qapp.processEvents()
    assert label.isVisible()
    view.set_record(view.record)
    assert not label.isVisible()


def test_sequence_view_is_drawn(loaded: MainWindow) -> None:
    loaded.feature_view.selectRow(SPANS_ORIGIN)
    assert _drawn_fills(loaded.sequence_view) >= REFERENCE_CLASSES


def test_narrower_view_has_shorter_rows(loaded: MainWindow, qapp) -> None:
    view = loaded.sequence_view
    wide = view.bases_per_row
    view.resize(320, 400)
    qapp.processEvents()
    assert 10 <= view.bases_per_row < wide
    assert view.bases_per_row % 10 == 0


def _long_record(length: int, feature_count: int) -> SequenceRecord:
    rng = random.Random(42)
    features = []
    for number in range(feature_count):
        start = rng.randrange(0, length - 2500)
        strand = rng.choice((Strand.FORWARD, Strand.REVERSE))
        features.append(
            Feature(
                rng.choice(("CDS", "gene", "promoter", "misc_feature")),
                Location.simple(start, start + rng.randrange(20, 2500), strand),
                (Qualifier("label", f"feature {number}"),),
            )
        )
    return SequenceRecord(
        "long",
        "".join(rng.choices("ACGT", k=length)),
        Topology.CIRCULAR,
        features=tuple(features),
        metadata=Metadata(date=datetime.date(2026, 11, 11)),
    )


def test_selecting_a_distant_feature_scrolls_to_it(window: MainWindow, tmp_path: Path) -> None:
    record = _long_record(6000, 0)
    record = SequenceRecord(
        record.name,
        record.sequence,
        Topology.CIRCULAR,
        features=(Feature("CDS", Location.simple(5000, 5300), (Qualifier("label", "far"),)),),
        metadata=record.metadata,
    )
    path = tmp_path / "long.gb"
    write_file([record], path)
    window.load_file(path)
    view = window.sequence_view
    layout = view.layout_
    assert layout is not None
    assert view.first_visible_row() == 0
    assert layout.total_height > view.viewport().height()

    window.feature_view.selectRow(0)
    target_row = layout.row_of(5000)
    top = layout.row_top(target_row)
    scroll = view.verticalScrollBar().value()
    assert scroll <= top
    assert top + layout.row_height(target_row) <= scroll + view.viewport().height()
    assert view.first_visible_row() > 0


def test_single_stranded_molecules_show_one_strand(window: MainWindow, tmp_path: Path) -> None:
    path = tmp_path / "rna.fasta"
    path.write_text(">r1\nACGUACGUACGU\n", encoding="utf-8")
    window.load_file(path)
    layout = window.sequence_view.layout_
    assert layout is not None
    assert layout.metrics.strands == 1
    assert window.header.details_label.text().startswith("12 nt")


def test_large_construct_stays_responsive(qapp) -> None:
    """200 kb with 400 features: building and drawing must not take noticeable time.

    The limit is generous; it is there to catch work that grows with the square of the
    size, not to measure speed.
    """
    record = _long_record(200_000, 400)
    selection = Selection()
    map_view = MapWidget(selection)
    map_view.resize(600, 500)
    sequence_view = SequenceView(selection)
    sequence_view.resize(700, 500)

    started = time.perf_counter()
    map_view.set_record(record)
    sequence_view.set_record(record)
    assert not map_view.grab().isNull()
    assert not sequence_view.grab().isNull()
    selection.select_feature(399, record.features[399].location)
    assert not sequence_view.grab().isNull()
    map_view.set_mode(MapMode.LINEAR)
    assert not map_view.grab().isNull()
    assert time.perf_counter() - started < 5

    layout = sequence_view.layout_
    assert layout is not None
    assert layout.row_count > 1000


# --------------------------------------------------------------------------- style


def test_feature_classes() -> None:
    assert feature_class("CDS") is FeatureClass.CODING
    assert feature_class("gene") is FeatureClass.GENE
    assert feature_class("promoter") is FeatureClass.REGULATORY
    assert feature_class("terminator") is FeatureClass.TERMINATOR
    assert feature_class("rep_origin") is FeatureClass.ORIGIN
    assert feature_class("primer_bind") is FeatureClass.PRIMER
    assert feature_class("misc_feature") is FeatureClass.OTHER
    assert feature_class("something new") is FeatureClass.OTHER
    assert feature_class("Promoter") is FeatureClass.REGULATORY

    location = Location((Segment(0, 3),))
    assert not is_displayed(Feature("source", location))
    assert is_displayed(Feature("CDS", location))


@pytest.mark.parametrize(
    ("feature_type", "qualifiers", "expected"),
    [
        # Named in the standard library
        ("misc_feature", (("label", "f1 ori"),), FeatureClass.ORIGIN),
        ("misc_feature", (("label", "NeoR/KanR"),), FeatureClass.CODING),
        ("misc_feature", (("label", "oriR101"),), FeatureClass.ORIGIN),
        # Recognised by a word in the name
        ("misc_feature", (("label", "lac promoter"),), FeatureClass.REGULATORY),
        ("misc_feature", (("label", "AmpR promoter"),), FeatureClass.REGULATORY),
        ("misc_feature", (("label", "CMV enhancer"),), FeatureClass.REGULATORY),
        ("misc_feature", (("label", "pUC ori"),), FeatureClass.ORIGIN),
        ("misc_feature", (("label", "ColE1"),), FeatureClass.ORIGIN),
        ("misc_feature", (("label", "T7 terminator"),), FeatureClass.TERMINATOR),
        ("misc_feature", (("label", "bGH poly(A) signal"),), FeatureClass.TERMINATOR),
        ("misc_feature", (("label", "AmpR"),), FeatureClass.CODING),
        ("misc_feature", (("label", "6xHis"),), FeatureClass.CODING),
        ("misc_feature", (("label", "His-tag"),), FeatureClass.CODING),
        ("misc_feature", (("label", "EGFP"),), FeatureClass.CODING),
        ("misc_feature", (("label", "loxP"),), FeatureClass.REPEAT),
        ("misc_feature", (("label", "attB1"),), FeatureClass.REPEAT),
        ("misc_feature", (("label", "M13 fwd"),), FeatureClass.PRIMER),
        ("misc_feature", (("label", "gRNA scaffold"),), FeatureClass.RNA),
        ("misc_feature", (("note", "Lac-operon"),), FeatureClass.GENE),
        # The label wins over the note
        (
            "misc_feature",
            (("label", "lacZ alpha"), ("note", "under the lac promoter")),
            FeatureClass.CODING,
        ),
        # A name that says nothing stays grey
        ("misc_feature", (("label", "MCS"),), FeatureClass.OTHER),
        ("misc_feature", (("label", "orientation marker"),), FeatureClass.OTHER),
        ("misc_feature", (), FeatureClass.OTHER),
        # Unknown types are read by name too, but a difference stays a difference
        ("SnapGene_thing", (("label", "tac promoter"),), FeatureClass.REGULATORY),
        ("misc_difference", (("note", "promoter mutation"),), FeatureClass.OTHER),
        # The type decides where it says something
        ("CDS", (("label", "lac promoter"),), FeatureClass.CODING),
    ],
)
def test_class_of_reads_the_name_of_vague_features(
    feature_type: str, qualifiers: tuple[tuple[str, str], ...], expected: FeatureClass
) -> None:
    feature = Feature(
        feature_type,
        Location((Segment(0, 3),)),
        tuple(Qualifier(key, value) for key, value in qualifiers),
    )
    assert class_of(feature) is expected


def test_theme_follows_the_palette(qapp) -> None:
    light_palette = QPalette()
    light_palette.setColor(QPalette.ColorRole.Base, Qt.GlobalColor.white)
    dark_palette = QPalette()
    dark_palette.setColor(QPalette.ColorRole.Base, Qt.GlobalColor.black)
    light = Theme.from_palette(light_palette)
    dark = Theme.from_palette(dark_palette)

    assert (light.dark, dark.dark) == (False, True)
    assert light.ink.lightness() < 40 < 200 < dark.ink.lightness()
    # The Okabe-Ito hues pass on both backgrounds, so both themes share them.
    assert light.fill(FeatureClass.CODING) == dark.fill(FeatureClass.CODING)
    # every class has its own colour in both themes
    for theme in (light, dark, Theme.for_export()):
        assert len({theme.fill(cls).name() for cls in FeatureClass}) == len(FeatureClass)
    # A bright fill carries dark text, a deep one white; see Theme.text_on_fill.
    assert light.text_on_fill(FeatureClass.REPEAT).name() == "#0b0b0b"
    assert light.text_on_fill(FeatureClass.REGULATORY).name() == "#ffffff"
    assert dark.text_on_fill(FeatureClass.REPEAT).name() == "#0b0b0b"
    assert dark.text_on_fill(FeatureClass.RNA).name() == "#ffffff"
    assert not Theme.for_export().dark


# --------------------------------------------------------------------------- start-up


def test_application_starts_and_round_trips_a_file() -> None:
    """Runs the real entry point the way the packaged build is checked."""
    completed = subprocess.run(
        [sys.executable, "-m", "gui", "--smoke-test"],
        cwd=PROJECT_ROOT,
        capture_output=True,
        text=True,
        encoding="utf-8",
        timeout=120,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    assert "smoke test passed" in completed.stdout


def test_header_and_status_bar_show_gc_and_weight(loaded: MainWindow) -> None:
    # The construct has 26 A, 34 C, 32 G, 28 T (tests/reference/README.md): GC 66/120.
    locale = QLocale()
    assert f"GC {locale.toString(55.0, 'f', 1)} %" in loaded.header.details_label.text()
    # Weighed as a closed double-stranded circle: 74,153.172 Da (Biopython
    # molecular_weight(seq, double_stranded=True, circular=True), see test_composition).
    tooltip = loaded.header.details_label.toolTip()
    assert f"{locale.toString(74.2, 'f', 1)} kDa" in tooltip
    assert "closed circle" in tooltip and "free acid" in tooltip

    # ATGA: one G of four certain bases.
    loaded.selection.select_range(0, 4)
    fields = loaded.selection_fields.fields()
    assert f"GC {locale.toString(25.0, 'f', 1)} %" in fields
    assert fields[-1].endswith("Da (ds)")
    assert "5'-OH ends" in loaded.selection_fields.toolTip()


def test_a_primer_record_is_weighed_as_one_strand(window: MainWindow, tmp_path: Path) -> None:
    path = tmp_path / "primer.fasta"
    path.write_text(">M13fwd\nGTAAAACGACGGCCAGT\n", encoding="utf-8")
    assert window.open_path(path)
    assert window.record_kind().kind is RecordKind.PRIMER
    # M13(-20) with 5'-OH: 5,228.42 Da (Biopython 5'-P 5,308.40 less HPO3; test_composition).
    tooltip = window.header.details_label.toolTip()
    assert f"{QLocale().toString(5228.4, 'f', 1)} Da" in tooltip
    assert "single-stranded" in tooltip


def test_status_bar_names_selection_gc_and_messages(loaded: MainWindow) -> None:
    window = loaded
    window.selection.select_range(0, 30)
    fields = window.selection_fields.fields()
    assert fields[:3] == ["1..30", "30 bp", "10 aa"] and fields[3].startswith("GC "), fields
    button = window.messages_button
    assert button.isHidden()
    window._show_messages(("one", "two"), reveal=False)
    assert not button.isHidden() and button.text() == "2 messages"
    assert window.messages_dock.isHidden()
    button.click()
    assert not window.messages_dock.isHidden()
