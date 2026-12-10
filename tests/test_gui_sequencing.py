"""The sequencing alignment window: its geometry, its colours, and what it does with the
main window's selection.

The reads are simulated by ``tools/make_sample_files.py`` (fixture ``sample_tools``),
from plasmids made up here, with differences put in at known places.
"""

from __future__ import annotations

import itertools
import math
import random
from dataclasses import replace
from pathlib import Path

import pytest
from PySide6.QtCore import QEvent, QLocale, QMimeData, QPointF, Qt, QUrl
from PySide6.QtGui import QColor, QDropEvent, QMouseEvent, QPointingDevice

from core.align import DifferenceKind, ReadAlignment, align_read
from core.io import FileFormat, write_file
from core.model import (
    Feature,
    JoinOperator,
    Location,
    Qualifier,
    Segment,
    SequenceRecord,
    Strand,
    Topology,
    Trace,
    reverse_complement,
)
from gui.alignment_layout import AlignmentLayout, Metrics, tick_numbers, tick_step
from gui.feature_style import Theme
from gui.main_window import MainWindow
from gui.sequencing import SequencingReads
from gui.sequencing_dialogs import ReadChoiceDialog
from gui.tokens import DARK, LIGHT
from gui.trace_style import curve_colour

METRICS = Metrics(base_width=10.0, line_height=14.0)


def _random(seed: int, length: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def _alignment(reference: str, columns: list[tuple[int, int]], read: str) -> ReadAlignment:
    """An alignment written out by hand: (reference position, read position) per column."""
    return ReadAlignment(
        Trace("r", read),
        len(reference),
        False,
        reference_columns=tuple(position for position, _ in columns),
        read_columns=tuple(index for _, index in columns),
    )


# ---------------------------------------------------------------------- geometry


def test_insertions_add_columns_for_every_read() -> None:
    reference = "ACGTACGTAC"
    # Read 1 has two extra bases after position 3; read 2 one after position 3 and one
    # after position 6, and lacks position 8.
    first = _alignment(reference, [(2, 0), (3, 1), (-1, 2), (-1, 3), (4, 4), (5, 5)], "GTTTAC")
    second = _alignment(
        reference,
        [(3, 0), (-1, 1), (4, 2), (5, 3), (6, 4), (-1, 5), (7, 6), (8, -1), (9, 7)],
        "TGACGATC",
    )
    layout = AlignmentLayout(len(reference), False, [first, second], METRICS)
    assert layout.column_count == 10 + 2 + 1
    assert [layout.column_of(p) for p in range(10)] == [0, 1, 2, 3, 6, 7, 8, 10, 11, 12]
    assert layout.columns_of(0) == (2, 3, 4, 5, 6, 7)
    assert layout.columns_of(1) == (3, 4, 6, 7, 8, 9, 10, 11, 12)
    # Read 2 has one base where read 1 has two: the second inserted column is a gap.
    assert layout.gap_columns(1) == (5,)
    assert layout.gap_columns(0) == ()
    for column in range(layout.column_count):
        position, k = layout.position_at(column)
        if k < 0:
            assert layout.column_of(position) == column
        else:
            assert layout.insertion_column(position, k) == column
    assert list(layout.columns_between(0, 12)) == [
        (column, *layout.position_at(column)) for column in range(13)
    ]
    assert layout.position_at(5) == (3, 1)
    # A click on an inserted column selects the two bases around it.
    assert layout.location_at(5) == Location.simple(3, 5)
    assert layout.location_at(6) == Location.simple(4, 5)
    assert layout.kinds_of(1)[7] is None  # nothing is known about the read's differences


def test_curves_are_drawn_out_over_a_deletion() -> None:
    peaks = (5, 17, 29, 41)
    curve = tuple(range(50))
    trace = Trace("r", "ACGT", (40,) * 4, peaks, (curve, curve, curve, curve))
    alignment = ReadAlignment(
        trace,
        10,
        False,
        reference_columns=(0, 1, 2, 3, 4),
        read_columns=(0, 1, -1, 2, 3),
    )
    layout = AlignmentLayout(10, False, [alignment], METRICS)
    ((a, b, c, d),) = layout.anchors(0)
    assert [anchor.x for anchor in (a, b, c, d)] == [5.0, 15.0, 35.0, 45.0]
    # Between the two bases around the gap the curve spans two columns.
    points = layout.curve_points(b, c, curve)
    assert points[0] == (15.0, 17) and points[-1] == (35.0, 29)
    assert len(points) == 29 - 17 + 1
    assert layout.curve_maximum(0) == 41


def test_a_read_across_the_origin_has_two_runs_of_curves(sample_tools) -> None:
    template = _random(1, 3000)
    read = sample_tools.sanger_read(
        template, template[2500:2520], random.Random(2), name="o", well="A1"
    )
    count = len(read.calls)
    flat = (0,) * (10 * count)
    peaks = tuple(10 * i + 5 for i in range(count))
    trace = Trace("o", read.calls, tuple(read.qualities), peaks, (flat,) * 4)
    alignment = align_read(trace, template, circular=True)
    layout = AlignmentLayout(3000, True, [alignment], METRICS)
    first, last = layout.read_range(0)
    assert first > last  # the end of the read lies left of its start
    runs = layout.anchors(0)
    assert len(runs) == 2
    for run in runs:
        assert all(a.x < b.x and a.scan < b.scan for a, b in itertools.pairwise(run))
    assert runs[0][0].x > runs[1][-1].x
    # Without curves there is nothing to draw.
    plain = align_read(Trace("p", read.calls, tuple(read.qualities)), template, circular=True)
    assert AlignmentLayout(3000, True, [plain], METRICS).anchors(0) == ()


def test_rows_stack_under_the_reference() -> None:
    reference = "ACGTACGTAC"
    full = Trace("full", "AC", qualities=(30, 40), peaks=(2, 6), curves=((0,) * 9,) * 4)
    with_data = ReadAlignment(full, 10, False, reference_columns=(0, 1), read_columns=(0, 1))
    one = _alignment(reference, [(0, 0), (1, 1)], "AC")
    layout = AlignmentLayout(10, False, [with_data, one], METRICS)
    first, second = layout.rows(0), layout.rows(1)
    assert layout.reference_bottom <= first.top < first.bases < first.quality < first.trace
    assert first.trace < first.bottom <= second.top
    assert layout.read_at_y(1) == -1
    assert layout.read_at_y(first.bases) == 0
    assert layout.read_at_y(first.trace) == 0
    assert layout.read_at_y(second.bases) == 1
    assert layout.read_at_y(layout.height + 50) is None
    assert layout.height > second.bottom


def test_a_read_without_qualities_and_curves_is_one_line() -> None:
    """Reads from FASTA have no qualities and no curves, so they stack closely."""
    reference = "ACGTACGTAC"
    one = _alignment(reference, [(0, 0), (1, 1)], "AC")
    layout = AlignmentLayout(10, False, [one, one, one], METRICS)
    rows = layout.rows(0)
    assert rows.quality == rows.trace
    assert rows.bottom - rows.top == pytest.approx(METRICS.read_gap + METRICS.line_height * 1.4)
    assert layout.rows(1).top == rows.bottom


def _feature(kind: str, location: Location, label: str = "") -> Feature:
    qualifiers = (Qualifier("label", label),) if label else ()
    return Feature(kind, location, qualifiers)


def test_features_lie_on_lanes_under_the_reference() -> None:
    features = [
        _feature("CDS", Location.simple(10, 60), "long"),
        _feature("promoter", Location.simple(40, 50)),
        _feature("misc_feature", Location.simple(70, 80)),
        _feature("terminator", Location.simple(85, 95, Strand.REVERSE)),
        # Across the origin of the ring: two bars on one lane.
        _feature(
            "rep_origin",
            Location(
                (Segment(95, 100, Strand.FORWARD), Segment(0, 5, Strand.FORWARD)),
                JoinOperator.JOIN,
            ),
        ),
    ]
    layout = AlignmentLayout(100, True, [], METRICS, features)
    bars = {bar.feature.type: bar for bar in layout.feature_bars}
    assert bars["CDS"].lane == 0 and bars["promoter"].lane == 1
    assert bars["misc_feature"].lane == 0
    assert bars["CDS"].arrow == 1 and bars["terminator"].arrow == -1
    assert bars["misc_feature"].arrow == 0  # says nothing about a direction
    assert bars["rep_origin"].spans == ((0, 5), (95, 100))
    assert bars["rep_origin"].lane != bars["terminator"].lane
    assert layout.feature_lanes == 2
    assert layout.reference_bottom < layout.features_top < layout.header_bottom
    y = layout.features_top + METRICS.feature_height * 1.5
    assert layout.feature_at(45, y) is bars["promoter"]
    assert layout.feature_at(20, y) is None
    assert layout.read_at_y(y) == -1
    # Without features the reads begin right under the reference.
    assert AlignmentLayout(100, True, [], METRICS).header_bottom == layout.reference_bottom


def test_reads_that_do_not_overlap_share_a_lane_of_the_overview() -> None:
    reference = _random(5, 100)
    tiles = [
        _alignment(reference, [(p, i) for i, p in enumerate(range(start, start + 20))], "A" * 20)
        for start in (0, 30, 60, 10)
    ]
    layout = AlignmentLayout(100, False, tiles, METRICS)
    assert layout.overview_lanes() == [0, 0, 0, 1]


def _tiles(reference: str, spans: list[tuple[int, int]], circular: bool = False):
    tiles = []
    for start, end in spans:
        positions = [p % len(reference) for p in range(start, end)]
        tiles.append(
            _alignment(
                reference, list(zip(positions, range(len(positions)), strict=True)), "A" * 99
            )
        )
    if circular:
        tiles = [
            ReadAlignment(
                t.read,
                t.reference_length,
                True,
                reference_columns=t.reference_columns,
                read_columns=t.read_columns,
            )
            for t in tiles
        ]
    return tiles


def test_more_overlapping_reads_than_lanes_are_marked_as_a_pile() -> None:
    reference = _random(6, 100)
    # Ten reads over 20..60, then two shorter ones inside: seven reads have a lane of their
    # own, the last lane (the eighth) takes the other three and the two short ones.
    tiles = _tiles(reference, [(20, 60)] * 10 + [(30, 40), (35, 50)])
    layout = AlignmentLayout(100, False, tiles, METRICS)
    lanes = layout.overview_lanes()
    assert max(lanes) == 7 and lanes.count(7) == 5
    stacks = layout.overview_stacks()
    # Three reads over 20..60 on the last lane; 30..40 and 35..50 lie on them as well.
    assert stacks == [(20, 30, 3), (30, 35, 4), (35, 40, 5), (40, 50, 4), (50, 60, 3)]


def test_no_pile_while_every_read_has_its_lane_or_the_last_lane_holds_one() -> None:
    reference = _random(6, 100)
    eight = AlignmentLayout(100, False, _tiles(reference, [(20, 60)] * 8), METRICS)
    assert max(eight.overview_lanes()) == 7 and eight.overview_stacks() == []
    seven = AlignmentLayout(100, False, _tiles(reference, [(20, 60)] * 7), METRICS)
    assert seven.overview_stacks() == []
    assert AlignmentLayout(100, False, [], METRICS).overview_stacks() == []
    # Nine reads, but the last lane's two do not overlap: nothing lies on top of anything.
    spread = _tiles(reference, [(0, 100)] * 7 + [(10, 20), (60, 70)])
    layout = AlignmentLayout(100, False, spread, METRICS)
    assert layout.overview_lanes()[-2:] == [7, 7]
    assert layout.overview_stacks() == []


def test_a_pile_across_the_origin_of_a_ring_has_two_stretches() -> None:
    reference = _random(6, 100)
    tiles = _tiles(reference, [(0, 100)] * 7 + [(90, 110), (95, 115)], circular=True)
    layout = AlignmentLayout(100, True, tiles, METRICS)
    assert layout.overview_stacks() == [(0, 10, 2), (95, 100, 2)]


@pytest.mark.parametrize(
    ("length", "slots", "step"),
    [(4000, 8, 500), (4000, 20, 200), (100, 10, 10), (7, 20, 1), (200_000, 6, 50_000)],
)
def test_ticks_of_the_overview_are_round(length: int, slots: int, step: int) -> None:
    assert tick_step(length, slots) == step
    assert length / step <= slots


@pytest.mark.parametrize(
    ("length", "step", "numbers"),
    [(5, 1, [1, 2, 3, 4, 5]), (25, 10, [1, 10, 20]), (20, 10, [1, 10, 20]), (0, 1, [])],
)
def test_each_tick_of_the_overview_is_numbered_once(length: int, step: int, numbers) -> None:
    assert tick_numbers(length, step) == numbers


# ---------------------------------------------------------------------- colours

# Machado, Oliveira and Fernandes (2009), severity 1.0, on linear RGB.
_SIMULATIONS = {
    "normal": ((1, 0, 0), (0, 1, 0), (0, 0, 1)),
    "protanopia": (
        (0.152286, 1.052583, -0.204868),
        (0.114503, 0.786281, 0.099216),
        (-0.003882, -0.048116, 1.051998),
    ),
    "deuteranopia": (
        (0.367322, 0.860646, -0.227968),
        (0.280085, 0.672501, 0.047413),
        (-0.011820, 0.042940, 0.968881),
    ),
    "tritanopia": (
        (1.255528, -0.076749, -0.178779),
        (-0.078411, 0.930809, 0.147602),
        (0.004733, 0.691367, 0.303900),
    ),
}


def _lab(colour: QColor, matrix) -> tuple[float, float, float]:
    def linear(value: float) -> float:
        return value / 12.92 if value <= 0.04045 else ((value + 0.055) / 1.055) ** 2.4

    rgb = [linear(colour.redF()), linear(colour.greenF()), linear(colour.blueF())]
    r, g, b = (max(0.0, min(1.0, sum(row[k] * rgb[k] for k in range(3)))) for row in matrix)
    x = (0.4124 * r + 0.3576 * g + 0.1805 * b) / 0.95047
    y = 0.2126 * r + 0.7152 * g + 0.0722 * b
    z = (0.0193 * r + 0.1192 * g + 0.9505 * b) / 1.08883

    def f(t: float) -> float:
        return t ** (1 / 3) if t > 0.008856 else 7.787 * t + 16 / 116

    return 116 * f(y) - 16, 500 * (f(x) - f(y)), 200 * (f(y) - f(z))


@pytest.mark.parametrize("dark", [False, True])
def test_curve_colours_stay_apart_for_colour_blind_eyes(qapp, dark: bool) -> None:
    surface = QColor(DARK.panel if dark else LIGHT.panel)
    theme = Theme._make(dark, surface, QColor("#2a78d6"))
    colours = [curve_colour(theme, base) for base in "ACGT"]
    for name, matrix in _SIMULATIONS.items():
        labs = [_lab(colour, matrix) for colour in colours]
        closest = min(math.dist(a, b) for a, b in itertools.combinations(labs, 2))
        background = min(math.dist(lab, _lab(surface, matrix)) for lab in labs)
        assert closest >= 30, (name, closest)
        assert background >= 35, (name, background)


# ---------------------------------------------------------------------- window


@pytest.fixture
def plasmid(tmp_path) -> tuple[Path, str]:
    sequence = _random(11, 4000)
    path = tmp_path / "pTest.gb"
    write_file([SequenceRecord("pTest", sequence, Topology.CIRCULAR)], path, FileFormat.GENBANK)
    return path, sequence


def _ab1(sample_tools, tmp_path: Path, template: str, primer: str, name: str, **options) -> Path:
    read = sample_tools.sanger_read(
        template, primer, random.Random(name), name=name, well="A1", **options
    )
    path = tmp_path / f"{name}.ab1"
    path.write_bytes(sample_tools.ab1(read, random.Random(1), lane=1, run_time=(9, 30)))
    return path


@pytest.fixture
def reads(sample_tools, tmp_path, plasmid) -> tuple[list[Path], int]:
    """A forward read with a substitution, a reverse read, a failed read, a text read."""
    _, sequence = plasmid
    position = next(
        p for p in range(1200, 1300) if sequence[p - 1] != sequence[p] != sequence[p + 1]
    )
    other = {"A": "C", "C": "A", "G": "T", "T": "G"}[sequence[position]]
    clone = sequence[:position] + other + sequence[position + 1 :]
    paths = [
        _ab1(sample_tools, tmp_path, clone, clone[800:820], "clone_F"),
        _ab1(sample_tools, tmp_path, sequence, reverse_complement(sequence[1900:1920]), "ok_R"),
        _ab1(
            sample_tools, tmp_path, sequence, sequence[800:820], "failed", length=160, failed=True
        ),
    ]
    text = tmp_path / "plain_read.seq"
    text.write_text(sequence[2000:2600] + "\n", encoding="utf-8")
    paths.append(text)
    return paths, position


def test_the_window_aligns_reads_and_lists_their_differences(
    window: MainWindow, qapp, plasmid, reads
) -> None:
    path, _ = plasmid
    paths, position = reads
    window.load_file(path)
    alignment_window = window.show_sequencing_alignment()
    qapp.processEvents()
    messages = alignment_window.add_read_files(paths)
    assert any("plain_read.seq" in message for message in messages)
    texts = [alignment_window.read_list.item(i).text() for i in range(4)]
    assert texts[0].startswith("clone_F: ") and "(reverse)" not in texts[0]
    assert "(reverse)" in texts[1]
    assert texts[2] == "failed: not placed"
    # Positions are written as the user's locale writes numbers, like the window itself.
    covered = f"{QLocale().toString(2001)}-{QLocale().toString(2600)}"
    assert texts[3].startswith(f"plain_read: {covered}")
    assert texts[3].endswith("0 differences")
    assert alignment_window.notes_label.text()

    alignment_window.read_list.setCurrentRow(0)
    confident = [d for d in alignment_window.shown_differences() if not d.is_low_quality]
    assert [(d.kind, d.reference_start) for d in confident] == [
        (DifferenceKind.SUBSTITUTION, position)
    ]
    # Going from difference to difference selects each, in the file's tab too.
    row = alignment_window.shown_differences().index(confident[0])
    alignment_window.difference_table.setCurrentCell(row, 0)
    assert alignment_window.selection.location == Location.simple(position, position + 1)
    window.show_source(alignment_window)
    assert window.selection.location == Location.simple(position, position + 1)
    window.show_task(alignment_window)
    alignment_window.next_difference()
    shown = alignment_window.shown_differences()
    assert alignment_window.current_difference() == shown[(row + 1) % len(shown)]


def test_a_click_in_the_alignment_selects_in_the_main_window(
    window: MainWindow, qapp, plasmid, reads
) -> None:
    path, _ = plasmid
    paths, position = reads
    window.load_file(path)
    alignment_window = window.show_sequencing_alignment()
    alignment_window.add_read_files(paths[:1])
    qapp.processEvents()
    view = alignment_window.view
    layout = view.layout_
    column = layout.column_of(position)
    view.scroll_to_column(column)
    qapp.processEvents()
    x = view.gutter + layout.x(column) + 3 - view.horizontalScrollBar().value()
    rows = layout.rows(0)
    y = rows.bases + 3 - view.verticalScrollBar().value()
    assert view.hit(QPointF(x, y)) == (0, column)
    view.column_clicked.emit(*view.hit(QPointF(x, y)))
    assert alignment_window.selection.location == Location.simple(position, position + 1)
    current = alignment_window.current_difference()
    assert current is not None and current.reference_start == position
    # The reference row selects too.
    assert view.hit(QPointF(x, layout.reference_top + 2)) == (-1, column)
    # And a selection made in the file's tab shows in the alignment.
    window.show_source(alignment_window)
    window.selection.select_range(10, 20)
    window.show_task(alignment_window)
    assert view._selection == Location.simple(10, 20)


def test_reads_stay_with_their_tab_and_can_be_removed(
    window: MainWindow, qapp, plasmid, reads, tmp_path
) -> None:
    path, _ = plasmid
    paths, _ = reads
    window.load_file(path)
    first = window.show_sequencing_alignment()
    first.add_read_files(paths[:2])
    assert all(a.is_placed for a in first.alignments)
    other = tmp_path / "other.gb"
    write_file(
        [SequenceRecord("other", _random(99, 3000), Topology.CIRCULAR)], other, FileFormat.GENBANK
    )
    window.load_file(other)
    alignment_window = window.show_sequencing_alignment()
    qapp.processEvents()
    # another plasmid starts without reads; those of the session can be added by hand
    assert alignment_window.alignments == ()
    assert alignment_window.title().endswith("other")
    assert [t.name for t in window.read_session.reads] == ["clone_F", "ok_R"]
    alignment_window.show_session_reads()
    assert alignment_window.add_session_button.isVisibleTo(alignment_window)
    alignment_window.session_list.item(1).setSelected(True)
    alignment_window.add_session_reads()
    assert [t.name for t in alignment_window.reads.reads] == ["ok_R"]
    assert not alignment_window.alignments[0].is_placed
    assert alignment_window.read_tabs.currentWidget() is alignment_window.read_list
    # a read already in the alignment cannot be added twice
    alignment_window.session_list.item(1).setSelected(True)
    assert alignment_window.chosen_session_reads() == []

    window.show_task(first)
    assert [t.name for t in first.reads.reads] == ["clone_F", "ok_R"]
    first.read_list.setCurrentRow(0)
    first.remove_read()
    assert [t.name for t in first.reads.reads] == ["ok_R"]
    assert len(window.read_session.reads) == 2  # still in the session


def test_reads_are_not_aligned_while_the_tab_is_hidden(
    window: MainWindow, qapp, plasmid, reads
) -> None:
    path, _ = plasmid
    paths, _ = reads
    window.load_file(path)
    tab = window.show_sequencing_alignment()
    window.show_source(tab)
    tab.reads.add_files(paths[:1])
    qapp.processEvents()
    assert tab.reads._alignments is None
    window.show_task(tab)
    assert tab.alignments[0].is_placed


def test_the_tab_follows_its_file_and_stays_when_it_closes(
    window: MainWindow, qapp, plasmid, reads
) -> None:
    path, _ = plasmid
    paths, position = reads
    window.load_file(path)
    tab = window.show_sequencing_alignment()
    tab.add_read_files(paths[:1])

    def confident() -> list:
        return [d for d in tab.alignments[0].differences if not d.is_low_quality]

    [substitution] = confident()
    # Editing the record to what the read says lays the read on the new record.
    file = tab.source
    window.show_source(tab)
    record = window.current_record
    bases = record.sequence
    edited = replace(
        record, sequence=bases[:position] + substitution.read_bases + bases[position + 1 :]
    )
    file.document.change(0, edited, "Edit")
    window.show_task(tab)
    assert tab.reads.reference is edited
    assert confident() == []

    window.may_discard_changes = lambda: True
    assert window.close_file(file)
    assert tab in window.task_tabs
    assert tab.notice.isVisibleTo(tab)
    assert tab.alignments[0].is_placed


def test_the_tab_keeps_the_record_it_was_opened_on(
    window: MainWindow, plasmid, reads, tmp_path
) -> None:
    _, sequence = plasmid
    paths, _ = reads
    both = tmp_path / "two.gb"
    records = [
        SequenceRecord("other", _random(99, 3000), Topology.CIRCULAR),
        SequenceRecord("pTest", sequence, Topology.CIRCULAR),
    ]
    write_file(records, both, FileFormat.GENBANK)
    window.load_file(both)
    window.header.record_combo.setCurrentIndex(1)
    tab = window.show_sequencing_alignment()
    tab.add_read_files(paths[:1])
    assert tab.reads.reference.name == "pTest"

    # Looking at the other record in the file's tab changes nothing here.
    window.show_source(tab)
    window.header.record_combo.setCurrentIndex(0)
    window.show_task(tab)
    assert tab.reads.reference.name == "pTest"
    assert tab.alignments[0].is_placed
    # A selection on pTest is not put on the other record.
    tab.next_difference()
    assert tab.selection.location is not None
    window.show_source(tab)
    assert window.current_record.name == "other"
    assert window.selection.location is None


def test_a_file_without_reads_says_why(window: MainWindow, plasmid, tmp_path) -> None:
    path, _ = plasmid
    window.load_file(path)
    tab = window.show_sequencing_alignment()
    broken = tmp_path / "broken.ab1"
    broken.write_bytes(b"not a chromatogram")
    messages = tab.add_read_files([broken])
    assert messages and tab.reads.reads == ()
    assert tab.notes_label.text() == "\n".join(messages)
    assert tab.notes_label.isVisibleTo(tab)


def test_reads_can_be_dropped_on_the_window(window: MainWindow, qapp, plasmid, reads) -> None:
    path, _ = plasmid
    paths, _ = reads
    window.load_file(path)
    alignment_window = window.show_sequencing_alignment()
    mime = QMimeData()
    mime.setUrls([QUrl.fromLocalFile(str(p)) for p in paths[:2]])
    event = QDropEvent(
        QPointF(20, 20),
        Qt.DropAction.CopyAction,
        mime,
        Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.NoModifier,
    )
    alignment_window.dropEvent(event)
    assert alignment_window.read_list.count() == 2


@pytest.mark.parametrize("suffix", [".png", ".svg", ".pdf"])
def test_the_alignment_exports(window: MainWindow, qapp, plasmid, reads, tmp_path, suffix) -> None:
    path, _ = plasmid
    paths, _ = reads
    window.load_file(path)
    alignment_window = window.show_sequencing_alignment()
    alignment_window.add_read_files(paths[:2])
    qapp.processEvents()
    target = tmp_path / f"alignment{suffix}"
    alignment_window.view.export(target)
    assert target.stat().st_size > 1000
    with pytest.raises(ValueError):
        alignment_window.view.export(tmp_path / "alignment.bmp")


def test_the_window_paints_light_and_dark(window: MainWindow, qapp, plasmid, reads) -> None:
    path, _ = plasmid
    paths, _ = reads
    window.load_file(path)
    alignment_window = window.show_sequencing_alignment()
    alignment_window.add_read_files(paths)
    qapp.processEvents()
    assert not alignment_window.view.viewport().grab().isNull()
    alignment_window.next_difference()
    assert not alignment_window.grab().isNull()


def test_the_action_is_in_the_alignment_menu(window: MainWindow) -> None:
    menus = {action.text(): action.menu() for action in window.menuBar().actions()}
    assert window.sequencing_action in menus["&Alignment"].actions()


def test_reads_state_without_a_record() -> None:
    state = SequencingReads()
    state.add_traces([Trace("r", "ACGT" * 10)])
    assert state.alignments == ()


# ---------------------------------------------------------------------- reads from FASTA


@pytest.fixture
def plate(tmp_path, plasmid) -> Path:
    """A FASTA file with four reads of the plasmid, as a sequencing service sends them."""
    _, sequence = plasmid
    path = tmp_path / "plate.fasta"
    path.write_text(
        "".join(
            f">well_{i}\n{sequence[start : start + 600]}\n"
            for i, start in enumerate((100, 900, 1700, 2500))
        ),
        encoding="utf-8",
    )
    return path


def test_the_window_asks_which_reads_of_a_file_to_add(
    window: MainWindow, qapp, plasmid, plate
) -> None:
    window.load_file(plasmid[0])
    alignment_window = window.show_sequencing_alignment()
    asked = []

    def choose(path, traces):
        asked.append((path.name, [trace.name for trace in traces]))
        return traces[1:3]

    alignment_window.choose_reads = choose
    alignment_window.add_read_files([plate])
    assert asked == [("plate.fasta", ["well_0", "well_1", "well_2", "well_3"])]
    assert [read.name for read in alignment_window.reads.reads] == ["well_1", "well_2"]
    # Cancelling adds nothing.
    alignment_window.choose_reads = lambda path, traces: ()
    alignment_window.add_read_files([plate])
    assert len(alignment_window.reads.reads) == 2
    # Reads from FASTA get one line each.
    layout = alignment_window.view.layout_
    rows = layout.rows(0)
    assert rows.quality == rows.trace
    assert not alignment_window.legend.isVisibleTo(alignment_window)


def test_the_read_choice_dialog(qapp) -> None:
    traces = [Trace(f"clone_{i}", "ACGT") for i in range(12)]
    dialog = ReadChoiceDialog("plate.fasta", traces)
    assert dialog.chosen() == tuple(traces)
    assert dialog.filter_edit.isVisibleTo(dialog)
    dialog.filter_edit.setText("clone_1")  # clone_1, clone_10, clone_11
    dialog._check_shown(Qt.CheckState.Unchecked)
    assert [trace.name for trace in dialog.chosen()] == [f"clone_{i}" for i in (0, *range(2, 10))]
    dialog.filter_edit.clear()
    dialog._check_shown(Qt.CheckState.Unchecked)
    ok = dialog.next_button
    assert dialog.chosen() == () and not ok.isEnabled()
    dialog.list.item(3).setCheckState(Qt.CheckState.Checked)
    assert dialog.chosen() == (traces[3],) and ok.isEnabled()
    assert ok.text() == "Add 1 Read"


# ---------------------------------------------------------------------- names, features, overview


def test_names_features_and_the_overview_answer_clicks(
    window: MainWindow, qapp, tmp_path, plasmid, reads
) -> None:
    _, sequence = plasmid
    cds = Feature("CDS", Location.simple(1000, 1600), (Qualifier("label", "gene"),))
    path = tmp_path / "pFeature.gb"
    record = SequenceRecord(
        "pFeature",
        sequence,
        Topology.CIRCULAR,
        features=(Feature("source", Location.simple(0, len(sequence))), cds),
    )
    write_file([record], path, FileFormat.GENBANK)
    window.load_file(path)
    alignment_window = window.show_sequencing_alignment()
    alignment_window.add_read_files(reads[0][:2])
    qapp.processEvents()
    view = alignment_window.view
    layout = view.layout_
    # source is left out; the CDS lies under the reference.
    assert [bar.feature.type for bar in layout.feature_bars] == ["CDS"]

    # A click on a name chooses that read.
    rows = layout.rows(1)
    point = QPointF(10, rows.bases + 3 - view.verticalScrollBar().value())
    assert view.read_in_gutter(point) == 1
    view.read_clicked.emit(view.read_in_gutter(point))
    assert alignment_window.current_read() == 1
    assert view.current_read == 1

    # A click on the feature selects it in the main window.
    column = layout.column_of(1200)
    view.center_on_column(column)
    qapp.processEvents()
    x = view.gutter + layout.x(column) + 2 - view.horizontalScrollBar().value()
    bar_point = QPointF(x, layout.features_top + METRICS.feature_height / 2)
    assert view.feature_at(bar_point).feature == cds
    view.feature_clicked.emit(view.record_feature(view.feature_at(bar_point)))
    assert alignment_window.selection.feature_index == 1
    assert alignment_window.selection.location == cds.location

    # The overview moves the alignment.
    overview = alignment_window.overview
    overview.resize(800, overview.height())
    target = layout.column_of(3000)
    overview.view.center_on_column(overview.column_at(overview.x_of(target)))
    first, last = view.visible_columns()
    assert first <= target <= last
    # A click lands on the column drawn under it, the last one included.
    count = layout.column_count
    for column in (0, 1, count // 2, count - 2, count - 1):
        middle = (overview.x_of(column) + overview.x_of(column + 1)) / 2
        assert overview.column_at(middle) == column
    assert overview.column_at(overview.width()) == count - 1
    assert overview.column_at(-5) == 0
    assert overview.height() > 0


def test_a_fastq_read_shows_quality_bars_but_no_curves(
    window: MainWindow, qapp, plasmid, tmp_path
) -> None:
    path, sequence = plasmid
    window.load_file(path)
    bases = sequence[500:700]
    qualities = "".join(chr(33 + (3 if i < 20 or i > 180 else 38)) for i in range(len(bases)))
    fastq = tmp_path / "clone_F.fastq"
    fastq.write_text(f"@clone_F\n{bases}\n+\n{qualities}\n", encoding="utf-8")
    alignment_window = window.show_sequencing_alignment()
    alignment_window.add_read_files([fastq])
    qapp.processEvents()
    assert alignment_window.alignments[0].is_placed
    rows = alignment_window.view.layout_.rows(0)
    assert rows.quality < rows.trace  # quality bars have a row
    assert rows.bottom - rows.trace < METRICS.read_gap  # curves have none


def test_the_overview_says_where_reads_pile_up(window: MainWindow, qapp, plasmid) -> None:
    path, sequence = plasmid
    window.load_file(path)
    alignment_window = window.show_sequencing_alignment()
    bases = sequence[500:800]
    alignment_window.reads.add_traces(Trace(f"r{i}", bases) for i in range(11))
    qapp.processEvents()
    overview = alignment_window.overview
    overview.resize(800, overview.height())
    layout = alignment_window.view.layout_
    stacks = layout.overview_stacks()
    assert len(stacks) == 1 and stacks[0][2] == 4  # eleven reads, seven lanes of their own
    first, end, _ = stacks[0]
    middle = (overview.x_of(first) + overview.x_of(end)) / 2
    last_lane = overview._reads_top() + 7 * 7.0 + 2
    assert overview.stack_at(middle, last_lane) == 4
    assert overview.stack_at(middle, overview._reads_top() + 2) == 0  # the first lane
    assert overview.stack_at(overview.x_of(end) + 20, last_lane) == 0
    overview.mouseMoveEvent(
        QMouseEvent(
            QEvent.Type.MouseMove,
            QPointF(middle, last_lane),
            QPointF(middle, last_lane),
            Qt.MouseButton.NoButton,
            Qt.MouseButton.NoButton,
            Qt.KeyboardModifier.NoModifier,
            QPointingDevice.primaryPointingDevice(),
        )
    )
    assert "4 reads" in overview.toolTip()


def test_a_pile_does_not_hide_the_differences_of_its_reads(
    window: MainWindow, qapp, plasmid
) -> None:
    # Eleven reads with the same substitution: four of them pile up on the last lane, and
    # their difference must still be drawn on top of the pile.
    from gui.trace_style import difference_colour

    path, sequence = plasmid
    window.load_file(path)
    alignment_window = window.show_sequencing_alignment()
    bases = sequence[500:800]
    swapped = "A" if bases[150] != "A" else "C"
    mutated = bases[:150] + swapped + bases[151:]
    alignment_window.reads.add_traces(Trace(f"r{i}", mutated) for i in range(11))
    qapp.processEvents()
    overview = alignment_window.overview
    overview.resize(800, overview.height())
    qapp.processEvents()
    layout = alignment_window.view.layout_
    lanes = layout.overview_lanes()
    piled = [index for index, lane in enumerate(lanes) if lane == 7]
    assert len(piled) == 4 and layout.overview_stacks()
    (column,) = layout.difference_columns(piled[0])
    image = overview.grab().toImage()
    x = round(overview.x_of(column + 0.5) - 0.5)
    y = round(overview._reads_top() + 7 * 7.0 + 2.5)
    expected = difference_colour(Theme.from_palette(overview.palette()))
    assert image.pixelColor(x, y).name() == expected.name()
