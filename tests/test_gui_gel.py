"""The virtual gel: its geometry, the widget, the digest tab and what the main window
does with it.

The geometry is tested, not the physics: how far a band runs is an approximation (see
gui/gel_layout.py). Fragment sizes of the reference construct are worked out by hand
(tests/test_digest.py): EcoRI and HindIII cut the 120 bp circle into 69 and 51 bp.
"""

from __future__ import annotations

import re
from itertools import pairwise
from pathlib import Path

import pytest
from PySide6.QtCore import QCoreApplication, QEvent, QLocale, QPointF, Qt
from PySide6.QtGui import QMouseEvent
from PySide6.QtPrintSupport import QPrinter
from PySide6.QtWidgets import QDialog, QFileDialog, QWidget

from core.analysis import (
    Enzyme,
    Ladder,
    LadderDefaults,
    LadderError,
    RecordKind,
    digest,
    rebase_enzymes,
    standard_ladders,
    standard_lanes,
)
from core.analysis.ladder import LADDER_AUTOMATIC, LADDER_NONE, ladder_key
from core.io import write_file
from core.model import SequenceRecord, Topology
from gui import main_window as main_window_module
from gui.commands import SEPARATOR as S
from gui.digest_dialogs import LaneDialog
from gui.fragment_table import FragmentTableModel
from gui.gel_layout import (
    MAX_AGAROSE,
    MAX_LANE_WIDTH,
    MIN_AGAROSE,
    REFERENCE_MINUTES,
    RUN_OFF,
    BandSpec,
    GelLayout,
    GelRun,
    LaneSpec,
    Metrics,
    migration,
    scale_limits,
)
from gui.gel_view import GelLane, GelWidget, export_gel
from gui.ladder_dialogs import LadderEditor, LaddersDialog
from gui.ladders import Ladders
from gui.main_window import MainWindow
from gui.settings import DEFAULT_LADDERS, ladder_defaults, save_ladder_defaults, settings
from gui.settings_dialog import SettingsDialog
from gui.tabs.digest import DigestTab

METRICS = Metrics(label_width=40.0, label_height=12.0, header_height=18.0)
SMALL, LARGE = "NEB 100 bp DNA Ladder", "NEB 1 kb DNA Ladder"


def _enzymes(*names: str) -> list[Enzyme]:
    return [rebase_enzymes().get(name) for name in names]  # type: ignore[misc]


def _number(value: int) -> str:
    return QLocale().toString(value)


def _lane(*sizes: int, side: int = 0, ladder: bool = False) -> LaneSpec:
    return LaneSpec(tuple(BandSpec(size) for size in sizes), side, ladder)


@pytest.fixture
def holder(qapp):
    widget = QWidget()
    yield widget
    widget.deleteLater()
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)


@pytest.fixture
def digesting(loaded: MainWindow, tmp_path: Path) -> DigestTab:
    """A digest tab on the reference construct with the usual lanes for EcoRI and HindIII."""
    loaded.ladders.set_path(tmp_path / "Ladders.json")
    tab = loaded.open_task("digest", loaded.open_files.current)
    tab.set_lanes(standard_lanes(_enzymes("EcoRI", "HindIII")))
    return tab


def _click(widget: QWidget, point: QPointF, *kinds: QEvent.Type) -> None:
    for kind in kinds or (QEvent.Type.MouseButtonPress, QEvent.Type.MouseButtonRelease):
        event = QMouseEvent(
            kind,
            point,
            widget.mapToGlobal(point),
            Qt.MouseButton.LeftButton,
            Qt.MouseButton.LeftButton,
            Qt.KeyboardModifier.NoModifier,
        )
        QCoreApplication.sendEvent(widget, event)


# ---------------------------------------------------------------------- geometry


def test_migration_is_linear_in_the_logarithm() -> None:
    top, bottom = 20_000.0, 100.0
    # Halving the length adds the same distance everywhere.
    steps = [
        migration(size // 2, top, bottom) - migration(size, top, bottom)
        for size in (16_000, 4_000, 1_000, 400)
    ]
    assert all(step == pytest.approx(steps[0]) for step in steps)
    assert migration(20_000, top, bottom) == 0.0
    assert migration(100, top, bottom) == 1.0
    # Beyond the scale a fragment stays at its end.
    assert migration(50_000, top, bottom) == 0.0
    assert migration(10, top, bottom) == 1.0


def test_the_scale_is_fitted_to_the_fragments() -> None:
    top, bottom = scale_limits([10_000, 500])
    assert top > 10_000 and bottom < 500
    # One band alone does not sit on an empty scale: at least one decade.
    top, bottom = scale_limits([3_000])
    assert top / bottom >= 10
    assert bottom < 3_000 < top
    assert scale_limits([])[0] > scale_limits([])[1]


def test_the_scale_ends_below_the_ladder() -> None:
    # A fragment of 4 bp would stretch the scale; next to a ladder it does not count.
    ladder = [10_000, 500]
    assert scale_limits([*ladder, 3_000, 4], ladder) == scale_limits(ladder, ladder)
    # Down to a fifth of the smallest ladder band fragments are drawn and count.
    assert scale_limits([*ladder, 120], ladder)[1] < 120


def test_bands_lie_in_order_of_size_and_level_across_lanes() -> None:
    layout = GelLayout(
        [_lane(10_000, 3_000, 500, side=-1, ladder=True), _lane(3_000, 700), _lane(120)],
        600,
        400,
        METRICS,
    )
    ladder = layout.bands_of(0)
    assert [band.size for band in ladder] == [10_000, 3_000, 500]
    assert [band.y for band in ladder] == sorted(band.y for band in ladder)
    assert layout.bands_of(1)[0].y == pytest.approx(ladder[1].y)  # both 3,000 bp
    assert ladder[1].y < layout.bands_of(1)[1].y < layout.bands_of(2)[0].y
    for band in layout.bands:
        assert layout.run_top <= band.y <= layout.run_bottom
        assert layout.y_of(band.size) == band.y


def test_lanes_share_the_gel_without_touching() -> None:
    lanes = [_lane(1_000, side=-1, ladder=True), *[_lane(800)] * 4, _lane(500, side=1, ladder=True)]
    layout = GelLayout(lanes, 700, 400, METRICS)
    spans = [layout.lane_span(index) for index in range(len(lanes))]
    assert all(right - left == pytest.approx(layout.lane_width) for left, right in spans)
    assert layout.lane_width <= MAX_LANE_WIDTH
    assert all(spans[i][1] < spans[i + 1][0] for i in range(len(spans) - 1))
    assert layout.gel_left < spans[0][0] and spans[-1][1] < layout.gel_right
    # Room for the size labels on both sides, and the gel in the middle between them.
    room = METRICS.label_width + METRICS.label_gap
    assert layout.gel_left >= room and layout.gel_right <= 700 - room
    assert layout.gel_left - room == pytest.approx(700 - room - layout.gel_right)
    assert [layout.lane_at(layout.lane_centre(i)) for i in range(len(lanes))] == list(range(6))
    assert layout.lane_at(layout.gel_left + 1) is None

    # Many lanes on little room get narrow, but all of them stay.
    crowded = GelLayout([_lane(800)] * 30, 400, 400, METRICS)
    assert crowded.lane_width < MAX_LANE_WIDTH
    assert crowded.lane_at(crowded.lane_centre(29)) == 29


def test_size_labels_stand_next_to_their_lane_and_do_not_overlap() -> None:
    sizes = [10_002, 8_001, 6_001, 5_001, 4_001, 3_001, 2_000, 1_500, 1_000, 517, 500]
    layout = GelLayout(
        [_lane(*sizes, side=-1, ladder=True), _lane(900), _lane(*sizes, side=1, ladder=True)],
        600,
        300,
        METRICS,
    )
    for lane, side in ((0, -1), (2, 1)):
        labels = [label for label in layout.labels if label.lane == lane]
        assert [label.size for label in labels] == sizes
        assert all(label.side == side for label in labels)
        heights = [label.y for label in labels]
        assert all(b - a >= METRICS.label_height - 1e-6 for a, b in pairwise(heights))
        assert all(layout.gel_top <= y <= layout.gel_bottom for y in heights)
        left, right = layout.lane_span(lane)
        assert all((label.x < left) if side < 0 else (label.x > right) for label in labels)
        assert all(label.band_y == pytest.approx(layout.y_of(label.size)) for label in labels)
    assert not [label for label in layout.labels if label.lane == 1]


def test_labels_are_thinned_out_where_there_is_no_room() -> None:
    sizes = list(range(3_000, 100, -100))  # 29 bands
    layout = GelLayout([_lane(*sizes, side=-1, ladder=True)], 300, 160, METRICS)
    shown = [label.size for label in layout.labels]
    assert 2 < len(shown) < len(sizes)
    assert shown[0] == 3_000 and shown[-1] == 200  # the outermost stay
    assert len(layout.bands) == len(sizes)  # the bands themselves are all drawn
    # Fragments of the same length share one label.
    twins = GelLayout([_lane(160, 160, 147, side=-1, ladder=True)], 300, 300, METRICS)
    assert [label.size for label in twins.labels] == [160, 147]


def test_fragments_too_small_to_see_are_gathered() -> None:
    ladder = _lane(10_000, 500, side=-1, ladder=True)
    limit = 500 / RUN_OFF
    layout = GelLayout([ladder, _lane(3_000, 20, 120, 7, 99), _lane(2_000)], 500, 400, METRICS)
    assert layout.run_off == limit == 100
    assert [band.size for band in layout.bands_of(1)] == [3_000, 120]
    gathered = layout.gathered_of(1)
    assert gathered is not None and gathered.indices == (4, 1, 3)  # 99, 20 and 7 bp
    assert layout.gathered_of(2) is None
    # Their one band lies below every band that is drawn.
    assert gathered.y > max(band.y for band in layout.bands)
    assert layout.gathered_at(layout.lane_centre(1), gathered.y) is gathered
    assert layout.gathered_at(layout.lane_centre(2), gathered.y) is None
    assert layout.band_at(layout.lane_centre(1), gathered.y) is None

    # Without a ladder nothing is too small.
    plain = GelLayout([_lane(3_000, 20, 7)], 500, 400, METRICS)
    assert plain.run_off == 0 and not plain.gathered
    assert len(plain.bands) == 3


def test_agarose_decides_which_lengths_the_gel_separates() -> None:
    # The rows of the table of Sambrook, Fritsch & Maniatis (1989), in bp.
    for percent, smallest, largest in ((0.7, 800, 10_000), (1.2, 400, 6_000), (1.5, 200, 3_000)):
        assert GelRun(percent).separation() == pytest.approx((smallest, largest))
    assert GelRun(2.0).separation() == pytest.approx((100, 2_000))
    # In between, the ends move evenly on the logarithmic scale: 0.95 % is the middle of 0.7
    # and 1.2 %, so each end is the geometric mean of the two.
    smallest, largest = GelRun(0.95).separation()
    assert smallest == pytest.approx((800 * 400) ** 0.5)
    assert largest == pytest.approx((10_000 * 6_000) ** 0.5)
    # More agarose, smaller fragments.
    ends = [GelRun(percent).separation() for percent in (0.7, 1.0, 1.5, 2.0)]
    assert all(a[0] > b[0] and a[1] > b[1] for a, b in pairwise(ends))


def test_only_the_agarose_of_the_table_and_a_run_that_takes_time_are_a_gel() -> None:
    assert (MIN_AGAROSE, MAX_AGAROSE) == (0.7, 2.0)
    for percent in (0.5, 0.69, 2.01, 3.0):
        with pytest.raises(ValueError):
            GelRun(percent)
    for minutes in (0, -5):
        with pytest.raises(ValueError):
            GelRun(1.0, minutes)


def test_the_reference_run_brings_the_smallest_fragment_to_the_end() -> None:
    top, bottom = GelRun(1.2, REFERENCE_MINUTES).scale()
    assert (top, bottom) == pytest.approx((6_000, 400))
    layout = GelLayout([_lane(6_000, 1_000, 400)], 300, 300, METRICS, GelRun(1.2))
    assert layout.y_of(6_000) == pytest.approx(layout.run_top)
    assert layout.y_of(400) == pytest.approx(layout.run_bottom)
    assert layout.y_of(6_000) < layout.y_of(1_000) < layout.y_of(400)
    assert not layout.gathered


def _run_fraction(layout: GelLayout, size: int) -> float:
    """How far down the gel a fragment is, 0 at the top of the run and 1 at its end."""
    return (layout.y_of(size) - layout.run_top) / (layout.run_bottom - layout.run_top)


def test_a_longer_run_takes_fragments_further_and_some_off_the_gel() -> None:
    sizes = [1_500, 800, 300]
    short, standard, long = (
        GelLayout([_lane(*sizes)], 300, 300, METRICS, GelRun(1.5, minutes))
        for minutes in (30, REFERENCE_MINUTES, 120)
    )
    for size in (1_500, 800):
        assert _run_fraction(short, size) < _run_fraction(standard, size)
        assert _run_fraction(standard, size) < _run_fraction(long, size)
    assert [band.size for band in standard.bands] == sizes and not standard.gathered
    # Twice the time: the end of the gel is at the geometric mean of the range (200 and
    # 3,000 bp), and what is shorter ran off; it is gathered as fragments too small to see.
    assert long.run_off == pytest.approx((200 * 3_000) ** 0.5)
    assert [band.size for band in long.bands] == [1_500, 800]
    gathered = long.gathered_of(0)
    assert gathered is not None and gathered.indices == (2,)


def test_long_fragments_bunch_at_the_wells_of_a_dense_gel() -> None:
    lanes = [_lane(8_000, 5_000, 1_000)]
    dense = GelLayout(lanes, 300, 300, METRICS, GelRun(2.0))
    loose = GelLayout(lanes, 300, 300, METRICS, GelRun(0.7))
    # Above 2 kb nothing separates in 2 % agarose, in 0.7 % it does.
    assert dense.y_of(8_000) == dense.y_of(5_000) == pytest.approx(dense.run_top)
    assert loose.y_of(8_000) < loose.y_of(5_000) < loose.y_of(1_000)


def test_without_a_run_the_scale_follows_the_fragments() -> None:
    layout = GelLayout([_lane(10_000, 100)], 300, 300, METRICS)
    assert (layout.top_size, layout.bottom_size) == pytest.approx((12_500, 80))


def test_finding_bands() -> None:
    layout = GelLayout([_lane(3_000, 1_000), _lane(3_000, 2_990, 400)], 400, 400, METRICS)
    first = layout.bands_of(0)[0]
    x = layout.lane_centre(0)
    assert layout.band_at(x, first.y) == first
    assert layout.band_at(x, first.y + 2) == first
    assert layout.band_at(x, first.y + 40) is None
    assert layout.band_at(layout.gel_left, first.y) is None
    # 3,000 and 2,990 bp lie on top of each other and count as one band.
    close = layout.bands_of(1)
    assert [band.size for band in layout.bands_near(close[0])] == [3_000, 2_990]
    assert [band.size for band in layout.bands_near(close[2])] == [400]


def test_heavier_bands_are_stronger() -> None:
    layout = GelLayout(
        [LaneSpec((BandSpec(3_000, 1.0), BandSpec(1_000, 0.25), BandSpec(500, 0.0)))],
        300,
        300,
        METRICS,
    )
    strong, weak, faintest = layout.bands
    assert strong.opacity > weak.opacity > faintest.opacity > 0.2  # never invisible
    assert strong.height > weak.height > faintest.height


# ---------------------------------------------------------------------- widget


def _gel(holder: QWidget, lanes: list[GelLane]) -> GelWidget:
    widget = GelWidget(holder)
    widget.resize(560, 520)
    widget.set_gel("construct", "120 bp", lanes)
    return widget


def test_lanes_of_a_gel(reference_sequence: str, qapp) -> None:
    cut = digest(reference_sequence, _enzymes("EcoRI", "HindIII"), circular=True)
    lane = GelLane.for_digest("EcoRI + HindIII", cut)
    assert lane.sizes == (51, 69)  # in the order of the fragments
    assert lane.amounts == (51 / 69, 1.0)
    assert lane.summary() == f"{_number(69)} + {_number(51)} bp"
    assert lane.summary(60) == f"{_number(69)} bp; 1 under {_number(60)} bp"
    assert not lane.circular and not lane.is_ladder

    uncut = GelLane.for_digest("Uncut", digest(reference_sequence, [], circular=True))
    assert uncut.circular and "circular" in uncut.summary()

    ladder = GelLane.for_ladder(standard_ladders()[1])
    assert ladder.is_ladder and ladder.title == LARGE
    assert ladder.amounts[ladder.sizes.index(3001)] == 1.0  # the bright reference band


def test_gel_widget(holder: QWidget, reference_sequence: str) -> None:
    ladders = {ladder.name: ladder for ladder in standard_ladders()}
    cut = digest(reference_sequence, _enzymes("EcoRI", "HindIII"), circular=True)
    lanes = [
        GelLane.for_ladder(ladders[LARGE]),
        GelLane.for_digest("Uncut", digest(reference_sequence, [], circular=True)),
        GelLane.for_digest("EcoRI + HindIII", cut),
        GelLane.for_ladder(ladders[SMALL]),
    ]
    widget = _gel(holder, lanes)
    assert widget.lane_names() == ["M1", "1", "2", "M2"]
    assert widget.lanes == tuple(lanes)
    # Sizes are written next to the two ladders only.
    assert {lane for lane, _ in widget.size_labels()} == {0, 3}

    # 69 and 51 bp are drawn: the limit is a fifth of the 100 bp band.
    longer, shorter = widget.band_rect(2, 1), widget.band_rect(2, 0)
    assert longer is not None and shorter is not None
    assert longer.center().y() < shorter.center().y()
    assert widget.band_at(longer.center()) == (2, 1)
    assert widget.band_at(QPointF(2, 2)) is None
    assert _number(69) in widget.tooltip_at(longer.center())
    assert "circular" in widget.tooltip_at(widget.band_rect(1, 0).center())
    assert widget.tooltip_at(QPointF(2, 2)) == ""

    clicked = []
    widget.band_clicked.connect(lambda lane, band: clicked.append((lane, band)))
    _click(widget, shorter.center())
    assert clicked == [(2, 0)]
    widget.set_selected(2, 0)
    assert widget.selected == (2, 0)
    assert not widget.grab().isNull()

    # With one ladder it is simply "M".
    widget.set_gel("construct", "", lanes[:3])
    assert widget.lane_names() == ["M", "1", "2"]
    assert widget.selected is None

    widget.set_message("nothing to cut")
    assert widget.lanes == () and widget.message == "nothing to cut"
    assert widget.band_at(longer.center()) is None
    assert not widget.grab().isNull()


def test_small_fragments_share_one_band_on_the_gel(
    holder: QWidget, reference_sequence: str
) -> None:
    ladder = next(ladder for ladder in standard_ladders() if ladder.name == LARGE)
    # AluI and SmaI cut the reference construct into 75, 35 and 10 bp; next to the 1 kb
    # ladder everything under 100 bp is too small to see.
    cut = digest(reference_sequence, _enzymes("AluI", "SmaI"), circular=True)
    widget = _gel(holder, [GelLane.for_ladder(ladder), GelLane.for_digest("AluI + SmaI", cut)])
    rects = [widget.band_rect(1, index) for index in range(3)]
    assert rects[0] == rects[1] == rects[2] is not None
    longest = [fragment.length for fragment in cut.fragments].index(75)
    assert widget.band_at(rects[0].center()) == (1, longest)
    tooltip = widget.tooltip_at(rects[0].center())
    assert "3 fragments" in tooltip and "Too small" in tooltip
    assert all(_number(size) in tooltip for size in (75, 35, 10))


def test_bands_that_run_together_are_named_together(holder: QWidget) -> None:
    lane = GelLane("double", (3_000, 2_995, 500), (1.0, 1.0, 0.2))
    widget = _gel(holder, [lane])
    tooltip = widget.tooltip_at(widget.band_rect(0, 0).center())
    assert "2 fragments that run as one band" in tooltip
    assert _number(3_000) in tooltip and _number(2_995) in tooltip
    assert "fragments" not in widget.tooltip_at(widget.band_rect(0, 2).center())


@pytest.mark.parametrize("suffix", [".png", ".svg", ".pdf"])
def test_gel_export(holder: QWidget, tmp_path: Path, reference_sequence: str, suffix: str) -> None:
    cut = digest(reference_sequence, _enzymes("EcoRI", "HindIII"), circular=True)
    lanes = [GelLane.for_ladder(standard_ladders()[2]), GelLane.for_digest("EcoRI + HindIII", cut)]
    path = tmp_path / f"gel{suffix}"
    export_gel("construct", "120 bp", lanes, path, holder.font())
    assert path.stat().st_size > 500
    if suffix == ".svg":
        text = path.read_text(encoding="utf-8")
        # The legend says what is in the lanes.
        assert "EcoRI + HindIII" in text and SMALL in text
    with pytest.raises(ValueError):
        export_gel("construct", "", lanes, tmp_path / "gel.gif", holder.font())
    with pytest.raises(ValueError):
        GelWidget(holder).export(path)


# ---------------------------------------------------------------------- digest tab


def test_the_usual_lanes_of_a_digest(digesting: DigestTab) -> None:
    tab = digesting
    window = tab.main_window
    assert window.pages.currentWidget() is tab
    assert tab.title() == "Digest · synthetic_circular"
    assert [tab.lane_title(lane) for lane in tab.lanes] == [
        "Uncut",
        "EcoRI",
        "HindIII",
        "EcoRI + HindIII",
    ]
    assert [cut.sizes for cut in tab.digests] == [[120], [120], [120], [69, 51]]
    assert tab.digests[0].fragments[0].is_circular
    assert tab.lane_list.count() == 4
    assert tab.lane_list.item(3).text().endswith("EcoRI + HindIII")
    # All fragments are short, so the settings load the ladder for short fragments.
    assert tab.ladder_choice == LADDER_AUTOMATIC
    assert [ladder.name for ladder in tab.gel_ladders()] == [SMALL]
    assert [lane.title for lane in tab.gel.lanes] == [
        SMALL,
        "Uncut",
        "EcoRI",
        "HindIII",
        "EcoRI + HindIII",
    ]
    assert tab.gel_lane_of(3) == 4


def test_lanes_can_be_added_changed_and_removed(digesting: DigestTab) -> None:
    tab = digesting
    tab.add_lane(_enzymes("AluI"))
    assert tab.digests[4].sizes == [75, 45]
    assert tab.current_lane() == 4
    window = tab.main_window
    assert window.edit_lane_action.isEnabled() and window.remove_lane_action.isEnabled()
    tab.change_lane(4, _enzymes("AluI", "SmaI"))
    assert tab.digests[4].sizes == [75, 35, 10]
    assert tab.fragment_model.rowCount() == 3
    tab.remove_lane(0)
    assert tab.lane_title(tab.lanes[0]) == "EcoRI"
    assert tab.lane_list.count() == 4
    tab.set_lanes([])
    assert tab.digests == ()
    assert tab.current_lane() is None
    assert not window.edit_lane_action.isEnabled()
    assert tab.gel.lanes  # the ladder alone


def test_the_fragments_of_a_lane(digesting: DigestTab) -> None:
    tab = digesting
    tab.set_current_lane(3)
    model = tab.fragment_model
    rows = [
        [model.data(model.index(row, column)) for column in range(model.columnCount())]
        for row in range(model.rowCount())
    ]
    # Longest first: EcoRI cuts after base 69, HindIII after base 18.
    assert rows == [
        [_number(69), _number(70), _number(18), "EcoRI  5' AATT", "HindIII  5' AGCT"],
        [_number(51), _number(19), _number(69), "HindIII  5' AGCT", "EcoRI  5' AATT"],
    ]
    assert tab.fragments_panel.info_label.text() == "2"

    tab.set_current_lane(0)
    assert model.rowCount() == 1
    assert "circular" in model.data(model.index(0, FragmentTableModel.COLUMN_LENGTH))
    assert model.data(model.index(0, FragmentTableModel.COLUMN_LEFT)) == "not cut"


def test_fragment_ends_in_the_table(qapp) -> None:
    # A linear molecule: its own ends, a blunt end and a 3' overhang (KpnI GGTAC^C).
    model = FragmentTableModel()
    model.set_digest(digest("AAAACCCGGGAAAAGGTACCAAAAAAA", _enzymes("SmaI", "KpnI")))
    ends = {
        model.data(model.index(row, model.COLUMN_LENGTH)): (
            model.data(model.index(row, model.COLUMN_LEFT)),
            model.data(model.index(row, model.COLUMN_RIGHT)),
        )
        for row in range(model.rowCount())
    }
    assert ends == {
        "7": ("end of the molecule", "SmaI  blunt"),
        "12": ("SmaI  blunt", "KpnI  3' GTAC"),
        "8": ("KpnI  3' GTAC", "end of the molecule"),
    }
    assert [model.fragment_index(row) for row in range(3)] == [1, 2, 0]
    assert model.row_of(0) == 2 and model.row_of(5) is None
    model.set_digest(None)
    assert model.rowCount() == 0


def test_picking_a_fragment_marks_it_in_the_tab(digesting: DigestTab) -> None:
    tab = digesting
    tab.select_fragment(3, 1)  # 69 bp, across the origin
    assert tab.selected_fragment() == (3, 1)
    assert tab.gel.selected == (4, 1)
    tab.select_fragment(3, 7)  # no such fragment: nothing happens
    assert tab.selected_fragment() == (3, 1)
    # A row of the table does the same.
    tab.fragment_view.selectRow(1)
    assert tab.selected_fragment() == (3, 0)
    assert tab.gel.selected == (4, 0)


def test_double_click_selects_the_fragment_in_the_source(digesting: DigestTab) -> None:
    tab = digesting
    window = tab.main_window
    tab.select_fragment(3, 1)
    tab.fragment_view.doubleClicked.emit(tab.fragment_view.currentIndex())
    assert window.open_files.current is tab.source
    assert window.selection.location == tab.digests[3].fragments[1].location()
    assert window.selection.location.to_insdc() == "join(70..120,1..18)"


def test_double_click_shows_the_record_of_the_tab(loaded: MainWindow, tmp_path: Path) -> None:
    # A file of two records: the tab cuts the second, while the file shows the first.
    flank = "ACGT" * 15
    path = tmp_path / "two.gb"
    write_file(
        [
            SequenceRecord("one", flank * 2, Topology.LINEAR),
            SequenceRecord("two", flank + "GAATTC" + flank, Topology.LINEAR),
        ],
        path,
    )
    window = loaded
    window.load_file(path)
    window.header.record_combo.setCurrentIndex(1)
    tab = window.open_task("digest", window.open_files.current)
    tab.set_lanes([tuple(_enzymes("EcoRI"))])
    assert tab.index == 1 and sorted(tab.digests[0].sizes) == [61, 65]
    window.show_source(tab)
    window.header.record_combo.setCurrentIndex(0)
    window.show_task(tab)
    tab.select_fragment(0, 0)
    tab.fragment_view.doubleClicked.emit(tab.fragment_view.currentIndex())
    assert window.current_index == 1
    assert window.selection.location == tab.digests[0].fragments[0].location()


def test_clicking_a_band_marks_the_fragment(digesting: DigestTab, qapp) -> None:
    tab = digesting
    qapp.processEvents()
    gel = tab.gel
    rect = gel.band_rect(4, 1)
    assert rect is not None
    _click(gel, rect.center())
    assert tab.current_lane() == 3
    assert tab.selected_fragment() == (3, 1)
    # A band of the ladder is nothing to select.
    _click(gel, gel.band_rect(0, 0).center())
    assert tab.selected_fragment() == (3, 1)
    # A double click goes to the bases in the source.
    _click(gel, gel.band_rect(4, 0).center(), QEvent.Type.MouseButtonDblClick)
    assert tab.main_window.open_files.current is tab.source
    assert tab.main_window.selection.location.to_insdc() == "19..69"


def test_the_tab_follows_edits_and_kinds_of_its_source(digesting: DigestTab) -> None:
    tab = digesting
    window = tab.main_window
    window.show_source(tab)
    window.selection.select_range(0, 0)
    window.insert_bases("TTT")
    # Three bases more between the EcoRI site and the HindIII site across the origin.
    assert tab.digests[3].sizes == [72, 51]
    assert tab.gel.lanes[4].sizes == (51, 72)
    window.undo_action.trigger()
    assert tab.digests[3].sizes == [69, 51]

    window.set_record_kind(window.current_index, RecordKind.PRIMER)
    assert tab.digests == ()
    assert tab.gel.lanes == ()
    assert "double-stranded" in tab.gel.message
    assert not window.add_lane_action.isEnabled()
    window.set_record_kind(window.current_index, RecordKind.SEQUENCE)
    assert len(tab.gel.lanes) == 5  # the lanes were kept


def test_two_files_have_their_own_lanes(digesting: DigestTab, reference_dir: Path) -> None:
    first = digesting
    window = first.main_window
    window.load_file(reference_dir / "pUC19_L09137.2.gb")
    second = window.open_task("digest", window.open_files.current)
    second.set_lanes([tuple(_enzymes("EcoRI"))])
    second.set_ladder_choice(LADDER_NONE)
    assert [cut.sizes for cut in second.digests] == [[2686]]
    assert len(first.lanes) == 4 and first.ladder_choice == LADDER_AUTOMATIC
    assert second.title() == "Digest · pUC19_L09137.2"


def test_the_gel_stays_when_its_source_closes(digesting: DigestTab) -> None:
    tab = digesting
    window = tab.main_window
    window.close_file(tab.source)
    assert tab in window.task_tabs and tab.notice.isVisibleTo(tab)
    assert len(tab.gel.lanes) == 5
    # It keeps the methylation it was cut with.
    window.set_methylation(set())
    tab.set_ladder_choice(LADDER_NONE)
    assert len(tab.gel.lanes) == 4
    assert "unmethylated" not in tab.gel._subtitle
    tab.add_lane(_enzymes("AluI"))
    assert tab.record is not None and "unmethylated" not in tab.gel._subtitle


def test_digest_action_asks_then_opens_or_shows_a_tab(
    loaded: MainWindow, monkeypatch: pytest.MonkeyPatch
) -> None:
    window = loaded
    file = window.open_files.current
    answer = QDialog.DialogCode.Rejected
    monkeypatch.setattr(LaneDialog, "exec", lambda dialog: answer)
    window.digest_action.trigger()
    assert window.task_tabs == []  # cancelled
    # The enzyme marked in the table is chosen in the dialog.
    window.enzyme_view.setCurrentIndex(
        window.enzyme_model.index(window.enzyme_model.row_of("EcoRI"), 0)
    )
    answer = QDialog.DialogCode.Accepted
    window.digest_action.trigger()
    (tab,) = window.task_tabs
    assert isinstance(tab, DigestTab) and tab.source is file
    assert tab.lanes == standard_lanes(_enzymes("EcoRI"))
    window.show_file(file)
    window.digest_action.trigger()
    assert window.task_tabs == [tab] and window.pages.currentWidget() is tab


def test_ladder_choice(digesting: DigestTab) -> None:
    tab = digesting
    combo = tab.ladder_combo
    keys = [combo.itemData(row) for row in range(combo.count())]
    assert keys[:2] == [LADDER_AUTOMATIC, LADDER_NONE]
    assert ladder_key(LARGE) in keys and ladder_key("λ DNA / HindIII") in keys

    tab.set_ladder_choice(ladder_key("λ DNA / HindIII"))
    assert [ladder.name for ladder in tab.gel_ladders()] == ["λ DNA / HindIII"]
    assert tab.gel.lanes[0].sizes[0] == 23130
    assert combo.currentData() == ladder_key("λ DNA / HindIII")
    tab.set_ladder_choice(LADDER_NONE)
    assert tab.gel_ladders() == []
    assert [lane.is_ladder for lane in tab.gel.lanes] == [False] * 4
    assert tab.gel_lane_of(3) == 3
    combo.activated.emit(combo.findData(ladder_key(LARGE)))
    assert tab.ladder_choice == ladder_key(LARGE)


def test_default_ladders_follow_the_fragment_sizes(digesting: DigestTab) -> None:
    tab = digesting
    window = tab.main_window
    assert window.ladder_defaults() == DEFAULT_LADDERS
    # With the boundary at 60 bp the double digest has a long (69) and a short (51)
    # fragment: both ladders, the one for long fragments on the left.
    window.set_ladder_defaults(LadderDefaults(small=SMALL, large=LARGE, boundary=60))
    assert [ladder.name for ladder in tab.gel_ladders()] == [LARGE, SMALL]
    lanes = tab.gel.lanes
    assert (lanes[0].title, lanes[-1].title) == (LARGE, SMALL)
    assert tab.gel.lane_names() == ["M1", "1", "2", "3", "4", "M2"]
    assert tab.gel_lane_of(0) == 1

    # Only long fragments left: only their ladder.
    tab.set_lanes(standard_lanes(_enzymes("EcoRI"), uncut=False))
    assert [ladder.name for ladder in tab.gel_ladders()] == [LARGE]
    # A ladder that is not there is left out; no ladder named means none.
    window.set_ladder_defaults(LadderDefaults(small=None, large="No such ladder", boundary=60))
    assert tab.gel_ladders() == []
    assert not any(lane.is_ladder for lane in tab.gel.lanes)
    # A ladder picked by hand wins over the settings.
    tab.set_ladder_choice(ladder_key(SMALL))
    assert [ladder.name for ladder in tab.gel_ladders()] == [SMALL]
    # The settings are kept for the next start.
    assert ladder_defaults() == LadderDefaults(None, "No such ladder", 60)


def test_own_ladders(digesting: DigestTab) -> None:
    tab = digesting
    window = tab.main_window
    window.ladders.save_ladder(Ladder("Our ladder", (150, 100, 50)))
    combo = tab.ladder_combo
    assert combo.findData(ladder_key("Our ladder")) >= 0
    tab.set_ladder_choice(ladder_key("Our ladder"))
    assert tab.gel.lanes[0].sizes == (150, 100, 50)
    assert tab.gel.lanes[0].amounts == (1.0, 1.0, 1.0)
    # Deleting the ladder in use leaves the choice to the settings again.
    window.ladders.delete_ladder("Our ladder")
    assert tab.ladder_choice == LADDER_AUTOMATIC
    assert combo.findData(ladder_key("Our ladder")) < 0
    assert tab.gel.lanes[0].title == SMALL


def _pdf_printer(path: Path) -> QPrinter:
    printer = QPrinter(QPrinter.PrinterMode.HighResolution)
    printer.setOutputFormat(QPrinter.OutputFormat.PdfFormat)
    printer.setOutputFileName(str(path))
    return printer


def test_gel_export_and_print_follow_the_tab(
    digesting: DigestTab, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    tab = digesting
    window = tab.main_window
    assert window.export_gel_action.isEnabled() and window.print_gel_action.isEnabled()
    path = tmp_path / "digest.svg"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *args: (str(path), ""))
    window.export_gel_action.trigger()
    text = path.read_text(encoding="utf-8")
    assert "EcoRI + HindIII" in text and SMALL in text

    target = tmp_path / "gel.pdf"
    monkeypatch.setattr(main_window_module, "ask_printer", lambda parent: _pdf_printer(target))
    window.print_gel_action.trigger()
    data = target.read_bytes()
    assert data.startswith(b"%PDF") and len(data) > 1000
    # The gel and its legend fit on one page.
    assert len(re.findall(rb"/Type\s*/Page[^s]", data)) == 1
    # Ctrl+P in the tab prints the gel too; the gel action has no key of its own.
    target.unlink()
    window.print_action.trigger()
    assert target.exists()
    assert window.print_gel_action.shortcut().isEmpty()

    window.show_source(tab)
    assert not window.export_gel_action.isEnabled()
    assert not window.print_gel_action.isEnabled()


def test_printing_an_empty_gel_raises(holder: QWidget, tmp_path: Path) -> None:
    with pytest.raises(ValueError):
        GelWidget(holder).print_to(_pdf_printer(tmp_path / "empty.pdf"))


def test_actions_need_something_to_digest(window: MainWindow, qapp) -> None:
    assert not window.digest_action.isEnabled()
    assert not window.export_gel_action.isEnabled()
    assert not window.print_gel_action.isEnabled()
    assert not window.add_lane_action.isEnabled()


def test_lane_commands_are_in_the_palette_and_act_on_the_tab_in_front(
    digesting: DigestTab, reference_dir: Path
) -> None:
    tab = digesting
    window = tab.main_window
    entries = {entry.action: entry for entry in window.commands.entries()}
    entry = entries[window.remove_lane_action]
    assert entry.path == f"Digest{S}Remove Lane" and entry.reason is None
    assert entries[window.digest_enzymes_action].path == f"Digest{S}Choose Enzymes"
    window.remove_lane_action.trigger()
    assert len(tab.lanes) == 3
    # Another digest tab in front: the commands act on that one.
    window.load_file(reference_dir / "pUC19_L09137.2.gb")
    other = window.open_task("digest", window.open_files.current)
    other.set_lanes([tuple(_enzymes("EcoRI"))])
    window.remove_lane_action.trigger()
    assert other.lanes == [] and len(tab.lanes) == 3
    window.show_source(other)
    assert not window.remove_lane_action.isEnabled()
    assert {e.action: e for e in window.commands.entries()}[window.add_lane_action].reason


# ---------------------------------------------------------------------- ladders, settings


def test_own_ladders_are_saved_at_once(tmp_path: Path, qapp) -> None:
    ladders = Ladders(tmp_path / "Ladders.json")
    signals = []
    ladders.changed.connect(lambda: signals.append(None))
    assert ladders.own() == []
    assert [ladder.name for ladder in ladders.all()] == [
        ladder.name for ladder in standard_ladders()
    ]
    ladders.save_ladder(Ladder("B", (300, 100)))
    ladders.save_ladder(Ladder("A", (500,)))
    assert [ladder.name for ladder in Ladders(ladders.path).own()] == ["A", "B"]
    assert ladders.get("A").sizes == (500,) and ladders.is_own("A")
    assert ladders.get(LARGE) is not None and not ladders.is_own(LARGE)
    assert ladders.get("nothing") is None and ladders.get(None) is None

    # Neither the name of another own ladder nor that of a built-in one.
    for name in ("a", LARGE.lower()):
        with pytest.raises(LadderError):
            ladders.save_ladder(Ladder(name, (100,)))
    ladders.save_ladder(Ladder("C", (700, 200)), replacing="A")
    assert [ladder.name for ladder in ladders.own()] == ["B", "C"]
    ladders.delete_ladder("B")
    assert [ladder.name for ladder in Ladders(ladders.path).own()] == ["C"]
    assert len(signals) == 4

    ladders.path.write_text("not json", encoding="utf-8")
    ladders.reload()
    assert ladders.own() == [] and ladders.problems()
    assert ladders.all() == list(standard_ladders())


def test_ladder_defaults_are_kept_in_the_settings(qapp) -> None:
    assert ladder_defaults() == DEFAULT_LADDERS
    assert (DEFAULT_LADDERS.small, DEFAULT_LADDERS.large) == (SMALL, LARGE)
    wanted = LadderDefaults(small=None, large="NEB 1 kb Plus DNA Ladder", boundary=750)
    save_ladder_defaults(wanted)
    settings().sync()
    assert ladder_defaults() == wanted  # "no ladder" is kept apart from "not set"

    # A value that makes no sense falls back to the default instead of stopping the program.
    for nonsense in ("soon", 0, -5):
        settings().setValue("ladders/short_below_bp", nonsense)
        assert ladder_defaults() == LadderDefaults(None, "NEB 1 kb Plus DNA Ladder", 1000)


def test_settings_dialog(holder: QWidget) -> None:
    ladders = list(standard_ladders())
    dialog = SettingsDialog(DEFAULT_LADDERS, ladders, holder)
    assert dialog.ladder_defaults() == DEFAULT_LADDERS
    assert _number(1000) in dialog.small_label.text()
    dialog.boundary_box.setValue(500)
    assert _number(500) in dialog.large_label.text()
    dialog.small_combo.setCurrentIndex(0)
    dialog.large_combo.setCurrentIndex(dialog.large_combo.findData("NEB 1 kb Plus DNA Ladder"))
    assert dialog.ladder_defaults() == LadderDefaults(None, "NEB 1 kb Plus DNA Ladder", 500)

    # A list of categories; the "?" explains the page in front.
    names = [dialog.categories.item(row).text() for row in range(dialog.categories.count())]
    assert names == ["General", "Gel", "Enzymes", "ORFs"]
    dialog.categories.setCurrentRow(1)
    assert dialog.category_pages.currentIndex() == 1
    assert "ladders" in dialog.help_button.help_text()

    # A page whose values contradict each other keeps the dialog open and comes to the front.
    def refuse() -> None:
        raise ValueError("Contradiction")

    dialog.add_page("Extra", QWidget(), check=refuse)
    dialog.next_step()
    assert dialog.categories.currentRow() == 4 and dialog.message.text() == "Contradiction"
    assert not dialog.help_button.isVisibleTo(dialog)

    # A ladder that has gone stays chosen until another one is picked.
    gone = SettingsDialog(LadderDefaults("Gone", LARGE), ladders, holder)
    assert gone.ladder_defaults().small == "Gone"
    assert "not found" in gone.small_combo.currentText()


def test_ladder_editor(holder: QWidget) -> None:
    editor = LadderEditor(parent=holder)
    ok = editor.next_button
    assert not ok.isEnabled() and editor.status_label.text() == ""
    editor.sizes_edit.setPlainText("3 kb, 1.5 kb\n500")
    assert not ok.isEnabled()  # no name yet
    editor.name_edit.setText("Mine")
    assert ok.isEnabled()
    assert editor.ladder() == Ladder("Mine", (3000, 1500, 500))
    assert "3 bands" in editor.status_label.text()
    editor.sizes_edit.setPlainText("3,000 1500")
    assert not ok.isEnabled() and "3,000" in editor.status_label.text()

    again = LadderEditor(Ladder("Mine", (3000, 1500, 500), "from the fridge"), holder)
    assert again.ladder().description == "from the fridge"
    assert again.next_button.isEnabled()

    # A refused save keeps the editor open and says why in its footer.
    def refuse(ladder: Ladder) -> None:
        raise LadderError("taken")

    refused = LadderEditor(Ladder("Mine", (300,)), holder, save=refuse)
    refused.finish()
    assert refused.result() == 0 and refused.message.text() == "taken"


def test_ladders_dialog(holder: QWidget, tmp_path: Path) -> None:
    ladders = Ladders(tmp_path / "Ladders.json")
    ladders.save_ladder(Ladder("Mine", (300, 100)))
    dialog = LaddersDialog(ladders, holder)
    assert dialog.ladder_list.count() == 1 + len(standard_ladders())
    assert dialog.current_name() == "Mine"  # the user's own come first
    assert dialog.edit_button.isEnabled() and dialog.delete_button.isEnabled()
    assert "2 bands" in dialog.chips.text() and "300 bp" in dialog.details_label.text()
    dialog.select(LARGE)
    assert not dialog.edit_button.isEnabled() and not dialog.delete_button.isEnabled()
    assert "Built in" in dialog.chips.text()
    assert "New England Biolabs" in dialog.description_label.text()
    ladders.save_ladder(Ladder("Another", (50,)))
    assert dialog.ladder_list.count() == 2 + len(standard_ladders())
    assert dialog.current_name() == LARGE


# ---------------------------------------------------------------------- enzyme dialog


def test_lane_dialog_proposes_the_usual_lanes(holder: QWidget) -> None:
    counts = {"EcoRI": 1, "HindIII": 1, "AluI": 2}
    dialog = LaneDialog(
        rebase_enzymes().enzymes, counts, chosen=["ecori"], propose=True, parent=holder
    )
    eco, hind = _enzymes("EcoRI", "HindIII")
    assert dialog.enzymes() == [eco]
    assert dialog.lanes() == [(), (eco,)]
    # Only enzymes that cut are offered, until the box is cleared.
    visible = dialog.picker.visible_names()
    assert {"EcoRI", "HindIII", "AluI"} == set(visible)
    dialog.picker.cutters_box.setChecked(False)
    assert "NotI" in dialog.picker.visible_names()
    assert (
        "cuts 2x"
        in dialog.picker.enzyme_list.findItems("AluI ", Qt.MatchFlag.MatchStartsWith)[0].text()
    )

    dialog.picker.set_chosen(["EcoRI", "HindIII"])
    assert dialog.facts_label.chips() == ["EcoRI", "HindIII"]
    assert dialog.lanes() == [(), (eco,), (hind,), (eco, hind)]
    # The enzymes first, then the lanes.
    dialog.next_step()
    assert dialog.current_step() == LaneDialog.LANES
    assert dialog.next_button.text() == "Digest"
    dialog.singles_box.setChecked(False)
    assert dialog.lanes() == [(), (eco, hind)]
    assert "2 lanes" in dialog.summary_label.text()
    ok = dialog.next_button
    assert ok.isEnabled()
    dialog.uncut_box.setChecked(False)
    dialog.picker.set_chosen([])
    assert dialog.lanes() == [] and not ok.isEnabled()
    # Without an enzyme ticked the gel can still show the uncut molecule.
    dialog.back()
    dialog.next_step()
    assert dialog.current_step() == LaneDialog.LANES
    dialog.uncut_box.setChecked(True)
    assert dialog.lanes() == [()] and ok.isEnabled()


def test_lane_dialog_for_one_lane(holder: QWidget) -> None:
    dialog = LaneDialog(rebase_enzymes().enzymes, {"EcoRI": 1}, chosen=["BamHI"], parent=holder)
    assert dialog.uncut_box.isHidden() and dialog.together_box.isHidden()
    # What is ticked stays in sight although it does not cut.
    assert "BamHI" in dialog.picker.visible_names()
    assert dialog.lanes() == [tuple(_enzymes("BamHI"))]
    dialog.picker.set_chosen([])
    # Nothing ticked is the uncut molecule, which is a lane too.
    assert dialog.lanes() == [()]
    assert dialog.next_button.isEnabled() and dialog.step_count() == 1
