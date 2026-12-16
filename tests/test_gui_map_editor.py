"""The map editor: edits as data, how they change a drawing, undo, files and the window."""

from __future__ import annotations

import dataclasses
import itertools
import json
from pathlib import Path

import pytest
from PySide6.QtCore import QEvent, QPointF, QSizeF, Qt
from PySide6.QtGui import QColor, QFont, QGuiApplication, QImage, QMouseEvent
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QFileDialog, QInputDialog, QMessageBox

from core.analysis import find_cut_sites, rebase_enzymes
from core.io import read_file
from core.model import Segment
from gui.feature_style import FeatureClass, Theme, contrast_ratio, is_displayed
from gui.map_drawing import ArcTextElement, LineElement, MapRole, PathElement, TextElement
from gui.map_editor import Align, MapEditSession, MapSessions, Scope
from gui.map_editor_apply import (
    apply_edits,
    edge_of,
    export_edited,
    full_text,
    is_text,
    leader_of,
    part_of,
    text_middle,
    tight_rect,
)
from gui.map_editor_canvas import Preview, simulated
from gui.map_editor_edits import (
    NO_EDITS,
    TRANSPARENT,
    Canvas,
    Dash,
    EditsError,
    MapEdits,
    Note,
    NoteKind,
    Purpose,
    Run,
    Script,
    Style,
    canvas_purpose,
    edits_from_data,
    edits_to_data,
    plain_runs,
    purpose_canvas,
)
from gui.map_editor_files import (
    STYLE_SUFFIX,
    EditsFile,
    MapStyle,
    MapStyles,
    built_in_styles,
    read_edits,
    write_edits,
)
from gui.map_editor_source import MapSource
from gui.map_editor_text import SYMBOLS, RunEdit
from gui.map_view import MapMode, export_map
from gui.settings import map_style, save_map_style
from gui.tabs.map_editor import MapEditorTab

REFERENCE = Path(__file__).parent / "reference"
ENZYMES = ("EcoRI", "BamHI", "HindIII", "PstI", "HaeIII", "AluI", "RsaI")


def enzymes():
    by_name = {enzyme.name: enzyme for enzyme in rebase_enzymes().enzymes}
    return [by_name[name] for name in ENZYMES]


def make_source(record=None, mode=MapMode.CIRCULAR, cuts=None):
    if record is None:
        record = read_file(REFERENCE / "synthetic_circular.gb").records[0]
    if cuts is None:
        cuts = tuple(find_cut_sites(record.sequence, enzymes(), circular=True))
    return MapSource(record, mode, QFont("Arial"), cuts)


@pytest.fixture
def source(qapp):
    return make_source()


def applied(source, edits):
    return apply_edits(source.drawing(edits), edits, source.subject, source.font(edits.canvas))


def element(drawing, key):
    return next(e for e in drawing.elements if e.key == key)


def of_group(drawing, group):
    return [e for e in drawing.elements if e.group == group]


def feature_groups(source):
    return [subject.group for subject in source.subjects(MapRole.FEATURE)]


# ---------------------------------------------------------------- the edits


def test_the_more_specific_style_wins_property_by_property():
    general = Style(fill="#111111", bold=True)
    special = Style(fill="#222222", italic=True)
    assert special.over(general) == Style(fill="#222222", bold=True, italic=True)
    # False is something said, None is not.
    assert Style(bold=False).over(general).bold is False


def test_a_property_set_back_leaves_no_trace():
    edits = NO_EDITS.with_style("group:title", bold=True).with_style("group:title", bold=None)
    assert edits == NO_EDITS and not edits


def test_edits_survive_their_file():
    edits = MapEdits(
        styles={
            "class:coding": Style(fill="#0c447c", line_width=2.5, dash=Dash.DASHED),
            "role:enzyme": Style(italic=True, hidden=True),
            "group:title": Style(text_size=20, text_color="#aa0000"),
        },
        texts={"title": (Run("p", italic=True), Run("T7", script=Script.SUB), Run(" x", True))},
        positions={"length": (0.25, 0.75)},
        notes=(
            Note(1, NoteKind.TEXT, (0.1, 0.2), runs=plain_runs("insert")),
            Note(3, NoteKind.ARROW, (0.1, 0.2), (0.3, 0.4), head=False),
            Note(4, NoteKind.FRAME, (0.1, 0.2), (0.3, 0.4), ellipse=True, behind=True),
        ),
        canvas=purpose_canvas(Purpose.SLIDE, circular=True, font_family="Arial"),
        tidy=False,
        max_cuts=1,
    )
    assert edits_from_data(json.loads(json.dumps(edits_to_data(edits)))) == edits
    assert edits_to_data(NO_EDITS) == {}
    assert edits_from_data({}) == NO_EDITS


@pytest.mark.parametrize(
    "data",
    [
        [],
        {"styles": {"role:enzyme": {"fill": "blue"}}},
        {"styles": {"role:enzyme": {"shadow": True}}},
        {"styles": {"role:enzyme": {"text_size": 0}}},
        {"positions": {"title": [0.5]}},
        {"positions": {"title": [float("nan"), 0]}},
        {"notes": [{"number": 1, "kind": "cloud", "start": [0, 0], "end": [0, 0]}]},
        {"canvas": {"width": 1e9}},
        {"canvas": {"background": "url(x)"}},
        {"max_cuts": 0},
    ],
)
def test_edits_that_make_no_sense_are_refused(data):
    with pytest.raises(EditsError):
        edits_from_data(data)


def test_a_purpose_is_recognised_by_its_canvas():
    for purpose in Purpose:
        canvas = purpose_canvas(purpose, circular=True, font_family="Arial")
        assert canvas_purpose(canvas, circular=True) is purpose
    canvas = dataclasses.replace(purpose_canvas(Purpose.SLIDE, circular=True), dpi=300)
    assert canvas_purpose(canvas, circular=True) is None


def test_a_style_for_other_maps_leaves_single_things_alone():
    edits = (
        NO_EDITS.with_style("class:coding", fill="#000000")
        .with_style("group:title", bold=True)
        .with_text("title", plain_runs("other"))
        .with_note(Note(1, NoteKind.TEXT, (0.5, 0.5)))
    )
    general = edits.general()
    assert general.styles == {"class:coding": Style(fill="#000000")}
    assert not general.texts and not general.notes
    poster = MapEdits(styles={"role:enzyme": Style(hidden=True)}, max_cuts=1)
    mixed = edits.with_general(poster)
    assert mixed.styles == {
        "role:enzyme": Style(hidden=True),
        "class:coding": Style(fill="#000000"),
        "group:title": Style(bold=True),
    }
    assert mixed.max_cuts == 1 and mixed.texts == edits.texts and mixed.notes == edits.notes


# ------------------------------------------------------------ lasting names


def test_things_keep_their_names_when_the_record_changes(source):
    record = source.record
    first = next(i for i, f in enumerate(record.features) if is_displayed(f))
    removed = dataclasses.replace(
        record, features=record.features[:first] + record.features[first + 1 :]
    )
    later = make_source(removed)
    groups = feature_groups(source)
    assert set(feature_groups(later)) == set(groups[1:])
    first = NO_EDITS.with_style(f"group:{groups[0]}", bold=True)
    assert source.missing(first) == []
    (name,) = later.missing(first)
    assert name == source.subject(groups[0]).name


def test_two_things_of_one_name_are_told_apart(source):
    record = source.record
    twice = make_source(
        dataclasses.replace(record, features=(*record.features, record.features[-1]))
    )
    groups = feature_groups(twice)
    assert len(set(groups)) == len(groups)
    # Neither of the two is the one that was edited while there was one.
    edits = NO_EDITS.with_style(f"group:{feature_groups(source)[-1]}", bold=True)
    assert len(twice.missing(edits)) == 1


def test_every_group_of_a_drawing_is_known(qapp):
    for mode in MapMode:
        source = make_source(mode=mode)
        for item in source.drawing(NO_EDITS).elements:
            assert source.subject(item.group).role == item.role.value, item.key


# ------------------------------------------------------- applying the edits


def test_without_edits_the_drawing_is_the_one_of_the_map(source):
    drawing = source.drawing(NO_EDITS)
    assert applied(source, NO_EDITS) is drawing


def test_a_colour_for_a_class_is_that_of_its_legend(source):
    edits = NO_EDITS.with_style("class:coding", fill="#123456")
    drawing = applied(source, edits)
    changed = {
        e.group
        for e in drawing.elements
        if isinstance(e, PathElement) and e.fill == QColor("#123456")
    }
    coding = {s.group for s in source.subjects(MapRole.FEATURE) if s.category == "coding"}
    assert coding and changed == coding | {"legend:coding"}


def test_one_feature_can_differ_from_its_class(source):
    group = next(s.group for s in source.subjects(MapRole.FEATURE) if s.category == "coding")
    edits = NO_EDITS.with_style("class:coding", fill="#123456").with_style(
        f"group:{group}", fill="#654321"
    )
    drawing = applied(source, edits)
    assert element(drawing, f"{group}:shape").fill == QColor("#654321")
    assert element(drawing, "legend:coding:swatch").fill == QColor("#123456")


def test_hiding_takes_the_whole_thing(source):
    group = feature_groups(source)[0]
    drawing = applied(source, NO_EDITS.with_style(f"group:{group}", hidden=True))
    assert of_group(source.drawing(NO_EDITS), group) and not of_group(drawing, group)
    drawing = applied(source, NO_EDITS.with_style(f"group:{group}", label_hidden=True))
    assert {part_of(e) for e in of_group(drawing, group)} & {"label", "leader"} == set()
    assert element(drawing, f"{group}:shape")


def test_one_thing_can_stay_when_its_kind_is_hidden(source):
    keep = source.subjects(MapRole.ENZYME)[0].group
    edits = NO_EDITS.with_style("role:enzyme", hidden=True).with_style(
        f"group:{keep}", hidden=False
    )
    drawing = applied(source, edits)
    assert {e.group for e in drawing.elements if e.role is MapRole.ENZYME} == {keep}


def test_only_enzymes_that_cut_seldom(source):
    often = {s.group for s in source.subjects(MapRole.ENZYME) if s.cuts > 1}
    assert often
    drawing = applied(source, dataclasses.replace(NO_EDITS, max_cuts=1))
    shown = {e.group for e in drawing.elements if e.role is MapRole.ENZYME}
    assert shown and not shown & often


def test_hiding_makes_room_for_the_others_unless_told_not_to(qapp):
    record = read_file(REFERENCE / "synthetic_circular.gb").records[0]
    source = make_source(record)
    before = source.drawing(NO_EDITS)
    edits = NO_EDITS.with_style("role:enzyme", hidden=True)
    assert source.drawing(edits).elements != before.elements
    assert source.drawing(dataclasses.replace(edits, tidy=False)) is not None
    untidy = applied(source, dataclasses.replace(edits, tidy=False))
    labels = [e for e in before.elements if e.role is MapRole.FEATURE]
    assert [e for e in untidy.elements if e.role is MapRole.FEATURE and not is_text(e)] == [
        e for e in labels if not is_text(e)
    ]
    # Nothing of this reaches the record.
    assert source.record is record


def test_a_moved_label_takes_its_leader_along(source):
    drawing = source.drawing(NO_EDITS)
    leader = next(e for e in drawing.elements if part_of(e) == "leader")
    group = leader.group
    edits = NO_EDITS.with_position(group, (0.9, 0.05))
    moved = applied(source, edits)
    label = next(e for e in of_group(moved, group) if is_text(e))
    size = moved.size
    assert label.rect.center().x() == pytest.approx(0.9 * size.width())
    assert label.rect.center().y() == pytest.approx(0.05 * size.height())
    new = element(moved, f"{group}:leader").line
    ends = {(round(p.x(), 3), round(p.y(), 3)) for p in (leader.line.p1(), leader.line.p2())}
    assert (round(new.p1().x(), 3), round(new.p1().y(), 3)) in ends  # still at the map
    assert not label.rect.contains(new.p2())
    assert (new.p2() - label.rect.center()).manhattanLength() < label.rect.width() + 20


def test_a_label_moved_off_its_feature_gets_a_leader_and_another_ink(qapp):
    source = make_source(mode=MapMode.LINEAR)
    drawing = source.drawing(NO_EDITS)
    group = next(
        e.group
        for e in drawing.elements
        if part_of(e) == "shape"
        and any(is_text(t) and e.path.contains(text_middle(t)) for t in of_group(drawing, e.group))
    )
    moved = applied(source, NO_EDITS.with_position(group, (0.5, 0.97)))
    label = next(e for e in of_group(moved, group) if is_text(e))
    assert contrast_ratio(label.color, QColor("white")) > 15
    assert isinstance(element(moved, f"{group}:leader"), LineElement)


@pytest.mark.parametrize("fill", ["#ffffff", "#000000", "#ffd500", "#2774d0"])
def test_a_label_on_a_recoloured_feature_stays_readable(qapp, fill):
    source = make_source(mode=MapMode.LINEAR)
    drawing = applied(source, NO_EDITS.with_style("role:feature", fill=fill))
    checked = 0
    for shape in (e for e in drawing.elements if part_of(e) == "shape"):
        for text in of_group(drawing, shape.group):
            if is_text(text) and shape.path.contains(text_middle(text)):
                assert contrast_ratio(text.color, QColor(fill)) >= 4.5
                checked += 1
    assert checked


def test_a_longer_text_stays_where_it_is_aligned(source):
    drawing = source.drawing(NO_EDITS)
    label = next(
        e for e in drawing.elements if e.role is MapRole.FEATURE and isinstance(e, TextElement)
    )
    edits = NO_EDITS.with_text(label.group, plain_runs("a considerably longer name"))
    new = next(e for e in of_group(applied(source, edits), label.group) if is_text(e))
    assert new.text == "a considerably longer name"
    assert new.rect.width() > label.rect.width()
    if label.alignment & label.alignment.AlignLeft:
        assert new.rect.left() == pytest.approx(label.rect.left())
    else:
        assert new.rect.right() == pytest.approx(label.rect.right())


def test_runs_stand_side_by_side(source):
    runs = (Run("bla", italic=True), Run("R", script=Script.SUPER), Run(" gene", bold=True))
    drawing = applied(source, NO_EDITS.with_text("title", runs))
    pieces = [e for e in of_group(drawing, "title") if is_text(e)]
    assert full_text(pieces) == "blaR gene"
    assert len({p.key for p in pieces}) == 3
    assert [p.font.italic() for p in pieces] == [True, False, False]
    for one, other in itertools.pairwise(pieces):
        assert one.rect.right() == pytest.approx(other.rect.left())
    assert pieces[1].font.pixelSize() < pieces[0].font.pixelSize()
    assert pieces[1].rect.center().y() < pieces[0].rect.center().y()


def test_notes_are_drawn_behind_and_above(source):
    edits = (
        NO_EDITS.with_note(Note(1, NoteKind.FRAME, (0.1, 0.1), (0.4, 0.4), behind=True))
        .with_note(Note(2, NoteKind.ARROW, (0.1, 0.1), (0.5, 0.5)))
        .with_note(Note(3, NoteKind.TEXT, (0.2, 0.9), runs=plain_runs("here")))
        .with_style("group:note:1", fill="#40ffd500", line_width=0)
        .with_style("group:note:2", line="#aa0000", line_width=3)
    )
    drawing = applied(source, edits)
    assert drawing.elements[0].group == "note:1"
    assert drawing.elements[0].stroke is None
    assert drawing.elements[-1].text == "here"
    head = element(drawing, "note:2:head")
    assert head.fill == QColor("#aa0000")
    tip = QPointF(0.5 * drawing.size.width(), 0.5 * drawing.size.height())
    assert head.path.boundingRect().adjusted(-1, -1, 1, 1).contains(tip)


def test_everything_can_be_seen_on_a_dark_page(source):
    edits = dataclasses.replace(NO_EDITS, canvas=Canvas(background="#101010"))
    drawing = applied(source, edits)
    page = QColor("#101010")
    assert drawing.background == page
    shapes = {e.group: e for e in drawing.elements if part_of(e) == "shape"}
    for item in drawing.elements:
        if not is_text(item):
            continue
        shape = shapes.get(item.group)
        if shape is None or not shape.path.contains(text_middle(item)):
            assert contrast_ratio(item.color, page) >= 3


def test_a_smaller_picture_is_laid_out_again(source):
    canvas = purpose_canvas(Purpose.ONE_COLUMN, circular=True)
    drawing = applied(source, dataclasses.replace(NO_EDITS, canvas=canvas))
    # A unit of it is 6/13 points, so that its type is 6 points and its lines are finer.
    assert drawing.size.width() * canvas.unit == pytest.approx(85 / 25.4 * 72)
    sizes = {e.font.pixelSize() for e in drawing.elements if is_text(e)}
    assert max(sizes) * canvas.unit == pytest.approx(6)
    for item in drawing.elements:
        if is_text(item):
            assert tight_rect(item).right() <= drawing.size.width() + 1


# --------------------------------------- names along an arc, what follows a fill


def arc_names(drawing):
    return [e for e in drawing.elements if isinstance(e, ArcTextElement)]


def test_a_name_along_its_arc_stays_there_while_it_fits(source):
    name = arc_names(source.drawing(NO_EDITS))[0]
    (renamed,) = of_kind(applied(source, NO_EDITS.with_text(name.group, plain_runs("ab"))), name)
    assert (renamed.text, renamed.center, renamed.radius, renamed.angle) == (
        "ab",
        name.center,
        name.radius,
        name.angle,
    )
    runs = (Run("b", italic=True), Run("R", script=Script.SUPER))
    pieces = of_kind(applied(source, NO_EDITS.with_text(name.group, runs)), name)
    assert [p.text for p in pieces] == ["b", "R"] and len({p.key for p in pieces}) == 2
    assert pieces[0].font.italic() and pieces[1].radius != pieces[0].radius
    # The pieces follow each other along the arc, in the direction of reading.
    flipped = 90 < name.angle % 360 < 270
    assert (pieces[0].angle > pieces[1].angle) == flipped


def of_kind(drawing, name):
    return [e for e in of_group(drawing, name.group) if isinstance(e, ArcTextElement)]


def test_a_name_too_long_for_its_arc_stands_outside(source):
    # The CDS of this plasmid goes all the way round; the last name is on a short feature.
    name = arc_names(source.drawing(NO_EDITS))[-1]
    long = "a name that is much longer than the arc of its feature, which is a short one"
    drawing = applied(source, NO_EDITS.with_text(name.group, plain_runs(long)))
    (label,) = [e for e in of_group(drawing, name.group) if isinstance(e, TextElement)]
    shape = element(drawing, f"{name.group}:shape")
    assert not shape.path.contains(label.rect.center())
    assert contrast_ratio(label.color, QColor("white")) > 15
    assert isinstance(element(drawing, f"{name.group}:leader"), LineElement)


def test_a_name_moved_off_its_arc_is_straight_until_it_is_put_back(session):
    name = arc_names(session.drawing)[0]
    session.select([name.group])
    before = session.text_rect(name.group).center()
    session.move([name.group], 0, 0.001)
    assert session.text_rect(name.group).center().y() == pytest.approx(before.y(), abs=0.1)
    session.move([name.group], 300, 60)
    label = next(e for e in of_group(session.drawing, name.group) if is_text(e))
    assert isinstance(label, TextElement) and label.text == name.text
    assert label.rect.center().x() == pytest.approx(before.x() + 300, abs=0.5)
    session.reset_place()
    assert of_kind(session.drawing, name) == [name]


def test_outline_and_line_to_the_label_follow_the_fill(source):
    edits = NO_EDITS.with_style("role:feature", fill="#004d40")
    plain, drawing = source.drawing(NO_EDITS), applied(source, edits)
    seen = set()
    for item in drawing.elements:
        if item.role is not MapRole.FEATURE or is_text(item):
            continue
        part = part_of(item)
        if part == "shape":
            assert item.stroke == edge_of(QColor("#004d40"))
        elif part in ("leader", "stem"):
            assert item.stroke == QColor("#004d40")
        seen.add(part)
    assert {"shape", "leader", "stem"} <= seen
    # A line the user gave a colour keeps it.
    edits = edits.with_style("role:feature", line="#ff0000", leader="#00ff00")
    for item in applied(source, edits).elements:
        if item.role is MapRole.FEATURE and part_of(item) in ("shape", "leader", "stem"):
            wanted = "#ff0000" if part_of(item) == "shape" else "#00ff00"
            assert item.stroke == QColor(wanted)
    assert plain.elements == source.drawing(NO_EDITS).elements


def test_outlines_and_leaders_are_those_of_the_map(qapp):
    theme = Theme.for_export()
    for cls in FeatureClass:
        assert edge_of(theme.fill(cls)) == theme.edge(cls)
        assert leader_of(theme.fill(cls), theme.surface) == theme.leader(cls)


def test_the_line_goes_with_a_hidden_label(source):
    group = next(e.group for e in source.drawing(NO_EDITS).elements if part_of(e) == "stem")
    drawing = applied(source, NO_EDITS.with_style(f"group:{group}", label_hidden=True))
    parts = {part_of(e) for e in of_group(drawing, group)}
    assert "shape" in parts and not parts & {"label", "leader", "stem"}


def test_a_name_along_an_arc_is_picked_and_renamed_where_it_is(editor):
    canvas, session = editor.canvas, editor.session
    name = arc_names(session.drawing)[0]
    middle = text_middle(name)
    assert canvas.element_at(middle) == name
    click(canvas, middle)
    assert session.selection == (name.group,)
    mouse(canvas, QEvent.Type.MouseButtonDblClick, middle)
    QTest.keyClicks(canvas.text_editor, "xy")
    QTest.keyClick(canvas.text_editor, Qt.Key.Key_Return)
    assert [e.text for e in of_kind(session.drawing, name)] == ["xy"]
    drag(canvas, middle, middle + QPointF(120, 40), modifiers=ALT)
    assert not of_kind(session.drawing, name) and session.runs(name.group) == plain_runs("xy")


# ----------------------------------------------------------------- exporting


def _export(source, edits, path):
    export_edited(path, applied(source, edits), edits.canvas, source.title)
    return path


@pytest.mark.parametrize("mode", list(MapMode))
@pytest.mark.parametrize("suffix", [".png", ".svg"])
def test_unchanged_it_exports_what_the_direct_export_does(qapp, tmp_path, mode, suffix):
    record = read_file(REFERENCE / "synthetic_circular.gb").records[0]
    cuts = tuple(find_cut_sites(record.sequence, enzymes(), circular=True))
    source = MapSource(record, mode, QFont("Arial"), cuts)
    mine = _export(source, NO_EDITS, tmp_path / f"mine{suffix}")
    direct = tmp_path / f"direct{suffix}"
    export_map(record, mode, direct, QFont("Arial"), cuts)
    assert mine.read_bytes() == direct.read_bytes()


def test_the_pdf_is_that_of_the_direct_export_but_for_its_date(source, tmp_path):
    mine = _export(source, NO_EDITS, tmp_path / "mine.pdf")
    direct = tmp_path / "direct.pdf"
    cuts = tuple(find_cut_sites(source.record.sequence, enzymes(), circular=True))
    export_map(source.record, source.mode, direct, QFont("Arial"), cuts)
    assert abs(mine.stat().st_size - direct.stat().st_size) < 64


@pytest.mark.parametrize("suffix", [".png", ".svg", ".pdf"])
def test_edits_reach_every_kind_of_file(source, tmp_path, suffix):
    plain = _export(source, NO_EDITS, tmp_path / f"plain{suffix}").read_bytes()
    edits = NO_EDITS.with_style("class:coding", fill="#ff00ff").with_text(
        "title", plain_runs("another name")
    )
    edited = _export(source, edits, tmp_path / f"edited{suffix}").read_bytes()
    assert edited != plain
    if suffix == ".svg":
        assert b"ff00ff" in edited and b"another name" in edited
        assert b"ff00ff" not in plain


@pytest.mark.parametrize("suffix", [".png", ".svg", ".pdf"])
def test_every_edit_of_a_name_along_its_arc_can_be_exported(source, tmp_path, suffix):
    """The editor once failed on these names, which are no straight texts."""
    name = arc_names(source.drawing(NO_EDITS))[-1]
    target = f"group:{name.group}"
    runs = (Run("b", italic=True), Run("R", script=Script.SUPER))
    edits = {
        "recoloured": NO_EDITS.with_style(target, fill="#ffd500", text_color="#aa0000"),
        "renamed": NO_EDITS.with_text(name.group, runs),
        "moved": NO_EDITS.with_position(name.group, (0.9, 0.9)),
        "label hidden": NO_EDITS.with_style(target, label_hidden=True),
        "hidden": NO_EDITS.with_style(target, hidden=True),
    }
    seen = {_export(source, NO_EDITS, tmp_path / f"plain{suffix}").read_bytes()}
    for title, change in edits.items():
        seen.add(_export(source, change, tmp_path / f"{title}{suffix}").read_bytes())
    assert len(seen) == len(edits) + 1


def test_resolution_and_background_of_a_png(source, tmp_path):
    canvas = Canvas(width=144.0, height=72.0, font_size=6.5, background=TRANSPARENT, dpi=300)
    path = _export(source, dataclasses.replace(NO_EDITS, canvas=canvas), tmp_path / "a.png")
    image = QImage(str(path))
    assert (image.width(), image.height()) == (600, 300)
    assert image.dotsPerMeterX() == pytest.approx(300 / 0.0254, abs=1)
    assert image.pixelColor(1, 1).alpha() == 0
    canvas = dataclasses.replace(canvas, background="#ffeecc")
    path = _export(source, dataclasses.replace(NO_EDITS, canvas=canvas), tmp_path / "b.png")
    assert QImage(str(path)).pixelColor(1, 1) == QColor("#ffeecc")
    path = _export(source, dataclasses.replace(NO_EDITS, canvas=canvas), tmp_path / "b.svg")
    assert b"ffeecc" in path.read_bytes()


def test_a_picture_too_large_for_a_png_is_an_error(source, tmp_path):
    canvas = Canvas(width=100_000.0, height=100_000.0, font_size=13.0, dpi=1200)
    drawing = dataclasses.replace(
        source.drawing(NO_EDITS), size=QSizeF(canvas.width, canvas.height)
    )
    with pytest.raises(OSError):
        export_edited(tmp_path / "x.png", drawing, canvas, "x")


def test_editing_never_touches_the_record(source, tmp_path):
    before = source.record
    features = before.features
    edits = NO_EDITS.with_style("role:feature", hidden=True).with_text("title", plain_runs("x"))
    _export(source, edits, tmp_path / "x.svg")
    assert source.record is before and before.features is features
    assert isinstance(before.features[0].location.segments[0], Segment)


# --------------------------------------------------------------- the session


@pytest.fixture
def session(source):
    return MapEditSession(source)


def coding(session):
    return [s.group for s in session.source.subjects(MapRole.FEATURE) if s.category == "coding"]


def test_a_style_reaches_what_was_edited_and_keeps_the_rest(session):
    group = coding(session)[0]
    session.select([group])
    session.set_style("Fill", fill="#123456", italic=True)
    session.set_text(group, plain_runs("AmpR"))
    session.change(session.edits.with_style("role:feature", text_size=20), "Size")
    session.set_max_cuts(2)
    styles = {style.name: style for style in built_in_styles()}
    session.apply_style(styles["Grayscale"])
    edits = session.edits
    # A style only for the looks leaves the enzymes shown alone.
    assert edits.max_cuts == 2
    # The style's fill wins over the single feature's; nothing else of it is lost.
    assert edits.style(f"group:{group}") == Style(italic=True)
    assert edits.texts[group] == plain_runs("AmpR")
    assert edits.style("role:feature") == Style(text_size=20, line="#333333", line_width=1.0)
    assert edits.style("class:coding").fill == "#4d4d4d"


def test_another_style_takes_the_place_of_the_one_before(session):
    group = coding(session)[0]
    session.select([group])
    session.set_style("Fill", fill="#123456")
    styles = {style.name: style for style in built_in_styles()}
    session.apply_style(styles["Grayscale"])
    session.apply_style(styles["Overview"])
    session.apply_style(styles["Poster"])
    edits = session.edits
    assert session.purpose() is Purpose.POSTER and edits.max_cuts == 1
    # Nothing of Grayscale or Overview stays; the fill Grayscale took is back.
    assert edits.style("class:coding").fill is None
    assert edits.style("role:feature") == Style(bold=True, leader="#0b0b0b")
    assert not edits.style("role:enzyme").hidden
    assert edits.style(f"group:{group}").fill == "#123456"
    # Also after going back a step.
    session.undo()
    session.apply_style(styles["Grayscale"])
    assert not session.edits.style("role:enzyme").hidden
    # After a change of one's own, a style is laid over what is there.
    session.set_text(group, plain_runs("AmpR"))
    session.apply_style(styles["Overview"])
    assert session.edits.style("class:coding").fill == "#4d4d4d"


def test_the_style_a_map_starts_with_gives_way_to_another(source):
    styles = {style.name: style for style in built_in_styles()}
    session = MapEditSession(source, styles["Overview"].applied_to(NO_EDITS, circular=True))
    session.apply_style(styles["Grayscale"])
    assert not session.edits.style("role:enzyme").hidden


def test_the_side_panel_is_not_cut_off_by_its_scroll_bar(session, qapp):
    from gui.map_editor_inspector import Inspector

    inspector = Inspector()
    inspector.set_session(session)
    inspector.show()
    # Opened after the panel took its width, and wider than the page was.
    inspector.details_button.setChecked(True)
    for groups in ([], [coding(session)[0]]):
        session.select(groups)
        inspector.resize(inspector.minimumWidth(), 200)
        qapp.processEvents()
        assert inspector.verticalScrollBar().isVisible()
        assert inspector.widget().width() <= inspector.viewport().width()
    inspector.close()


def test_every_change_can_be_undone_and_redone(session):
    group = coding(session)[0]
    session.select([group])
    steps = [
        lambda: session.set_style("Fill", fill="#123456"),
        lambda: session.set_text(group, plain_runs("AmpR")),
        lambda: session.move([group], 10, -20),
        lambda: session.add_note(NoteKind.ARROW),
        lambda: session.set_purpose(Purpose.POSTER),
        lambda: session.set_shown(MapRole.ENZYME, False),
        lambda: session.apply_style(built_in_styles()[0]),
        lambda: session.reset_all(),
    ]
    states = [session.edits]
    for step in steps:
        step()
        assert session.edits != states[-1]
        states.append(session.edits)
    for state in reversed(states[:-1]):
        session.undo_stack.undo()
        assert session.edits == state
    assert session.drawing is session.original()
    for state in states[1:]:
        session.undo_stack.redo()
        assert session.edits == state


def test_changes_in_a_row_are_one_step(session):
    session.select(["title"])
    session.nudge(1, 0)
    session.nudge(1, 0)
    session.nudge(0, 5)
    assert session.undo_stack.count() == 1
    session.nudge(0, -5)
    session.nudge(-2, 0)
    # Back where it was: nothing to undo would be nicer still, but nothing is wrong.
    size = session.drawing.size
    x, y = session.edits.positions["title"]
    original = session.text_rect("title", session.original()).center()
    assert (x * size.width(), y * size.height()) == pytest.approx((original.x(), original.y()))


def test_what_is_outlined_is_what_changes(session):
    first, *others = coding(session)
    session.select([first])
    session.set_style("Fill", fill="#111111")
    session.set_scope(Scope.CLASS)
    assert session.selected_groups() >= {first, *others, "legend:coding"}
    session.set_style("Fill", fill="#222222")
    for group in (first, *others):
        assert element(session.drawing, f"{group}:shape").fill == QColor("#222222")
    session.set_scope(Scope.ROLE)
    session.set_style("Fill", fill="#333333")
    fills = {
        e.fill.name()
        for e in session.drawing.elements
        if e.role is MapRole.FEATURE and part_of(e) == "shape"
    }
    assert fills == {"#333333"}
    # The next pick is about one thing again.
    session.select([others[0] if others else first])
    assert session.scope is Scope.ONE


def test_a_swatch_of_the_legend_stands_for_its_class(session):
    session.select(["legend:coding"])
    session.set_style("Fill", fill="#abcdef")
    assert element(session.drawing, f"{coding(session)[0]}:shape").fill == QColor("#abcdef")


def test_the_look_of_a_selection(session):
    group = coding(session)[0]
    session.select([group])
    look = session.look()
    assert look.fill == element(session.drawing, f"{group}:shape").fill.name()
    assert {"fill", "text", "text_size", "bold"} <= look.has
    assert look.text == session.runs(group)[0].text
    session.select([s.group for s in session.source.subjects(MapRole.FEATURE)])
    assert "fill" in session.look().mixed
    session.select([])
    assert not session.look().has


def test_a_text_set_back_is_no_edit(session):
    runs = session.runs("title")
    session.set_text("title", plain_runs("x"))
    assert session.edits
    session.set_text("title", runs)
    assert not session.edits


def test_aligning_and_distributing(session):
    groups = [e.group for e in session.drawing.elements if e.role is MapRole.ENZYME]
    groups = [g for g in dict.fromkeys(groups) if session.text_rect(g) is not None][:4]
    assert len(groups) >= 3
    session.select(groups)
    session.align(Align.LEFT)
    assert len({round(session.text_rect(g).left(), 3) for g in groups}) == 1
    session.align(Align.RIGHT)
    assert len({round(session.text_rect(g).right(), 3) for g in groups}) == 1
    for index, group in enumerate(groups):
        session.move([group], 0, index * index * 13)
    session.distribute()
    heights = sorted(session.text_rect(g).center().y() for g in groups)
    gaps = [b - a for a, b in itertools.pairwise(heights)]
    assert gaps == pytest.approx([gaps[0]] * len(gaps))


def test_hiding_and_showing_again(session):
    group = coding(session)[0]
    session.select([group])
    session.hide_selected()
    assert session.selection == ()
    assert [s.group for s in session.hidden()] == [group]
    session.show(group)
    assert not session.hidden() and not session.edits
    note = session.add_note(NoteKind.TEXT)
    session.hide_selected()
    assert session.edits.note(note) is None


def test_keeping_only_some_enzymes(session):
    keep = [s.group for s in session.source.subjects(MapRole.ENZYME)[:2]]
    session.select(keep)
    session.keep_only_selected()
    shown = {e.group for e in session.drawing.elements if e.role is MapRole.ENZYME}
    assert shown == set(keep)
    session.set_shown(MapRole.ENZYME, True)
    assert len({e.group for e in session.drawing.elements if e.role is MapRole.ENZYME}) > 2


def test_a_format_is_given_to_another(session):
    first = coding(session)[0]
    other = next(
        s.group for s in session.source.subjects(MapRole.FEATURE) if s.category != "coding"
    )
    session.select([first])
    session.set_style("Look", fill="#0c447c", bold=True, text_size=20)
    style = session.format()
    session.select([other])
    session.apply_format(style)
    assert element(session.drawing, f"{other}:shape").fill == QColor("#0c447c")
    assert session.look().text_size == 20 and session.look().bold is True


def test_text_that_cannot_be_read_is_named_with_a_better_ink(session):
    session.select(["title"])
    session.set_style("Color", text_color="#eeeeee")
    ratio, ink = session.contrast_problem()
    assert ratio < 4.5
    session.set_style("Color", text_color=ink)
    assert session.contrast_problem() is None


def test_edits_follow_the_record(session):
    group = coding(session)[0]
    session.select([group])
    session.set_style("Fill", fill="#123456")
    record = session.source.record
    index = next(i for i, f in enumerate(record.features) if is_displayed(f) and f.type == "CDS")
    without = record.features[:index] + record.features[index + 1 :]
    session.set_source(make_source(dataclasses.replace(record, features=without)))
    assert len(session.missing()) == 1 and session.selection == ()
    session.set_source(make_source(record))
    assert not session.missing()
    assert element(session.drawing, f"{group}:shape").fill == QColor("#123456")


def test_resetting(session):
    note = session.add_note(NoteKind.TEXT, text="mine")
    session.set_style("Color", text_color="#aa0000")
    session.reset_selected()
    assert session.edits.note(note).runs == plain_runs("mine")
    assert not session.edits.styles
    group = coding(session)[0]
    session.select([group])
    session.set_style("Fill", fill="#123456")
    session.move([group], 30, 30)
    session.reset_place()
    assert group not in session.edits.positions
    session.reset_selected()
    assert not session.edits.styles


# -------------------------------------------------------------- files, styles


def test_a_file_of_edits(session, tmp_path):
    session.select(["title"])
    session.set_style("Color", text_color="#aa0000")
    assert session.is_modified
    path = tmp_path / "map.kladosmap"
    write_edits(path, session.file_content())
    session.mark_saved()
    assert not session.is_modified
    content = read_edits(path)
    assert content == EditsFile(
        session.edits, session.source.title, len(session.source.record), True
    )


@pytest.mark.parametrize("text", ["", "[]", "{}", '{"format": "klados-map-edits", "version": 9}'])
def test_a_file_that_is_something_else_is_refused(tmp_path, text):
    path = tmp_path / "map.kladosmap"
    path.write_text(text, encoding="utf-8")
    with pytest.raises(EditsError):
        read_edits(path)


def test_styles_are_kept_and_applied(qapp, tmp_path):
    styles = MapStyles(tmp_path / "Map Styles.json")
    built_in = {style.name for style in styles.built_in()}
    canvas = purpose_canvas(Purpose.ONE_COLUMN, circular=True)
    edits = MapEdits(styles={"class:coding": Style(fill="#0c447c")}, canvas=canvas, max_cuts=1)
    styles.save(MapStyle("Thesis", edits))
    again = MapStyles(tmp_path / "Map Styles.json")
    assert [style.name for style in again.own()] == ["Thesis"]
    linear = again.get("Thesis").applied_to(NO_EDITS, circular=False)
    assert linear.canvas == purpose_canvas(Purpose.ONE_COLUMN, circular=False)
    assert linear.styles == edits.styles and linear.max_cuts == 1
    with pytest.raises(EditsError):
        again.save(MapStyle(next(iter(built_in)), edits))
    again.delete("Thesis")
    assert MapStyles(tmp_path / "Map Styles.json").own() == []


def test_a_damaged_file_of_styles_is_not_overwritten(qapp, tmp_path):
    path = tmp_path / "Map Styles.json"
    path.write_text("{damaged", encoding="utf-8")
    styles = MapStyles(path)
    assert styles.own() == [] and styles.problem()
    with pytest.raises(EditsError):
        styles.save(MapStyle("Thesis", NO_EDITS))
    shared = share(tmp_path, "Talk", NO_EDITS)
    with pytest.raises(EditsError):
        styles.import_file(shared)
    assert path.read_text(encoding="utf-8") == "{damaged"


def share(folder: Path, name: str, edits: MapEdits) -> Path:
    """A file with one style, as a colleague would send it."""
    theirs = MapStyles(folder / f"{name} theirs.json")
    theirs.save(MapStyle(name, edits))
    path = folder / f"{name}{STYLE_SUFFIX}"
    theirs.export(name, path)
    return path


def test_a_style_is_shared_and_imported(qapp, tmp_path):
    edits = MapEdits(styles={"class:coding": Style(fill="#0c447c")}, max_cuts=1)
    shared = share(tmp_path, "Thesis", edits)
    path = tmp_path / "Map Styles.json"
    styles = MapStyles(path)
    assert styles.import_file(shared) == (["Thesis"], [])
    assert styles.get("Thesis").edits == edits and MapStyles(path).is_own("Thesis")
    # The same again is already there, and nothing is written.
    before = path.read_text(encoding="utf-8")
    assert styles.import_file(shared) == ([], ["Thesis"])
    assert path.read_text(encoding="utf-8") == before
    # Another look under a name that is taken comes in with a number, never replacing.
    other = share(tmp_path / "other", "thesis", MapEdits(max_cuts=2))
    assert styles.import_file(other) == (["thesis (2)"], [])
    assert styles.get("Thesis").edits.max_cuts == 1
    # Imported once more, that copy is found under its number.
    assert styles.import_file(other) == ([], ["thesis (2)"])


def test_a_style_keeps_the_font_chosen_unless_it_has_one(qapp):
    canvas = purpose_canvas(Purpose.TWO_COLUMNS, circular=True, font_family="Arial")
    for style in built_in_styles():
        edits = style.applied_to(MapEdits(canvas=canvas), circular=True)
        assert edits.canvas.font_family == "Arial", style.name
    own = MapStyle("Mine", MapEdits(canvas=dataclasses.replace(canvas, font_family="Georgia")))
    assert own.applied_to(MapEdits(canvas=canvas), circular=True).canvas.font_family == "Georgia"


def test_an_own_style_with_the_name_of_a_built_in_one_gets_a_number(qapp, tmp_path):
    path = tmp_path / "Map Styles.json"
    # "Slide (2)" is one of the user's own already: the next free number is 3.
    entries = [
        {"name": "Slide", "edits": {"max_cuts": 1}},
        {"name": "Slide (2)", "edits": {"max_cuts": 3}},
    ]
    data = {"format": "klados-map-styles", "version": 1, "styles": entries}
    path.write_text(json.dumps(data), encoding="utf-8")
    save_map_style("Slide")
    try:
        # Written back at once: read again, nothing moves.
        for _ in range(2):
            styles = MapStyles(path)
            own = [(style.name, style.edits.max_cuts) for style in styles.own()]
            assert own == [("Slide (2)", 3), ("Slide (3)", 1)]
            assert map_style() == "Slide (3)"
        assert "Slide (3)" in path.read_text(encoding="utf-8")
    finally:
        save_map_style("")


def test_styles_changed_outside_are_read_again(qapp, tmp_path):
    path = tmp_path / "Map Styles.json"
    path.write_text("{damaged", encoding="utf-8")
    styles = MapStyles(path)
    assert styles.problem()
    path.unlink()
    styles.reload()
    styles.save(MapStyle("Thesis", NO_EDITS))
    assert MapStyles(path).is_own("Thesis")


def test_imported_names_are_tidy_and_never_those_of_built_in_styles(qapp, tmp_path):
    path = tmp_path / f"several{STYLE_SUFFIX}"
    data = edits_to_data(MapEdits(max_cuts=3))
    names = ["Poster", "  two\nlines ", "", "x" * 200]
    styles = [{"name": name, "edits": data} for name in names]
    content = {"format": "klados-map-styles", "version": 1, "styles": styles}
    path.write_text(json.dumps(content), encoding="utf-8")
    added, present = MapStyles(tmp_path / "Map Styles.json").import_file(path)
    assert added == ["Poster (2)", "two lines", "Imported style", "x" * 80] and not present


def test_only_files_of_styles_are_imported(qapp, tmp_path):
    edits_file = tmp_path / "map.kladosmap"
    write_edits(edits_file, EditsFile(NO_EDITS, "pUC19", 2686, True))
    newer = tmp_path / f"newer{STYLE_SUFFIX}"
    content = {"format": "klados-map-styles", "version": 99, "styles": []}
    newer.write_text(json.dumps(content), encoding="utf-8")
    styles = MapStyles(tmp_path / "Map Styles.json")
    for path in (edits_file, newer):
        with pytest.raises(EditsError):
            styles.import_file(path)
    assert not (tmp_path / "Map Styles.json").exists()


def test_a_renamed_style_stays_the_one_for_new_maps(qapp, tmp_path):
    styles = MapStyles(tmp_path / "Map Styles.json")
    styles.save(MapStyle("Thesis", NO_EDITS))
    styles.save(MapStyle("Talk", NO_EDITS))
    save_map_style("Thesis")
    try:
        assert styles.rename("Thesis", " Lab ") == "Lab" and map_style() == "Lab"
        for taken in ("talk", "Poster", " "):
            with pytest.raises(EditsError):
                styles.rename("Lab", taken)
        with pytest.raises(EditsError):
            styles.rename("Grayscale", "Mine")
        styles.delete("Lab")
        assert map_style() == ""
    finally:
        save_map_style("")


@pytest.mark.parametrize("style", range(len(built_in_styles())))
def test_built_in_styles_keep_labels_readable(qapp, style):
    source = make_source(mode=MapMode.LINEAR)
    session = MapEditSession(source)
    session.apply_style(built_in_styles()[style])
    # A feature across the origin has a shape for each piece; its label sits on one of them.
    shapes: dict[str, list] = {}
    for element in session.drawing.elements:
        if part_of(element) == "shape":
            shapes.setdefault(element.group, []).append(element)
    for text in (e for e in session.drawing.elements if is_text(e)):
        below = QColor("#ffffff")
        for shape in shapes.get(text.group, []):
            if shape.path.contains(text_middle(text)):
                below = shape.fill
        assert contrast_ratio(text.color, below) >= 4.5, text.key


def test_sessions_belong_to_a_file_a_record_and_a_kind_of_map(loaded):
    sessions = MapSessions()
    document = loaded.document
    make = make_source
    one = sessions.get(document, 0, MapMode.CIRCULAR, make)
    assert sessions.get(document, 0, MapMode.CIRCULAR, make) is one
    other = sessions.get(document, 0, MapMode.LINEAR, lambda: make(mode=MapMode.LINEAR))
    assert other is not one
    assert sessions.unsaved(document) == []
    one.select(["title"])
    one.set_style("Bold", bold=False)
    assert sessions.unsaved(document) == [one]


def test_a_map_with_thousands_of_cut_sites_stays_quick(qapp):
    import random
    import time

    from core.model import SequenceRecord, Topology

    bases = "".join(random.Random(1).choices("ACGT", k=200_000))
    record = SequenceRecord(name="big", sequence=bases, topology=Topology.CIRCULAR)
    chosen = [e for e in rebase_enzymes().enzymes if len(e.site) <= 5][:60]
    cuts = tuple(find_cut_sites(bases, chosen, circular=True))
    assert len(cuts) > 10_000
    session = MapEditSession(make_source(record, cuts=cuts))
    session.select([session.source.subjects(MapRole.ENZYME)[0].group])
    # The map is laid out once when the editor opens; what is timed is a change.
    assert session.drawing.elements
    started = time.perf_counter()
    session.set_style("Color", text_color="#aa0000")
    drawn = session.drawing
    taken = time.perf_counter() - started
    assert drawn.elements
    assert taken < 2.0  # about 0.3 s on a laptop; the limit is for slow machines


# -------------------------------------------------------------------- the tab


@pytest.fixture
def editor(loaded, qapp):
    editor = loaded.show_map_editor()
    qapp.processEvents()
    yield editor
    # Tests leave edits behind; closing must not ask whether to save them.
    editor.may_close = lambda: True


def mouse(canvas, kind, point, *, buttons=Qt.MouseButton.LeftButton, modifiers=None):
    """A mouse event at a point in units of the drawing."""
    at = canvas.from_drawing(point)
    modifiers = modifiers or Qt.KeyboardModifier.NoModifier
    button = Qt.MouseButton.NoButton if kind is QEvent.Type.MouseMove else Qt.MouseButton.LeftButton
    event = QMouseEvent(kind, at, canvas.mapToGlobal(at), button, buttons, modifiers)
    QApplication.sendEvent(canvas, event)


def click(canvas, point, **options):
    mouse(canvas, QEvent.Type.MouseButtonPress, point, **options)
    mouse(canvas, QEvent.Type.MouseButtonRelease, point, **options)


def drag(canvas, start, end, **options):
    mouse(canvas, QEvent.Type.MouseButtonPress, start, **options)
    mouse(canvas, QEvent.Type.MouseMove, (start + end) / 2, **options)
    mouse(canvas, QEvent.Type.MouseMove, end, **options)
    canvas.repaint()
    mouse(canvas, QEvent.Type.MouseButtonRelease, end, **options)


ALT = Qt.KeyboardModifier.AltModifier


def a_labelled_feature(session):
    return next(
        s.group
        for s in session.source.subjects(MapRole.FEATURE)
        if session.text_rect(s.group) is not None
    )


def test_the_editor_opens_from_the_menu_as_a_tab_on_the_map_shown(loaded, qapp, tmp_path):
    source, record = loaded.open_files.current, loaded.current_record
    direct, edited = tmp_path / "direct.png", tmp_path / "edited.png"
    loaded.map_view.export(direct)
    assert loaded.edit_map_action.isEnabled()
    loaded.edit_map_action.trigger()
    qapp.processEvents()
    editor = loaded.pages.currentWidget()
    assert isinstance(editor, MapEditorTab) and editor.source is source
    assert editor.title() == "Edit Map · synthetic_circular"
    assert editor.session.source.record is record
    assert editor.export(edited)
    assert direct.read_bytes() == edited.read_bytes()
    # One tab per file: asking again from the file shows it.
    loaded.show_file(source)
    assert loaded.show_map_editor() is editor and loaded.task_tabs == [editor]


def test_without_a_file_there_is_nothing_to_edit(window):
    assert not window.edit_map_action.isEnabled()
    assert window.show_map_editor() is None and not window.task_tabs


def test_the_editor_follows_its_file(loaded, editor, qapp):
    loaded.show_source(editor)
    loaded.selection.select_range(2, 5)
    loaded.delete_selection()
    edited = loaded.current_record
    loaded.set_map_mode(MapMode.LINEAR)
    loaded.show_task(editor)
    qapp.processEvents()
    assert editor.session.source.record is edited
    assert not editor.session.source.is_circular


def test_the_shortcuts_of_the_editor_reach_it(loaded, editor):
    # Qt fires neither of two enabled actions that share a key.
    def keys(actions):
        return {k.toString() for a in actions if a.isEnabled() for k in a.shortcuts()}

    assert keys(editor.actions())
    assert not keys(editor.actions()) & keys(loaded.actions())


def test_clicking_picks_and_dragging_moves_a_label(editor):
    canvas, session = editor.canvas, editor.session
    group = a_labelled_feature(session)
    rect = session.text_rect(group)
    click(canvas, rect.center())
    assert session.selection == (group,)
    assert editor.inspector.pages.currentWidget() is editor.inspector.selection_page
    drag(canvas, rect.center(), rect.center() + QPointF(40, 30), modifiers=ALT)
    moved = session.text_rect(group)
    assert moved.center().x() == pytest.approx(rect.center().x() + 40, abs=0.5)
    assert moved.center().y() == pytest.approx(rect.center().y() + 30, abs=0.5)
    assert session.undo_stack.count() == 1
    editor.undo_action.trigger()
    assert session.text_rect(group) == rect
    click(canvas, QPointF(3, 3))
    assert session.selection == ()
    assert editor.inspector.pages.currentWidget() is editor.inspector.picture_page


def test_shapes_stay_where_they_are(editor):
    canvas, session = editor.canvas, editor.session
    shape = next(e for e in session.drawing.elements if part_of(e) == "shape")
    inside = _inside(shape.path)
    drag(canvas, inside, inside + QPointF(50, 50))
    assert session.selection == (shape.group,) and not session.edits


def _inside(path):
    box = path.boundingRect()
    for row in range(1, 60):
        for column in range(1, 60):
            point = QPointF(
                box.left() + box.width() * column / 60, box.top() + box.height() * row / 60
            )
            if path.contains(point):
                return point
    raise AssertionError("no point inside")


def test_labels_line_up_with_others_while_dragged(editor):
    canvas, session = editor.canvas, editor.session
    group = a_labelled_feature(session)
    rect = session.text_rect(group)
    others = [
        tight_rect(e)
        for e in session.drawing.elements
        if isinstance(e, TextElement) and e.group != group
    ]
    title = session.text_rect("title").center()
    near = QPointF(title.x() + 2 / canvas.zoom, title.y() + 100)
    drag(canvas, rect.center(), near)
    xs = [session.drawing.size.width() / 2]
    xs += [x for r in others for x in (r.left(), r.center().x(), r.right())]
    moved = session.text_rect(group)
    assert (moved.center() - near).manhattanLength() > 0.1
    mine = (moved.left(), moved.center().x(), moved.right())
    assert min(abs(m - x) for m in mine for x in xs) < 0.6


def test_a_rubber_band_picks_what_is_inside(editor):
    canvas, session = editor.canvas, editor.session
    size = session.drawing.size
    drag(canvas, QPointF(1, 1), QPointF(size.width() - 1, size.height() - 1))
    assert len(session.selection) > 10
    click(canvas, QPointF(3, 3))
    first, second = list(dict.fromkeys(e.group for e in session.drawing.elements if is_text(e)))[:2]
    click(canvas, session.text_rect(first).center())
    click(canvas, session.text_rect(second).center(), modifiers=Qt.KeyboardModifier.ControlModifier)
    assert set(session.selection) == {first, second}


def test_a_label_is_renamed_in_the_picture(editor, qapp):
    canvas, session = editor.canvas, editor.session
    group = a_labelled_feature(session)
    mouse(canvas, QEvent.Type.MouseButtonDblClick, session.text_rect(group).center())
    field = canvas.text_editor
    assert field is not None and field.runs() == session.runs(group)
    QTest.keyClicks(field, "AmpR")
    QTest.keyClick(field, Qt.Key.Key_Return)
    assert canvas.text_editor is None
    assert session.runs(group) == plain_runs("AmpR")
    canvas.edit_text(group)
    QTest.keyClicks(canvas.text_editor, "something else")
    QTest.keyClick(canvas.text_editor, Qt.Key.Key_Escape)
    assert session.runs(group) == plain_runs("AmpR")


def test_the_keyboard_alone_is_enough(editor):
    canvas, session = editor.canvas, editor.session
    canvas.setFocus()
    QTest.keyClick(canvas, Qt.Key.Key_Tab)
    assert len(session.selection) == 1
    group = a_labelled_feature(session)
    session.select([group])
    before = session.text_rect(group).center()
    QTest.keyClick(canvas, Qt.Key.Key_Right)
    QTest.keyClick(canvas, Qt.Key.Key_Down, Qt.KeyboardModifier.ShiftModifier)
    after = session.text_rect(group).center()
    assert (after.x() - before.x(), after.y() - before.y()) == pytest.approx((1, 10))
    QTest.keyClick(canvas, Qt.Key.Key_F2)
    assert canvas.text_editor is not None
    canvas.finish_text(False)
    QTest.keyClick(canvas, Qt.Key.Key_Delete)
    assert [s.group for s in session.hidden()] == [group]
    QTest.keyClick(canvas, Qt.Key.Key_Escape)
    assert session.selection == ()


def test_adding_a_text_an_arrow_and_a_frame(editor):
    canvas, session = editor.canvas, editor.session
    editor.text_action.trigger()
    QTest.keyClicks(canvas.text_editor, "insert")
    QTest.keyClick(canvas.text_editor, Qt.Key.Key_Return)
    editor.arrow_action.trigger()
    editor.frame_action.trigger()
    kinds = [note.kind for note in session.edits.notes]
    assert kinds == [NoteKind.TEXT, NoteKind.ARROW, NoteKind.FRAME]
    assert session.edits.notes[0].runs == plain_runs("insert")
    frame = session.edits.notes[2]
    corner = canvas._handles()[1]
    drag(canvas, corner, corner + QPointF(30, 20))
    grown = session.edits.note(frame.group)
    size = session.drawing.size
    assert grown.start == frame.start
    assert (grown.end[0] - frame.end[0]) * size.width() == pytest.approx(30, abs=1)
    session.select([session.edits.notes[1].group])
    assert not editor.inspector.head_box.isHidden()
    editor.inspector.head_box.click()
    assert session.edits.notes[1].head is False


def test_an_added_text_without_letters_is_none(editor):
    editor.text_action.trigger()
    field = editor.canvas.text_editor
    field.clear()
    QTest.keyClick(field, Qt.Key.Key_Return)
    assert editor.session.edits.notes == ()


def test_the_panel_changes_what_is_selected(editor):
    session, panel = editor.session, editor.inspector
    group = coding(session)[0]
    session.select([group])
    panel.fill_grid.picked.emit("#0c447c")
    assert element(session.drawing, f"{group}:shape").fill == QColor("#0c447c")
    panel.scope_button(Scope.CLASS).click()
    panel.fill_grid.picked.emit("#aa0000")
    assert session.edits.style("class:coding").fill == "#aa0000"
    panel.scope_button(Scope.ONE).click()
    panel.width_spin.setValue(4.0)
    assert element(session.drawing, f"{group}:shape").stroke_width == pytest.approx(4)
    # No width is no line, not the hairline Qt would draw, and can be taken back.
    panel.width_spin.setValue(0.0)
    assert element(session.drawing, f"{group}:shape").stroke is None
    assert not panel.line_row.isHidden()
    panel.width_spin.setValue(4.0)
    panel.dash_combo.setCurrentIndex(panel.dash_combo.findData(Dash.DASHED))
    panel.dash_combo.activated.emit(panel.dash_combo.currentIndex())
    assert element(session.drawing, f"{group}:shape").stroke_style is Qt.PenStyle.DashLine
    panel.reset_button.click()
    assert f"group:{group}" not in session.edits.styles


def test_sizes_are_shown_in_points_on_paper(editor):
    session, panel = editor.session, editor.inspector
    session.set_purpose(Purpose.ONE_COLUMN)
    session.select(["title"] if session.text_rect("title") is not None else ["length"])
    assert panel.size_spin.value() == pytest.approx(6.0)
    panel.size_spin.setValue(12.0)
    assert session.look().text_size == 26
    assert panel.size_spin.value() == pytest.approx(12.0)


def test_parts_of_a_text_are_made_italic_or_raised(editor):
    session, panel = editor.session, editor.inspector
    group = a_labelled_feature(session)
    session.select([group])
    panel.text_edit.selectAll()
    panel.text_edit.insertPlainText("blaR")
    cursor = panel.text_edit.textCursor()
    cursor.setPosition(0)
    cursor.setPosition(3, cursor.MoveMode.KeepAnchor)
    panel.text_edit.setTextCursor(cursor)
    panel.italic_button.click()
    cursor.setPosition(3)
    cursor.setPosition(4, cursor.MoveMode.KeepAnchor)
    panel.text_edit.setTextCursor(cursor)
    panel.raised_button.click()
    assert session.runs(group) == (
        Run("bla", italic=True),
        Run("R", script=Script.SUPER),
    )
    # Without marked letters the buttons are about the whole text.
    cursor.clearSelection()
    panel.text_edit.setTextCursor(cursor)
    panel.bold_button.click()
    assert session.edits.style(f"group:{group}").bold is True


def test_a_line_of_text_keeps_its_runs(qapp):
    field = RunEdit()
    runs = (Run("a", bold=True), Run("b", italic=True), Run(SYMBOLS[:3], script=Script.SUB))
    field.set_runs(runs)
    assert field.runs() == runs


def choose(combo, data) -> None:
    """Pick an entry of a combo box as a user does."""
    combo.setCurrentIndex(combo.findData(data))
    combo.activated.emit(combo.currentIndex())


def test_the_panel_of_the_picture(editor):
    session, panel = editor.session, editor.inspector
    choose(panel.purpose_combo, Purpose.SLIDE)
    assert session.purpose() is Purpose.SLIDE
    assert session.edits.canvas.background == TRANSPARENT
    panel.paper_width_spin.setValue(200.0)
    assert session.canvas().width == pytest.approx(200 / 25.4 * 72)
    assert session.purpose() is None
    assert panel.purpose_combo.currentText() == "Custom size"
    panel.role_box(MapRole.LEGEND).click()
    assert not session.is_shown(MapRole.LEGEND)
    choose(panel.purpose_combo, Purpose.EXPORT)
    assert session.edits.canvas == Canvas()


def test_a_hidden_thing_is_found_again(editor):
    session, panel = editor.session, editor.inspector
    group = coding(session)[0]
    session.select([group])
    panel.hide_button.click()
    assert not panel.hidden_row.isHidden()
    panel._fill_hidden_menu()
    panel.hidden_menu.actions()[0].trigger()
    assert not session.hidden() and panel.hidden_row.isHidden()


def test_a_format_is_copied_with_the_window(editor):
    session = editor.session
    first, *_ = coding(session)
    other = next(
        s.group for s in session.source.subjects(MapRole.FEATURE) if s.category != "coding"
    )
    session.select([first])
    session.set_style("Color", fill="#0c447c")
    assert not editor.paste_format_action.isEnabled()
    editor.copy_format_action.trigger()
    session.select([other])
    editor.paste_format_action.trigger()
    assert element(session.drawing, f"{other}:shape").fill == QColor("#0c447c")


def test_a_view_is_never_what_is_exported(editor, tmp_path):
    before, after = tmp_path / "before.png", tmp_path / "after.png"
    editor.export(before)
    for preview in Preview:
        editor.set_preview(preview)
        editor.canvas.repaint()
    editor.set_preview(Preview.GRAYSCALE)
    editor.export(after)
    assert before.read_bytes() == after.read_bytes()


def test_the_simulations_change_colours_but_not_grays(qapp):
    image = QImage(8, 8, QImage.Format.Format_ARGB32_Premultiplied)
    image.fill(QColor("#808080"))
    for preview in Preview:
        color = simulated(image, preview).pixelColor(3, 3)
        assert max(abs(c - 128) for c in (color.red(), color.green(), color.blue())) <= 1
    image.fill(QColor("#ff0000"))
    gray = simulated(image, Preview.GRAYSCALE).pixelColor(3, 3)
    assert gray.red() == gray.green() == gray.blue()
    seen = simulated(image, Preview.DEUTERANOPIA).pixelColor(3, 3)
    assert seen != QColor("#ff0000")


def test_copying_the_picture(editor):
    editor.session.set_purpose(Purpose.SLIDE)
    editor.copy_action.trigger()
    image = QGuiApplication.clipboard().image()
    assert not image.isNull() and image.width() == editor.picture().width()


def test_each_file_has_its_own_editor_that_keeps_its_maps(loaded, editor, qapp):
    first = editor.session
    first.select([coding(first)[0]])
    first.set_style("Color", fill="#0c447c")
    loaded.load_file(REFERENCE / "pUC19_L09137.2.gb")
    other = loaded.show_map_editor()
    qapp.processEvents()
    assert other is not editor and not other.session.edits
    loaded.show_task(editor)
    qapp.processEvents()
    assert editor.session is first and first.edits
    loaded.show_source(editor)
    loaded.set_map_mode(MapMode.LINEAR)
    loaded.set_map_mode(MapMode.CIRCULAR)
    loaded.show_task(editor)
    qapp.processEvents()
    assert editor.session is first


def test_the_editor_follows_changes_of_the_record(loaded, editor, qapp):
    session = editor.session
    record = session.source.record
    index = next(i for i, f in enumerate(record.features) if f.type == "CDS")
    group = coding(session)[0]
    session.select([group])
    session.set_style("Color", fill="#0c447c")
    loaded.show_source(editor)
    loaded.delete_feature(index)
    edited = loaded.current_record
    loaded.show_task(editor)
    qapp.processEvents()
    assert editor.session is session
    assert session.source.record is edited
    assert session.missing() and not editor.inspector.missing_label.isHidden()
    loaded.show_source(editor)
    loaded.undo_action.trigger()
    loaded.show_task(editor)
    qapp.processEvents()
    assert not session.missing()
    assert element(session.drawing, f"{group}:shape").fill == QColor("#0c447c")


def test_editing_the_picture_leaves_the_file_alone(loaded, editor):
    session = editor.session
    record = session.source.record
    session.select([coding(session)[0]])
    session.set_style("Color", fill="#0c447c")
    session.hide_selected()
    session.add_note(NoteKind.TEXT)
    loaded.show_source(editor)
    assert loaded.current_record is record and not loaded.document.is_modified
    assert not loaded.undo_action.isEnabled()


def test_edits_are_saved_next_to_the_picture_and_opened_again(editor, tmp_path, qapp):
    session = editor.session
    assert editor.save_next_button.isHidden()
    session.select([coding(session)[0]])
    session.set_style("Color", fill="#0c447c")
    editor.export(tmp_path / "map.png")
    assert not editor.save_next_button.isHidden()
    editor.save_next_button.click()
    assert (tmp_path / "map.kladosmap").exists() and not session.is_modified
    edits = session.edits
    session.reset_all()
    assert editor.open_edits(tmp_path / "map.kladosmap")
    assert session.edits == edits
    editor.undo_action.trigger()
    assert not session.edits


def test_a_file_that_cannot_be_opened_is_reported(editor, tmp_path, monkeypatch):
    seen = []
    monkeypatch.setattr(QMessageBox, "critical", lambda *args: seen.append(args[2]))
    path = tmp_path / "x.kladosmap"
    path.write_text("no", encoding="utf-8")
    assert not editor.open_edits(path)
    assert not editor.export(tmp_path / "missing" / "x.png")
    assert len(seen) == 2 and not editor.session.edits


@pytest.mark.parametrize(
    ("answer", "closes"),
    [
        (QMessageBox.StandardButton.Discard, True),
        (QMessageBox.StandardButton.Cancel, False),
    ],
)
def test_closing_an_edited_map_asks(loaded, editor, monkeypatch, answer, closes):
    asked = []
    monkeypatch.setattr(
        QMessageBox, "question", lambda *args, **kwargs: asked.append(args) or answer
    )
    editor.session.select(["backbone"])
    editor.session.set_style("Line", line="#ff0000")
    assert loaded.close_task(editor) is closes
    assert len(asked) == 1
    assert (editor in loaded.task_tabs) is not closes


def test_closing_its_file_keeps_the_tab_and_the_edits(loaded, editor, qapp, monkeypatch, tmp_path):
    monkeypatch.setattr(
        QMessageBox, "question", lambda *args, **kwargs: pytest.fail("asked for nothing")
    )
    editor.session.select(["backbone"])
    editor.session.set_style("Line", line="#ff0000")
    assert loaded.close_file(editor.source)
    qapp.sendPostedEvents(None, QEvent.Type.DeferredDelete)  # the file's document is gone
    loaded.show_task(editor)
    qapp.processEvents()
    assert editor in loaded.task_tabs and editor.notice.isVisibleTo(editor)
    assert editor.session.is_modified and not editor.may_close()
    assert editor.export(tmp_path / "after.png")


@pytest.fixture
def two_edited_maps(loaded, editor, qapp):
    """The editor with the circular and the linear map of its file edited, the file closed."""
    for mode in (MapMode.LINEAR, None):
        editor.session.select(["backbone"])
        editor.session.set_style("Line", line="#ff0000")
        if mode is not None:
            loaded.show_source(editor)
            loaded.set_map_mode(mode)
            loaded.show_task(editor)
            qapp.processEvents()
    assert len(editor.sessions.unsaved(editor.source.document)) == 2
    assert loaded.close_file(editor.source)
    qapp.sendPostedEvents(None, QEvent.Type.DeferredDelete)
    return editor


def test_closing_the_tab_offers_to_save_each_edited_map(
    loaded, two_edited_maps, monkeypatch, tmp_path
):
    editor = two_edited_maps
    asked, chosen = [], iter(tmp_path / f"{n}.kladosmap" for n in range(2))
    monkeypatch.setattr(
        QMessageBox,
        "question",
        lambda *args, **kwargs: asked.append(args) or QMessageBox.StandardButton.Save,
    )
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: (str(next(chosen)), ""))
    assert loaded.close_task(editor)
    assert len(asked) == 2
    assert all(read_edits(tmp_path / f"{n}.kladosmap").edits for n in range(2))


def test_cancel_keeps_the_tab_also_when_quitting(loaded, two_edited_maps, monkeypatch):
    editor = two_edited_maps
    asked = []
    monkeypatch.setattr(
        QMessageBox,
        "question",
        lambda *args, **kwargs: asked.append(args) or QMessageBox.StandardButton.Cancel,
    )
    assert not loaded.close_task(editor)
    assert not loaded.close()
    assert len(asked) == 2 and editor in loaded.task_tabs


def test_cancelling_the_save_dialog_keeps_the_tab(loaded, two_edited_maps, monkeypatch):
    editor = two_edited_maps
    monkeypatch.setattr(
        QMessageBox, "question", lambda *args, **kwargs: QMessageBox.StandardButton.Save
    )
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *args, **kwargs: ("", ""))
    assert not loaded.close_task(editor)
    assert editor in loaded.task_tabs and not editor.may_close()


def test_closing_without_edits_asks_nothing(loaded, editor, monkeypatch):
    monkeypatch.setattr(
        QMessageBox, "question", lambda *args, **kwargs: pytest.fail("asked for nothing")
    )
    assert loaded.close_file(editor.source)
    assert loaded.close_task(editor)


def test_a_style_for_new_maps(loaded, qapp, tmp_path):
    from gui.settings import save_map_style

    save_map_style(built_in_styles()[0].name)
    editor = loaded.show_map_editor()
    qapp.processEvents()
    assert editor.session.edits.styles and not editor.session.is_modified
    editor._fill_style_menu()
    save_map_style("")


def test_a_style_is_saved_from_the_edits(editor, tmp_path):
    editor.styles.set_path(tmp_path / "Map Styles.json")
    session = editor.session
    session.select([coding(session)[0]])
    session.set_scope(Scope.CLASS)
    session.set_style("Color", fill="#0c447c")
    assert editor.save_style("Thesis")
    session.reset_all()
    session.apply_style(editor.styles.get("Thesis"))
    assert session.edits.style("class:coding").fill == "#0c447c"


def test_every_editor_and_the_manage_tab_share_the_styles(loaded, editor):
    # Each with a list of its own wrote back a stale list and lost the styles of others.
    assert editor.styles is loaded.map_styles
    assert any(e.action is loaded.map_styles_action for e in loaded.commands.entries())
    loaded.map_styles_action.trigger()
    assert loaded.task_tabs[-1].stack.currentWidget().windowTitle() == "Map Styles"


def test_the_page_of_map_styles(loaded, qapp, tmp_path, monkeypatch):
    loaded.map_styles.set_path(tmp_path / "Map Styles.json")
    loaded.map_styles.save(MapStyle("Thesis", NO_EDITS))
    page = loaded.show_manage("map_styles")
    try:
        assert page.current_name() == "Thesis" and page.export_button.isEnabled()
        page.new_maps_box.click()
        assert map_style() == "Thesis"
        monkeypatch.setattr(QInputDialog, "getText", lambda *a, **k: ("Lab", True))
        page._rename()
        assert map_style() == "Lab" and page.new_maps_box.isChecked()
        page.select_data("Poster")
        assert not page.delete_button.isEnabled() and not page.new_maps_box.isChecked()
        shared = share(tmp_path, "Talk", MapEdits(max_cuts=2))
        monkeypatch.setattr(QFileDialog, "getOpenFileName", lambda *a, **k: (str(shared), ""))
        page._import()
        assert page.current_name() == "Talk" and "Talk" in page.message.text()
        monkeypatch.setattr(
            QFileDialog, "getSaveFileName", lambda *a, **k: (str(tmp_path / "out"), "")
        )
        page._export()
        assert MapStyles(tmp_path / "again.json").import_file(tmp_path / "out.kladosstyle")
    finally:
        save_map_style("")


def test_styles_are_imported_in_the_editor(editor, tmp_path, monkeypatch):
    editor.styles.set_path(tmp_path / "Map Styles.json")
    shared = share(tmp_path, "Talk", NO_EDITS)
    monkeypatch.setattr(QFileDialog, "getOpenFileName", lambda *a, **k: (str(shared), ""))
    editor._import_styles()
    assert editor.styles.is_own("Talk") and "Talk" in editor.hint_label.text()
    editor._fill_style_menu()
    texts = [action.text() for action in editor.style_menu.actions()]
    assert "Talk" in texts and "Manage Styles..." in texts


def test_lines_of_a_feature_fold_away(editor):
    session, panel = editor.session, editor.inspector
    panel.lines_button.setChecked(False)
    session.select([coding(session)[0]])
    assert not panel.lines_button.isHidden() and panel.lines_box.isHidden()
    panel.lines_button.setChecked(True)
    assert not panel.lines_box.isHidden()
    panel.lines_button.setChecked(False)
    # The line of the backbone is the thing itself.
    session.select(["backbone"])
    assert panel.lines_button.isHidden() and not panel.lines_box.isHidden()
    cuts = [s.group for s in session.source.subjects(MapRole.ENZYME)]
    session.select(cuts[:2])
    assert not panel.align_button.isHidden() and not panel.distribute_action.isEnabled()
    session.select(cuts[:3])
    assert panel.distribute_action.isEnabled()


def test_everything_in_the_panel_fits_its_width(editor, qapp):
    session, panel = editor.session, editor.inspector
    panel.details_button.setChecked(True)
    panel.lines_button.setChecked(True)
    cuts = tuple(s.group for s in session.source.subjects(MapRole.ENZYME))
    for group in [(), (coding(session)[0],), ("title",), ("backbone",), cuts[:1], cuts]:
        session.select(group)
        qapp.processEvents()
        page = panel.pages.currentWidget()
        assert page.minimumSizeHint().width() <= panel.viewport().width(), group
