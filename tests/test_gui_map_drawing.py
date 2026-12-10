"""The finished map: what its elements are called, what they carry, and that the screen,
the export and the print paint the same ones."""

from __future__ import annotations

import dataclasses
import math
from collections import Counter
from itertools import combinations
from pathlib import Path

import pytest
from PySide6.QtCore import QPoint, QPointF, QRectF, QSizeF
from PySide6.QtGui import QColor, QFont, QFontMetricsF, QImage, QPainter, QPainterPath
from PySide6.QtPrintSupport import QPrinter

from core.analysis import rebase_enzymes
from core.analysis.orf import Orf, OrfSettings, find_orfs
from core.analysis.primer import find_binding_sites
from core.analysis.restriction import find_cut_sites
from core.io import read_file
from core.model import (
    Feature,
    Location,
    Qualifier,
    Segment,
    SequenceRecord,
    Strand,
    Topology,
)
from gui import map_view
from gui.feature_style import FeatureClass, Theme, feature_class, ink_on
from gui.map_drawing import (
    ArcTextElement,
    LineElement,
    MapDrawing,
    MapRole,
    PathElement,
    TextElement,
    paint_drawing,
)
from gui.map_layout import VAGUE_TYPES
from gui.map_view import MapMode, MapWidget, export_map, map_drawing, print_map
from gui.primer_style import PrimerSite
from gui.selection import Selection


@pytest.fixture(scope="module", autouse=True)
def _app():
    from PySide6.QtWidgets import QApplication

    return QApplication.instance() or QApplication([])


def feature(kind: str, label: str, *parts: tuple[int, int], reverse: bool = False) -> Feature:
    strand = Strand.REVERSE if reverse else Strand.FORWARD
    segments = tuple(Segment(start, end, strand) for start, end in parts)
    return Feature(kind, Location(segments), (Qualifier("label", label),))


@pytest.fixture(scope="module")
def pbr322(reference_dir: Path) -> SequenceRecord:
    return read_file(reference_dir / "pBR322_J01749.1.gb").records[0]


@pytest.fixture(scope="module")
def cuts(pbr322: SequenceRecord) -> tuple:
    names = ("EcoRI", "BamHI", "HindIII", "BclI", "MboI", "PstI")
    enzymes = [rebase_enzymes().get(name) for name in names]
    return tuple(
        find_cut_sites(pbr322.sequence, enzymes, circular=True, methylation=("Dam", "Dcm"))
    )


@pytest.fixture(scope="module")
def orfs(pbr322: SequenceRecord) -> tuple[Orf, ...]:
    return tuple(find_orfs(pbr322.sequence, True, min_codons=OrfSettings().min_codons))


@pytest.fixture(scope="module")
def primer_sites(pbr322: SequenceRecord) -> tuple[PrimerSite, ...]:
    sequence = pbr322.sequence
    primers = (sequence[100:125], sequence[-12:] + sequence[:12])  # one over the origin
    return tuple(
        PrimerSite(f"p{index}", site, 60.0, index)
        for index, primer in enumerate(primers)
        for site in find_binding_sites(sequence, primer, circular=True)
    )


@pytest.fixture(params=list(MapMode), ids=lambda mode: mode.value)
def drawing(request, pbr322, cuts, orfs, primer_sites) -> MapDrawing:
    return map_drawing(pbr322, request.param, QFont(), cuts, orfs, primer_sites)


def by_key(drawing: MapDrawing) -> dict:
    return {element.key: element for element in drawing.elements}


def image_of(drawing: MapDrawing) -> QImage:
    image = QImage(drawing.size.toSize(), QImage.Format.Format_ARGB32_Premultiplied)
    image.fill(drawing.background)
    painter = QPainter(image)
    paint_drawing(painter, drawing)
    painter.end()
    return image


def colours_in(image: QImage, rect: QRectF) -> Counter:
    area = rect.toAlignedRect()
    return Counter(
        image.pixelColor(x, y).name()
        for x in range(area.left(), area.right() + 1)
        for y in range(area.top(), area.bottom() + 1)
    )


# ------------------------------------------------------------------ keys and groups


def test_keys_are_unique_and_begin_with_their_group(drawing: MapDrawing) -> None:
    keys = [element.key for element in drawing.elements]
    assert len(keys) == len(set(keys))
    for element in drawing.elements:
        assert element.key == element.group or element.key.startswith(f"{element.group}:")


def test_a_group_holds_the_parts_of_one_thing(drawing: MapDrawing, pbr322, cuts) -> None:
    roles: dict[str, set[MapRole]] = {}
    for element in drawing.elements:
        roles.setdefault(element.group, set()).add(element.role)
    assert all(len(found) == 1 for found in roles.values())

    elements = by_key(drawing)
    index = next(i for i, f in enumerate(pbr322.features) if f.type == "CDS")
    assert elements[f"feature:{index}:shape"].role is MapRole.FEATURE
    ecori = next(cut for cut in cuts if cut.enzyme.name == "EcoRI")
    group = f"cut:EcoRI:{ecori.top}"
    assert isinstance(elements[f"{group}:mark"], LineElement)
    label = elements[f"{group}:label"]
    assert isinstance(label, TextElement)
    assert label.text == f"EcoRI ({ecori.top})"
    assert label.role is MapRole.ENZYME
    assert isinstance(elements[f"{group}:leader"], LineElement)


def test_every_part_of_the_map_is_there(drawing: MapDrawing, cuts, orfs, primer_sites) -> None:
    elements = by_key(drawing)
    assert elements["backbone"].role is MapRole.BACKBONE
    assert elements["title"].text == "SYNPBR322"
    assert elements["length"].role is MapRole.TITLE
    assert elements["tick:1:mark"].role is MapRole.SCALE
    assert elements["tick:1000:number"].text == "1000"
    assert elements["orf:0:line"].role is MapRole.ORF
    assert elements["legend:coding:swatch"].role is MapRole.LEGEND
    assert elements["legend:coding:label"].text == "Coding"
    for index in range(len(primer_sites)):
        assert elements[f"primer:{index}:shaft"].role is MapRole.PRIMER
        assert elements[f"primer:{index}:head"].group == f"primer:{index}"
    # A mark per cut, whether its label found room or not.
    marks = [k for k, e in elements.items() if e.role is MapRole.ENZYME and k.endswith(":mark")]
    assert len(marks) == len(cuts)
    assert not any(element.role is MapRole.SELECTION for element in drawing.elements)


def test_the_keys_do_not_depend_on_what_is_drawn_with_it(pbr322, cuts, orfs) -> None:
    """What an editor remembers about a feature still finds it when the ORFs go."""
    for mode in MapMode:
        bare = {e.key for e in map_drawing(pbr322, mode, QFont()).elements}
        full = {e.key for e in map_drawing(pbr322, mode, QFont(), cuts, orfs).elements}
        shapes = {key for key in bare if key.endswith(":shape")}
        assert shapes and shapes == {key for key in full if key.endswith(":shape")}


def test_two_cuts_of_one_enzyme_at_one_base_have_keys_of_their_own(pbr322, cuts) -> None:
    twice = (cuts[0], cuts[0], cuts[1])
    for mode in MapMode:
        elements = by_key(map_drawing(pbr322, mode, QFont(), twice))
        group = f"cut:{cuts[0].enzyme.name}:{cuts[0].top}"
        assert elements[f"{group}:mark"].group == group
        assert elements[f"{group}:2:mark"].group == f"{group}:2"


def test_a_feature_over_the_origin_is_one_group() -> None:
    record = SequenceRecord(
        "ring",
        "ACGT" * 250,
        Topology.CIRCULAR,
        features=(
            feature("CDS", "over the origin", (900, 1000), (0, 150)),
            feature("CDS", "joined", (300, 400), (500, 600)),
        ),
    )
    linear = by_key(map_drawing(record, MapMode.LINEAR, QFont()))
    shapes = [linear["feature:0:shape"], linear["feature:0:shape:2"]]
    assert {shape.group for shape in shapes} == {"feature:0"}
    assert isinstance(linear["feature:1:connector"], PathElement)
    circular = by_key(map_drawing(record, MapMode.CIRCULAR, QFont()))
    assert "feature:0:shape:2" not in circular
    assert circular["feature:1:connector"].group == "feature:1"
    for elements in (linear, circular):
        assert elements["feature:0:label"].text == "over the origin"


# ------------------------------------------------------------------ what they carry


def test_elements_are_painted_with_what_they_carry(drawing: MapDrawing, pbr322) -> None:
    """Changing an element with ``dataclasses.replace`` changes the picture."""
    index = max(
        (i for i, f in enumerate(pbr322.features) if f.type == "CDS"),
        key=lambda i: pbr322.features[i].location.length,
    )
    shape = by_key(drawing)[f"feature:{index}:shape"]
    area = shape.path.boundingRect()
    assert shape.fill == Theme.for_export().fill(feature_class("CDS"))
    pink = QColor("#ff00fe")
    assert pink.name() not in colours_in(image_of(drawing), area)
    changed = dataclasses.replace(
        drawing,
        elements=tuple(
            dataclasses.replace(e, fill=pink) if e.key == shape.key else e for e in drawing.elements
        ),
    )
    assert colours_in(image_of(changed), area)[pink.name()] > 20


def test_a_leader_ends_at_its_label(drawing: MapDrawing) -> None:
    """Leaders are elements of their own, so a label can be moved and its line redrawn."""
    elements = by_key(drawing)
    leaders = [key for key in elements if key.endswith(":leader")]
    assert leaders
    for key in leaders:
        label = elements[f"{elements[key].group}:label"]
        rect = label.rect.adjusted(-6, -4, 6, 4)
        assert rect.contains(elements[key].line.p2())


def test_painting_order_is_the_order_of_the_elements() -> None:
    square = QPainterPath()
    square.addRect(QRectF(2, 2, 16, 16))
    below = PathElement("a", MapRole.FEATURE, "a", square, QColor("#ff0000"))
    above = PathElement("b", MapRole.FEATURE, "b", square, QColor("#0000ff"))
    size = QRectF(0, 0, 20, 20).size()
    for elements, expected in (((below, above), "#0000ff"), ((above, below), "#ff0000")):
        image = image_of(MapDrawing(size, QColor("#ffffff"), elements))
        assert image.pixelColor(10, 10).name() == expected
        assert image.pixelColor(0, 0).name() == "#ffffff"


def test_pen_and_brush_do_not_leak_from_one_element_to_the_next() -> None:
    left, right = QPainterPath(), QPainterPath()
    left.addRect(QRectF(2, 2, 16, 16))
    right.addRect(QRectF(22, 2, 16, 16))
    elements = (
        PathElement("a", MapRole.FEATURE, "a", left, QColor("#00ff00"), QColor("#000000"), 2.0),
        PathElement("b", MapRole.FEATURE, "b", right, None, QColor("#ff0000"), 2.0),
        PathElement("c", MapRole.FEATURE, "c", left, QColor("#0000ff")),
    )
    size = QRectF(0, 0, 40, 20).size()
    image = image_of(MapDrawing(size, QColor("#ffffff"), elements))
    assert image.pixelColor(30, 10).name() == "#ffffff"  # outlined only
    assert image.pixelColor(22, 10).name() == "#ff0000"
    assert image.pixelColor(10, 10).name() == "#0000ff"
    assert image.pixelColor(1, 10).name() == "#000000"  # filled only: the old outline stays


# ------------------------------------------------------------------ how a map looks


def ring(*features: Feature, length: int = 4000) -> SequenceRecord:
    return SequenceRecord("ring", "ACGT" * (length // 4), Topology.CIRCULAR, features=features)


def test_the_name_of_a_long_feature_runs_along_its_arc() -> None:
    record = ring(
        feature("CDS", "long", (100, 1500)),
        feature("CDS", "other way", (1700, 2500), reverse=True),
        feature("promoter", "short", (3000, 3020)),
    )
    elements = by_key(map_drawing(record, MapMode.CIRCULAR, QFont()))
    for index, begin, end in ((0, 100, 1500), (1, 1700, 2500)):
        label = elements[f"feature:{index}:label"]
        assert isinstance(label, ArcTextElement)
        assert f"feature:{index}:leader" not in elements
        # along the middle of the feature, shifted away from the head by a little
        middle = 360 * (begin + end) / 2 / 4000
        assert abs(label.angle - middle) < 5
        assert (label.angle < middle) == (index == 0)
    label = elements["feature:2:label"]
    assert isinstance(label, TextElement) and label.text == "short"
    assert elements["feature:2:stem"].line.p2() == elements["feature:2:leader"].line.p1()


def test_the_name_of_a_feature_on_both_strands_sits_in_the_middle_of_its_arc() -> None:
    # Its strand is None, so it has no head and its name is not shifted away from one.
    mixed = Feature(
        "misc_feature",
        Location((Segment(100, 1500, Strand.FORWARD), Segment(1600, 1700, Strand.REVERSE))),
        (Qualifier("label", "both strands"),),
    )
    assert mixed.location.strand is None
    elements = by_key(map_drawing(ring(mixed), MapMode.CIRCULAR, QFont()))
    label = elements["feature:0:label"]
    assert isinstance(label, ArcTextElement)
    assert abs(label.angle - 360 * 800 / 4000) < 1e-9


def test_a_name_on_a_feature_fits_on_it_in_bold_too(pbr322) -> None:
    for mode in MapMode:
        drawing = map_drawing(pbr322, mode, QFont())
        elements = by_key(drawing)
        inside = [
            e
            for e in drawing.elements
            if e.role is MapRole.FEATURE
            and e.key.endswith(":label")
            and f"{e.group}:leader" not in elements
        ]
        assert inside
        for label in inside:
            bold = QFont(label.font)
            bold.setBold(True)
            width = QFontMetricsF(bold).horizontalAdvance(label.text)
            area = elements[f"{label.group}:shape"].path.boundingRect()
            # the bounding box of an arc is shorter than the arc: 1.6 is a half circle
            assert width < 1.6 * max(area.width(), area.height())


def test_text_along_an_arc_is_centred_and_never_upside_down() -> None:
    font = QFont()
    font.setPixelSize(20)
    for angle in (0, 90, 180, 300):
        element = ArcTextElement(
            "t", MapRole.FEATURE, "t", "I.", QPointF(100, 100), 70, angle, font, QColor("#000000")
        )
        image = image_of(MapDrawing(QSizeF(200, 200), QColor("#ffffff"), (element,)))
        dark = [
            (x, y)
            for x in range(200)
            for y in range(200)
            if image.pixelColor(x, y).lightness() < 128
        ]
        assert dark
        # within the height of a line of the radius
        for x, y in dark:
            assert 55 < math.hypot(x - 100, y - 100) < 85
        if angle in (0, 180):
            # "I" is taller than ".": it stands at the left on both halves of the circle.
            # Halves, not single columns: the stem of a serif "I" (Verdana, Courier New)
            # does not start at the left edge of the letter.
            columns = Counter(x for x, _ in dark)
            middle = (min(columns) + max(columns)) / 2
            left = sum(count for x, count in columns.items() if x < middle)
            right = sum(count for x, count in columns.items() if x >= middle)
            assert left > 2 * right
            assert abs((min(columns) + max(columns)) / 2 - 100) < 6


def test_neighbours_share_a_lane_and_what_lies_within_goes_inside() -> None:
    record = ring(
        feature("promoter", "p", (0, 200)),
        feature("CDS", "c", (200, 1500)),
        feature("misc_feature", "within", (700, 900)),
    )
    elements = by_key(map_drawing(record, MapMode.CIRCULAR, QFont()))
    center = elements["backbone"].path.boundingRect().center()

    def radius(index: int, base: float) -> float:
        """Of the middle of a shape, looked for along the ray through a base."""
        path = elements[f"feature:{index}:shape"].path
        angle = math.radians(360 * base / 4000)
        inside = [
            r
            for r in range(20, 400)
            if path.contains(center + QPointF(r * math.sin(angle), -r * math.cos(angle)))
        ]
        return (inside[0] + inside[-1]) / 2

    backbone = elements["backbone"].path.boundingRect().width() / 2
    assert abs(radius(0, 60) - backbone) < 2
    assert abs(radius(1, 500) - backbone) < 2
    assert radius(2, 800) < backbone - 15


def test_a_feature_without_direction_has_no_head() -> None:
    record = ring(
        feature("misc_feature", "MCS", (0, 400)),
        feature("misc_feature", "marked", (1000, 1400), reverse=True),
        feature("CDS", "cds", (2000, 2400)),
    )
    for mode in MapMode:
        elements = by_key(map_drawing(record, mode, QFont()))
        corners = [elements[f"feature:{i}:shape"].path.elementCount() for i in range(3)]
        rects = [elements[f"feature:{i}:shape"].path.boundingRect() for i in range(3)]
        if mode is MapMode.LINEAR:
            assert rects[0].height() < rects[1].height() == rects[2].height()
        assert corners[0] != corners[1] and corners[0] != corners[2]


def test_nothing_that_leads_to_a_label_hides_a_feature(drawing: MapDrawing) -> None:
    keys = [element.key for element in drawing.elements]
    first_shape = min(i for i, key in enumerate(keys) if key.endswith((":shape", ":shape:2")))
    for index, key in enumerate(keys):
        if key.endswith((":leader", ":stem")) or (key.startswith("cut:") and key.endswith(":mark")):
            assert index < first_shape


def test_labels_do_not_overlap(drawing: MapDrawing) -> None:
    rects = [
        (element.key, element.rect.adjusted(1.5, 1.5, -1.5, -1.5))
        for element in drawing.elements
        if isinstance(element, TextElement) and element.role is not MapRole.LEGEND
    ]
    for (key, rect), (other_key, other) in combinations(rects, 2):
        assert not rect.intersects(other), (key, other_key)


def test_a_label_that_says_nothing_moves_nobody(pbr322, cuts) -> None:
    """The fifteen unnamed misc_binding of pBR322 take free lines only."""
    plain = {i for i, f in enumerate(pbr322.features) if f.label in VAGUE_TYPES}
    without = dataclasses.replace(
        pbr322, features=tuple(f for i, f in enumerate(pbr322.features) if i not in plain)
    )

    def lines(record: SequenceRecord) -> dict[str, float]:
        return {
            element.text: element.rect.center().y()
            for element in map_drawing(record, MapMode.CIRCULAR, QFont(), cuts).elements
            if isinstance(element, TextElement) and element.role is MapRole.ENZYME
        }

    # Without them the rings may be wider; what matters is the order and the spacing.
    assert list(lines(pbr322)) == list(lines(without))


# ------------------------------------------------------------------ one way to paint


def test_the_widget_gives_the_drawing_it_exports(
    pbr322, cuts, orfs, primer_sites, tmp_path: Path
) -> None:
    for mode in MapMode:
        widget = MapWidget(Selection())
        widget.set_record(pbr322, cuts=cuts, orfs=orfs, primer_sites=primer_sites)
        widget.set_mode(mode)
        widget.resize(400, 300)
        drawing = widget.drawing()
        assert drawing == map_drawing(pbr322, mode, widget.font(), cuts, orfs, primer_sites)
        assert drawing.background == QColor("#ffffff")

        path = tmp_path / f"{mode.value}.png"
        widget.export(path)
        exported = QImage(str(path))
        painted = QImage(exported.size(), QImage.Format.Format_ARGB32_Premultiplied)
        painted.fill(drawing.background)
        painter = QPainter(painted)
        scale = exported.width() / drawing.size.width()
        painter.scale(scale, scale)
        paint_drawing(painter, drawing)
        painter.end()
        assert painted == exported.convertToFormat(painted.format())


def test_a_drawing_is_laid_out_for_any_size_and_font(pbr322) -> None:
    for mode in MapMode:
        small = map_drawing(pbr322, mode, QFont(), size=QSizeF(400, 360), font_pixels=9)
        assert small.size == QSizeF(400, 360)
        texts = [e for e in small.elements if isinstance(e, TextElement)]
        assert max(text.font.pixelSize() for text in texts) < 13
        plain = map_drawing(pbr322, mode, QFont())
        same = map_drawing(pbr322, mode, QFont(), size=plain.size, font_pixels=13)
        assert same == plain


def test_the_ink_on_a_fill_is_the_one_that_reads_better() -> None:
    assert ink_on(QColor("#ffd400")) == QColor("#0b0b0b")
    assert ink_on(QColor("#101040")) == QColor("#ffffff")
    theme = Theme.for_export()
    for cls in FeatureClass:
        assert theme.text_on_fill(cls) == ink_on(theme.fill(cls))


def test_there_is_no_drawing_without_a_record() -> None:
    with pytest.raises(ValueError, match="no map to draw"):
        MapWidget(Selection()).drawing()


def test_export_and_print_go_through_the_drawing(pbr322, tmp_path: Path, monkeypatch) -> None:
    seen = []
    monkeypatch.setattr("gui.map_view.paint_drawing", lambda painter, d: seen.append(d))
    export_map(pbr322, MapMode.CIRCULAR, tmp_path / "map.png", QFont())
    printer = QPrinter()
    printer.setOutputFormat(QPrinter.OutputFormat.PdfFormat)
    printer.setOutputFileName(str(tmp_path / "print.pdf"))
    print_map(pbr322, MapMode.CIRCULAR, printer, QFont())
    assert seen == [map_drawing(pbr322, MapMode.CIRCULAR, QFont())] * 2


def test_the_screen_paints_a_drawing_with_the_selection_in_it(pbr322, cuts, monkeypatch) -> None:
    seen: list[MapDrawing] = []
    monkeypatch.setattr("gui.map_view.paint_drawing", lambda painter, d: seen.append(d))
    selection = Selection()
    widget = MapWidget(selection)
    widget.resize(700, 600)
    widget.set_record(pbr322, cuts=cuts)

    def painted() -> MapDrawing:
        image = QImage(widget.size(), QImage.Format.Format_ARGB32_Premultiplied)
        widget.render(image, QPoint(0, 0))
        return seen[-1]

    plain = painted()
    assert not any(element.role is MapRole.SELECTION for element in plain.elements)
    assert painted() is plain  # nothing changed, nothing is built again

    index = next(i for i, f in enumerate(pbr322.features) if f.type == "CDS")
    selection.select_feature(index, pbr322.features[index].location)
    elements = by_key(painted())
    assert elements["selection"].role is MapRole.SELECTION
    assert f"feature:{index}:selection" in elements

    ecori = next(cut for cut in cuts if cut.enzyme.name == "EcoRI")
    selection.select_location(ecori.site)
    elements = by_key(painted())
    assert elements[f"cut:EcoRI:{ecori.top}:label"].font.bold()
    assert not any(key.endswith(":selection") for key in elements)
    selection.clear()
    assert painted() == plain


def test_the_selected_range_is_outlined_in_the_accent(loaded) -> None:
    """The fill alone is faint in light mode; an opaque outline keeps the range visible."""
    loaded.selection.select_range(10, 200)
    view = loaded.map_view
    theme = Theme.from_palette(view.palette())
    elements = map_view._elements(view._current_scene(), theme, loaded.selection)
    (element,) = [e for e in elements if e.key == "selection"]
    assert element.fill.alphaF() < 0.5
    assert element.stroke is not None and element.stroke.alphaF() == 1.0
    assert element.stroke.rgb() == element.fill.rgb()
