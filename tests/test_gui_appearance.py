"""Icons, panels and the other parts of the window that are about how it looks."""

from __future__ import annotations

from pathlib import Path

import pytest
from PySide6.QtCore import QByteArray, QMimeData, QSize, Qt, QUrl
from PySide6.QtGui import QColor, QFontDatabase, QFontInfo, QIcon, QImage, QPainter, QPalette
from PySide6.QtSvg import QSvgRenderer
from PySide6.QtWidgets import QLabel

from core.analysis import FRAMES
from core.io import write_file
from core.model import Feature, Location, Qualifier, Segment, SequenceRecord, Strand
from gui import icons
from gui.feature_style import FeatureClass, Theme, contrast_ratio
from gui.feature_table import FeatureTableModel
from gui.main_window import MainWindow, dropped_files
from gui.sequence_view import sequence_font
from gui.tokens import DARK, LIGHT

# Rows of the feature table for tests/reference/synthetic_circular.gb
SOURCE, CDS = 0, 1


def _opaque_pixels(image: QImage) -> int:
    return sum(
        1
        for y in range(image.height())
        for x in range(image.width())
        if QColor.fromRgba(image.pixel(x, y)).alpha() > 0
    )


@pytest.mark.parametrize("name", icons.names())
def test_every_icon_is_drawn(qapp, name: str) -> None:
    icon = icons.icon(name)
    normal = icon.pixmap(QSize(24, 24)).toImage()
    disabled = icon.pixmap(QSize(24, 24), QIcon.Mode.Disabled).toImage()
    # Not against 24 * 24: the pixmap comes at the screen's pixel ratio, so it is larger
    # on a scaled display (150 % on most Windows laptops) and on a Retina Mac.
    assert 0 < _opaque_pixels(normal) < normal.width() * normal.height()
    # greyed out together with its action
    assert normal != disabled


def test_icons_follow_screen_scaling(qapp) -> None:
    pixmap = icons.icon("open").pixmap(QSize(16, 16), 2.0)
    assert pixmap.size() == QSize(32, 32)
    assert pixmap.devicePixelRatio() == 2.0


def test_app_icon(qapp) -> None:
    assert _opaque_pixels(icons.app_icon().pixmap(QSize(32, 32)).toImage()) > 500


def _drawn(svg: str, size: int) -> QImage:
    image = QImage(size, size, QImage.Format.Format_ARGB32_Premultiplied)
    image.fill(0)
    painter = QPainter(image)
    QSvgRenderer(QByteArray(svg.encode("utf-8"))).render(painter)
    painter.end()
    return image


@pytest.mark.parametrize(("size", "svg"), [(16, icons._APP_ICON_SMALL), (32, icons._APP_ICON)])
def test_app_icon_small_drawing(qapp, size, svg) -> None:
    # Title bars and tabs get the thicker drawing; from 21 px on the large one is scaled.
    image = icons.app_icon().pixmap(QSize(size, size)).toImage()
    assert image.convertToFormat(QImage.Format.Format_ARGB32_Premultiplied) == _drawn(svg, size)


def test_unknown_icon(qapp) -> None:
    with pytest.raises(KeyError):
        icons.icon("no such icon")


def test_dropped_files(tmp_path: Path) -> None:
    sequence_file = tmp_path / "a.gb"
    sequence_file.write_text("", encoding="utf-8")
    other_file = tmp_path / "b.gb"
    other_file.write_text("", encoding="utf-8")

    def mime(*urls: QUrl) -> QMimeData:
        data = QMimeData()
        data.setUrls(list(urls))
        return data

    assert dropped_files(mime(QUrl.fromLocalFile(str(sequence_file)))) == [sequence_file]
    assert dropped_files(QMimeData()) == []
    # Several files open in a tab each; a folder or a web address is not opened.
    both = mime(QUrl.fromLocalFile(str(sequence_file)), QUrl.fromLocalFile(str(other_file)))
    assert dropped_files(both) == [sequence_file, other_file]
    assert dropped_files(mime(QUrl.fromLocalFile(str(tmp_path)))) == []
    assert dropped_files(mime(QUrl("https://example.org/a.gb"))) == []


def test_empty_window_offers_to_open_a_file(window: MainWindow) -> None:
    assert window.pages.currentWidget() is window.placeholder
    assert window.welcome_open_button.isEnabled()
    assert window.acceptDrops()


def test_panels_follow_the_record(loaded: MainWindow) -> None:
    window = loaded
    assert window.header.record_combo.isHidden()  # one record needs no list
    assert not window.map_panel.isHidden()
    assert window.features_panel.info_label.text() == "11"


def test_record_chooser_and_map_panel(window: MainWindow, reference_dir: Path) -> None:
    window.load_file(reference_dir / "two_fragments.fasta")
    assert not window.header.record_combo.isHidden()
    assert window.header.record_combo.count() == 2
    # the second record is taken for a primer, which has no map
    window.header.record_combo.setCurrentIndex(1)
    assert window.map_panel.isHidden()
    window.header.record_combo.setCurrentIndex(0)
    assert not window.map_panel.isHidden()


def test_translation_choice_and_actions_agree(loaded: MainWindow) -> None:
    combo = loaded.translation_combo
    assert combo.currentData() == 0

    loaded.translation_actions[6].trigger()
    assert combo.currentData() == 6

    combo.activated.emit(combo.findData(3))
    assert loaded.sequence_view.translation_frames == FRAMES[:3]
    assert loaded.translation_actions[3].isChecked()
    assert combo.currentData() == 3


def test_feature_table_shows_the_map_colour(loaded: MainWindow) -> None:
    model = loaded.feature_model
    theme = Theme.from_palette(loaded.palette())
    decoration = Qt.ItemDataRole.DecorationRole
    swatch = model.data(model.index(CDS, FeatureTableModel.COLUMN_TYPE), decoration)
    assert swatch == theme.fill(FeatureClass.CODING)
    # "source" is not drawn on the map: no colour, but the same indent
    source = model.data(model.index(SOURCE, FeatureTableModel.COLUMN_TYPE), decoration)
    assert source.alpha() == 0
    assert model.data(model.index(CDS, FeatureTableModel.COLUMN_NAME), decoration) is None

    tooltip = model.data(
        model.index(CDS, FeatureTableModel.COLUMN_TYPE), Qt.ItemDataRole.ToolTipRole
    )
    assert tooltip == "CDS: Coding"


def test_toolbar_texts_stay_short_while_undo_says_more(loaded: MainWindow) -> None:
    loaded.selection.select_range(0, 0)
    loaded.insert_bases("ACGT")
    assert loaded.undo_action.text() == "&Undo Insert 4 bp"
    assert loaded.undo_action.iconText() == "Undo"


def _wide_tools(window: MainWindow, qapp) -> None:
    """Give panel C all the room the views leave, so that whole tables show."""
    window.resize(1800, 1000)
    qapp.processEvents()
    window.work_area.open_tools()
    window.work_area.split.setSizes([0, 10_000])
    qapp.processEvents()


def test_selected_feature_row_is_one_band(loaded: MainWindow, qapp) -> None:
    """Every cell of a selected row is filled to its edges, whatever the Qt style."""
    loaded.tool_panel.set_current("features")
    _wide_tools(loaded, qapp)
    view = loaded.feature_view
    view.selectRow(CDS)
    qapp.processEvents()
    image = view.viewport().grab().toImage()
    scale = image.devicePixelRatio()
    group = QPalette.ColorGroup.Active if view.isActiveWindow() else QPalette.ColorGroup.Inactive
    highlight = view.palette().color(group, QPalette.ColorRole.Highlight).rgb()
    for column in range(loaded.feature_model.columnCount()):
        rect = view.visualRect(loaded.feature_model.index(CDS, column))
        y = int(rect.center().y() * scale)
        for x in (rect.left() + 1, rect.right() - 1):
            assert image.pixel(int(x * scale), y) == highlight, (column, x)


def test_sequence_font_has_fixed_width(qapp) -> None:
    font = sequence_font()
    assert QFontInfo(font).fixedPitch()
    available = set(QFontDatabase.families())
    preferred = [family for family in ("Cascadia Mono", "Consolas") if family in available]
    if preferred:
        assert QFontInfo(font).family() == preferred[0]


# ---------------------------------------------------------------------- contrast

# WCAG 2.1: at least 4.5:1 for body text, 3:1 for the lines and shapes that carry
# meaning. The surfaces are the panels the program draws on (gui/tokens.py).
_SURFACES = {False: [LIGHT.panel], True: [DARK.panel]}


@pytest.mark.parametrize("dark", [False, True])
def test_text_colours_meet_wcag_aa(qapp, dark: bool) -> None:
    """Every colour that carries text reads on every surface it is drawn on.

    ``muted`` writes the lower strand of the sequence view and the position numbers of
    the maps, so it is body text and needs 4.5:1, not the 3:1 of a mere line.
    """
    for surface in _SURFACES[dark]:
        theme = Theme._make(dark, QColor(surface), QColor("#2a78d6"))
        for name in ("ink", "secondary_ink", "muted"):
            ratio = contrast_ratio(getattr(theme, name), QColor(surface))
            assert ratio >= 4.5, (name, surface, round(ratio, 2))


@pytest.mark.parametrize("dark", [False, True], ids=["light", "dark"])
def test_text_reads_inside_the_selection(qapp, dark: bool) -> None:
    """The selection lies behind the bases; both strands still read through it."""
    t = DARK if dark else LIGHT
    theme = Theme._make(dark, QColor(t.panel), QColor(t.accent))
    image = QImage(1, 1, QImage.Format.Format_RGB32)
    image.fill(QColor(t.panel))
    painter = QPainter(image)
    painter.fillRect(0, 0, 1, 1, theme.selection)
    painter.end()
    behind = QColor(image.pixel(0, 0))
    for name in ("ink", "secondary_ink", "muted"):
        assert contrast_ratio(getattr(theme, name), behind) >= 4.5, name


@pytest.mark.parametrize("dark", [False, True], ids=["light", "dark"])
def test_text_in_the_colour_of_a_class_reads(qapp, dark: bool) -> None:
    """Stop codons are written in the terminator colour; as text they need 4.5:1."""
    for surface in _SURFACES[dark]:
        theme = Theme._make(dark, QColor(surface), QColor(surface))
        for feature_class in FeatureClass:
            ratio = contrast_ratio(theme.class_text(feature_class), QColor(surface))
            assert ratio >= 4.5, (feature_class, surface)


@pytest.mark.parametrize("dark", [False, True])
def test_labels_on_feature_bars_meet_wcag_aa(qapp, dark: bool) -> None:
    """A label written on a feature bar reads against its fill, in either theme.

    The ink is picked per fill (:meth:`Theme.text_on_fill`); this is the check that the
    pick really lands above the 4.5:1 of body text on every one of them.
    """
    for surface in _SURFACES[dark]:
        theme = Theme._make(dark, QColor(surface), QColor("#2a78d6"))
        for feature_class in FeatureClass:
            fill = theme.fill(feature_class)
            ratio = contrast_ratio(theme.text_on_fill(feature_class), fill)
            assert ratio >= 4.5, (feature_class, fill.name(), round(ratio, 2))


@pytest.mark.parametrize("dark", [False, True], ids=["light", "dark"])
def test_lines_from_features_to_their_labels_can_be_seen(qapp, dark: bool) -> None:
    """3:1 is what WCAG 2.1 asks of a shape that carries meaning; the outline of a feature
    stays darker than its fill, so that neighbours of one colour do not run together."""
    for surface in _SURFACES[dark]:
        theme = Theme._make(dark, QColor(surface), QColor("#2a78d6"))
        for feature_class in FeatureClass:
            line = theme.leader(feature_class)
            assert contrast_ratio(line, QColor(surface)) >= 3.0, (feature_class, surface)
            fill, edge = theme.fill(feature_class), theme.edge(feature_class)
            assert edge.lightness() < fill.lightness()
            assert contrast_ratio(edge, fill) >= 1.3, feature_class


@pytest.mark.parametrize("dark", [False, True])
def test_feature_fills_stay_apart(qapp, dark: bool) -> None:
    """The fills keep their distance from one another, so the classes stay tellable.

    Only a lower bound: colour is never the only cue, every feature is labelled too.
    """
    for surface in _SURFACES[dark]:
        theme = Theme._make(dark, QColor(surface), QColor(surface))
        fills = [theme.fill(feature_class) for feature_class in FeatureClass]
        assert len({fill.name() for fill in fills}) == len(fills)
        for fill in fills:
            assert contrast_ratio(fill, QColor(surface)) >= 2.0, (fill.name(), surface)


# ------------------------------------------------------------------------ tables


def _column_widths(view) -> list[int]:
    header = view.horizontalHeader()
    return [header.sectionSize(column) for column in range(view.model().columnCount())]


def _assert_name_takes_the_rest(window: MainWindow) -> None:
    """No strip right of Length. On failure the message carries what tells the possible
    causes apart (a stale header, a capped Name, C's width), as Windows alone showed one."""
    view = window.feature_view
    header = view.horizontalHeader()
    columns = range(view.model().columnCount())
    bar = view.horizontalScrollBar()
    facts = {
        "widths": _column_widths(view),
        "viewport": view.viewport().width(),
        "header": (header.width(), header.viewport().width(), header.length(), header.offset()),
        "name mode": header.sectionResizeMode(FeatureTableModel.COLUMN_NAME).name,
        "section min/max": (header.minimumSectionSize(), header.maximumSectionSize()),
        "content hints": [view.sizeHintForColumn(c) for c in columns],
        "header hints": [header.sectionSizeHint(c) for c in columns],
        "h bar": (bar.isVisible(), bar.minimum(), bar.maximum(), bar.value()),
        "view, C, C min": (
            view.width(),
            window.tool_panel.width(),
            window.tool_panel.minimumSizeHint().width(),
        ),
        "split": window.work_area.split.sizes(),
    }
    assert sum(_column_widths(view)) == view.viewport().width(), str(facts)


def test_table_columns_fit_their_contents(loaded: MainWindow, qapp) -> None:
    """No column is blown up to fill the window: the data stays side by side.

    Stretching one column used to give it every spare pixel, so a name stood an inch
    away from its position and the last column was pushed against the
    edge of the view.
    """
    _wide_tools(loaded, qapp)
    for tab, view in (
        ("enzymes", loaded.enzyme_view),
        ("primers", loaded.primer_view),
    ):
        loaded.tool_panel.set_current(tab)
        qapp.processEvents()
        widths = _column_widths(view)
        assert all(width > 0 for width in widths), tab
        # The construct is small, so every column is small: together they take well
        # under the width of the view, and the room left over lies to the right.
        assert sum(widths) < view.viewport().width() * 0.75, (tab, widths)


@pytest.mark.parametrize("width, height", [(1600, 1000), (1280, 800)])
def test_feature_name_takes_the_room_left_in_c(
    loaded: MainWindow, qapp, width: int, height: int
) -> None:
    """C is as wide as its tabs need; the Name column takes what the others leave, so no
    empty strip stands right of Length, beside the views or over them."""
    loaded.resize(width, height)
    qapp.processEvents()
    loaded.tool_panel.set_current("features")
    loaded.work_area.open_tools()
    qapp.processEvents()
    view = loaded.feature_view
    _assert_name_takes_the_rest(loaded)
    widths = _column_widths(view)
    assert widths[FeatureTableModel.COLUMN_NAME] >= view.sizeHintForColumn(
        FeatureTableModel.COLUMN_NAME
    )


def test_a_long_feature_name_keeps_the_other_columns_in_c(
    window: MainWindow, qapp, tmp_path: Path
) -> None:
    """A GenBank name that is really a sentence is written short; it does not push
    Location, Strand and Length out of C."""
    # Wider than C in any font: under Windows C was ~650 px wide here.
    sentence = (
        "corresponds to one of the 38bp repeats found in Tn3 and elsewhere, kept as the"
        " whole sentence a GenBank entry can carry in place of a name"
    )
    record = SequenceRecord(
        "cap_test",
        "ACGT" * 100,
        features=(
            Feature(
                "misc_feature",
                Location((Segment(10, 90, Strand.FORWARD),)),
                (Qualifier("label", sentence),),
            ),
        ),
    )
    path = tmp_path / "cap.gb"
    write_file([record], path)
    window.load_file(path)
    window.tool_panel.set_current("features")
    window.work_area.open_tools()
    qapp.processEvents()
    view = window.feature_view
    _assert_name_takes_the_rest(window)
    widths = _column_widths(view)
    assert widths[FeatureTableModel.COLUMN_NAME] < view.sizeHintForColumn(
        FeatureTableModel.COLUMN_NAME
    )


@pytest.mark.parametrize("t", [LIGHT, DARK], ids=["light", "dark"])
def test_text_reads_on_the_graphite_shell(t) -> None:
    for ink in (t.shell_text, t.shell_text_2):
        for surface in (t.shell, t.shell_hover, t.shell_field):
            assert contrast_ratio(QColor(ink), QColor(surface)) >= 4.5, (ink, surface)


def _small_table(qapp):
    from PySide6.QtGui import QStandardItem, QStandardItemModel
    from PySide6.QtWidgets import QTableView

    from gui.table_style import style_table

    model = QStandardItemModel(2, 2)
    model.setHorizontalHeaderLabels(["Cuts", "At"])  # narrower than the cells
    for row in range(2):
        number = QStandardItem("1")
        number.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        model.setItem(row, 0, number)
        model.setItem(row, 1, QStandardItem("1.972"))
    view = QTableView()
    view.setModel(model)
    style_table(view)
    view.resize(400, 200)
    view.show()
    qapp.processEvents()
    return view, model


def test_cells_keep_room_beside_their_text(qapp) -> None:
    """A number right in its column and the text left in the next do not read as one
    number ("1 1.972")."""
    from gui.table_style import CELL_PADDING_X

    view, _model = _small_table(qapp)
    text = view.fontMetrics().horizontalAdvance("1.972")
    assert view.columnWidth(1) >= text + 2 * CELL_PADDING_X


def test_the_header_band_ends_with_the_last_column(qapp) -> None:
    view, _model = _small_table(qapp)
    header = view.horizontalHeader()
    image = header.grab().toImage()
    right_of_last = header.sectionViewportPosition(1) + header.sectionSize(1) + 20
    colour = QColor(image.pixel(right_of_last, image.height() // 2))
    assert colour == view.palette().color(QPalette.ColorRole.Base)


def test_the_status_bar_stands_apart(loaded: MainWindow, qapp) -> None:
    """A surface of its own with a line above; the facts of the selection as fields with
    a line between them, no typed bars."""
    bar = loaded.statusBar()
    loaded.selection.select_range(0, 30)
    qapp.processEvents()
    image = bar.grab().toImage()
    assert QColor(image.pixel(5, 0)) == QColor(LIGHT.line_2)
    assert QColor(image.pixel(5, image.height() // 2)) == QColor(LIGHT.panel)
    fields = loaded.selection_fields.fields()
    assert len(fields) >= 3 and not any("|" in field for field in fields)
    strip = loaded.selection_fields
    left, right = (label.geometry() for label in strip.findChildren(QLabel)[:2])
    x = (left.right() + right.left() + 1) // 2
    assert QColor(strip.grab().toImage().pixel(x, strip.height() // 2)) == QColor(LIGHT.line_2)
