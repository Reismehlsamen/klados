"""Restriction enzymes in the user interface: the enzyme table, cut sites in the views,
and the user's enzyme sets.

Expected cuts in the reference construct are worked out by hand (see test_restriction.py).
"""

from __future__ import annotations

from pathlib import Path

import pytest
from PySide6.QtCore import QCoreApplication, QEvent, QPointF, Qt
from PySide6.QtWidgets import QWidget

from core.analysis import EnzymeSet, EnzymeSetError, RecordKind, rebase_enzymes
from gui.enzyme_dialogs import EnzymeSetEditor
from gui.enzymes import DEFAULT_CHOICE, PROTOTYPE_NAMES, CutFilter, EnzymeSets
from gui.main_window import MainWindow
from gui.map_layout import place_in_rows
from gui.map_view import MapMode
from gui.sequence_layout import CutMark, Metrics, SequenceLayout
from gui.settings import settings


@pytest.fixture
def holder(qapp):
    widget = QWidget()
    yield widget
    widget.deleteLater()
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)


@pytest.fixture
def sets(tmp_path: Path, qapp) -> EnzymeSets:
    return EnzymeSets(tmp_path / "Enzyme Sets.json")


def _listed(window: MainWindow) -> dict[str, int]:
    return {enzyme.name: count for enzyme, count in window.listed_enzymes()}


# ---------------------------------------------------------------------- main window


def test_unique_cutters_of_the_cloning_site(loaded: MainWindow) -> None:
    window = loaded
    assert window.enzyme_choice == DEFAULT_CHOICE
    assert window.cut_filter is CutFilter.UNIQUE
    listed = _listed(window)
    for name in ("HindIII", "PstI", "SalI", "XbaI", "BamHI", "SmaI", "KpnI", "SacI", "EcoRI"):
        assert listed.get(name) == 1, name
    assert all(count == 1 for count in listed.values())
    tops = {cut.enzyme.name: cut.top for cut in window.shown_cut_sites()}
    assert (tops["HindIII"], tops["BamHI"], tops["EcoRI"]) == (18, 48, 69)
    assert window.map_view.cut_sites == window.sequence_view.cut_sites
    assert len(window.map_view.cut_sites) == len(listed)


def _default_names(window: MainWindow) -> set[str]:
    return {enzyme.name for enzyme in window.enzyme_sets.enzymes(DEFAULT_CHOICE)[0]}


def test_isoschizomers_are_named_as_a_supplier_sells_them(loaded: MainWindow) -> None:
    window = loaded
    # By default as New England Biolabs sells them.
    assert window.name_actions["N"].isChecked()
    assert {"BsaI", "BbsI"} <= _default_names(window)
    assert not {"Eco31I", "BpiI"} & _default_names(window)

    window.set_enzyme_name_supplier("B")
    assert window.name_actions["B"].isChecked()
    assert {"Eco31I", "BpiI"} <= _default_names(window)
    assert settings().value("enzymes/names_as_sold_by") == "B"
    # The enzymes listed for the open record follow at once.
    assert {e.name for e, _ in window.listed_enzymes()} <= _default_names(window)

    window.set_enzyme_name_supplier(PROTOTYPE_NAMES)
    assert window.name_actions[PROTOTYPE_NAMES].isChecked()
    assert "Eco31I" in _default_names(window)
    window.set_enzyme_name_supplier("no such code")
    assert window.enzyme_sets.name_supplier == PROTOTYPE_NAMES


def test_the_name_setting_is_kept(qapp) -> None:
    settings().setValue("enzymes/names_as_sold_by", "B")
    window = MainWindow()
    try:
        assert window.enzyme_sets.name_supplier == "B"
        assert window.name_actions["B"].isChecked()
    finally:
        window.deleteLater()


def test_the_choosers_are_never_cut_short(loaded: MainWindow, qapp) -> None:
    window = loaded
    window.resize(1024, 749)
    qapp.processEvents()
    for combo in (window.enzyme_set_combo, window.cut_filter_combo):
        assert combo.width() >= min(combo.sizeHint().width(), 240)


def test_cut_filter(loaded: MainWindow) -> None:
    window = loaded
    unique = set(_listed(window))
    window.set_cut_filter(CutFilter.UP_TO_THREE)
    up_to_three = _listed(window)
    assert unique <= set(up_to_three)
    assert all(1 <= count <= 3 for count in up_to_three.values())
    window.set_cut_filter(CutFilter.NONE)
    assert all(count == 0 for count in _listed(window).values())
    assert "NotI" in _listed(window)
    assert window.map_view.cut_sites == ()


def test_cut_sites_can_be_hidden(loaded: MainWindow) -> None:
    window = loaded
    window.set_cut_sites_shown(False)
    assert window.map_view.cut_sites == ()
    assert window.sequence_view.cut_sites == ()
    assert _listed(window)  # the table still lists them
    window.set_cut_sites_shown(True)
    assert window.map_view.cut_sites


def test_clicking_an_enzyme_selects_its_sites_in_turn(loaded: MainWindow) -> None:
    window = loaded
    window.set_cut_filter(CutFilter.ALL)
    row = next(
        row for row in range(window.enzyme_model.rowCount()) if window.enzyme_model.cuts(row)
    )
    sites = []
    for cut in window.enzyme_model.cuts(row):
        if cut.site not in sites:
            sites.append(cut.site)
    for expected in [*sites, sites[0]]:
        window.select_enzyme_site(row)
        assert window.selection.location == expected


def test_clicking_a_cut_label_on_the_map_selects_the_site(loaded: MainWindow, qapp) -> None:
    window = loaded
    # The map alone: beside sequence and tools it is too narrow for labels with some fonts.
    window.header.view_buttons["map"].click()
    qapp.processEvents()
    for mode in MapMode:
        window.set_map_mode(mode)
        qapp.processEvents()
        map_view = window.map_view
        # Not every label finds room on the small map; take the first that did.
        index = next(
            i for i in range(len(map_view.cut_sites)) if map_view.cut_label_rect(i) is not None
        )
        rect = map_view.cut_label_rect(index)
        assert rect is not None, mode
        assert map_view.cut_at(rect.center()) == index
        assert map_view.feature_at(rect.center()) is None
        window.selection.clear()
        _click(map_view, rect.center())
        assert window.selection.location == map_view.cut_sites[index].site


def _click(widget: QWidget, point: QPointF) -> None:
    from PySide6.QtGui import QMouseEvent

    for kind in (QEvent.Type.MouseButtonPress, QEvent.Type.MouseButtonRelease):
        event = QMouseEvent(
            kind,
            point,
            widget.mapToGlobal(point),
            Qt.MouseButton.LeftButton,
            Qt.MouseButton.LeftButton,
            Qt.KeyboardModifier.NoModifier,
        )
        QCoreApplication.sendEvent(widget, event)


def test_features_keep_their_labels_next_to_cut_sites(loaded: MainWindow, qapp) -> None:
    # Enzyme labels give way to feature labels when room runs out. The map alone, so the
    # test does not hang on how narrow A is beside B and C with a given font.
    loaded.header.view_buttons["map"].click()
    qapp.processEvents()
    assert set(loaded.map_view.labelled_features()) == set(range(1, 11))


def test_primers_are_not_cut(loaded: MainWindow) -> None:
    window = loaded
    window.set_record_kind(window.current_index, RecordKind.PRIMER)
    assert window.listed_enzymes() == []
    assert window.sequence_view.cut_sites == ()
    assert window.enzymes_panel.isHidden()
    window.set_record_kind(window.current_index, RecordKind.SEQUENCE)
    assert window.listed_enzymes()


def test_the_enzyme_table_can_be_searched(loaded: MainWindow) -> None:
    window = loaded
    model, view = window.enzyme_model, window.enzyme_view

    def shown() -> list[str]:
        rows = range(model.rowCount())
        return [model.enzyme(row).name for row in rows if not view.isRowHidden(row)]

    everything = shown()
    window.enzyme_search_edit.setText("ecori")
    assert shown() == ["EcoRI"]
    window.enzyme_search_edit.setText("GAATTC")
    assert "EcoRI" in shown() and len(shown()) < len(everything)
    # The search holds when the table is filled anew.
    window.selection.select_range(0, 0)
    window.insert_bases("TTT")
    assert "EcoRI" in shown() and len(shown()) < len(everything)
    window.enzyme_search_edit.clear()
    assert shown() == everything


def test_cut_sites_follow_edits(loaded: MainWindow) -> None:
    window = loaded
    tops = {cut.enzyme.name: cut.top for cut in window.shown_cut_sites()}
    window.selection.select_range(0, 0)
    window.insert_bases("TTT")
    moved = {cut.enzyme.name: cut.top for cut in window.shown_cut_sites()}
    assert moved["EcoRI"] == tops["EcoRI"] + 3
    window.undo_action.trigger()
    assert {cut.enzyme.name: cut.top for cut in window.shown_cut_sites()} == tops


def test_a_set_of_the_user(loaded: MainWindow, tmp_path: Path) -> None:
    window = loaded
    window.enzyme_sets.set_path(tmp_path / "Enzyme Sets.json")
    window.enzyme_sets.save_set(EnzymeSet("Freezer", ("EcoRI", "BamHI", "NotI", "NoSuchI")))
    keys = [window.enzyme_set_combo.itemData(i) for i in range(window.enzyme_set_combo.count())]
    assert "set:Freezer" in keys
    missing = window.set_enzyme_choice("set:Freezer")
    assert missing == ["NoSuchI"]
    assert set(_listed(window)) == {"BamHI", "EcoRI"}
    window.set_cut_filter(CutFilter.NONE)
    assert set(_listed(window)) == {"NotI"}

    # Deleting the set in use falls back to the default selection.
    window.enzyme_sets.delete_set("Freezer")
    assert window.enzyme_choice == DEFAULT_CHOICE


# ---------------------------------------------------------------------- sets and dialogs


def test_sets_are_saved_at_once(sets: EnzymeSets, tmp_path: Path) -> None:
    signals = []
    sets.changed.connect(lambda: signals.append(None))
    sets.save_set(EnzymeSet("B set", ("EcoRI",)))
    sets.save_set(EnzymeSet("A set", ("BamHI",)))
    assert [s.name for s in sets.user_sets()] == ["A set", "B set"]
    assert [s.name for s in EnzymeSets(sets.path).user_sets()] == ["A set", "B set"]

    with pytest.raises(EnzymeSetError):
        sets.save_set(EnzymeSet("a SET", ("XhoI",)))
    sets.save_set(EnzymeSet("Renamed", ("XhoI",)), replacing="A set")
    assert [s.name for s in sets.user_sets()] == ["B set", "Renamed"]
    sets.delete_set("B set")
    assert [s.name for s in EnzymeSets(sets.path).user_sets()] == ["Renamed"]
    assert len(signals) == 4


def test_a_damaged_set_file_is_reported(sets: EnzymeSets) -> None:
    sets.path.write_text("not json", encoding="utf-8")
    sets.reload()
    assert sets.user_sets() == []
    assert sets.problems()


def test_set_editor(holder: QWidget) -> None:
    editor = EnzymeSetEditor(rebase_enzymes().enzymes, parent=holder)
    ok = editor.next_button
    assert not ok.isEnabled()
    editor.name_edit.setText("Golden Gate")
    editor.set_chosen(["bsai", "Esp3I"])
    assert ok.isEnabled()
    assert editor.enzyme_set() == EnzymeSet("Golden Gate", ("BsaI", "Esp3I"))

    editor.filter_edit.setText("GGTCTC")
    visible = [
        editor.enzyme_list.item(row).data(Qt.ItemDataRole.UserRole).name
        for row in range(editor.enzyme_list.count())
        if not editor.enzyme_list.item(row).isHidden()
    ]
    assert "BsaI" in visible
    assert "EcoRI" not in visible


# ---------------------------------------------------------------------- layout


def test_place_in_rows_leaves_out_what_does_not_fit() -> None:
    extents = [(0, 10), (5, 15), (8, 20), (30, 40)]
    rows = place_in_rows(extents, [(0,), (1,), (2,), (3,)], rows=2, gap=1)
    assert rows == [0, 1, None, 0]


def test_sequence_layout_makes_room_for_enzyme_names() -> None:
    metrics = Metrics(
        char_width=8, line_height=16, bar_height=14, gutter_width=40, cut_label_height=12
    )
    plain = SequenceLayout(100, [], 50, metrics)
    cuts = [
        CutMark(0, 5, 9, 4, 40.0),
        CutMark(1, 6, 6, 0, 40.0),  # overlaps the first: goes on a second line
        CutMark(2, 70, 66, 4, 40.0),
    ]
    layout = SequenceLayout(100, [], 50, metrics, cuts)
    assert layout.strands_top(0) == plain.strands_top(0) + 2 * 12 + 3
    assert layout.strands_top(1) - layout.row_top(1) == plain.strands_top(0) + 12 + 3
    labels = {label.cut_index: label for label in layout.cut_labels(0)}
    assert (labels[0].lane, labels[1].lane) == (0, 1)
    left, top, right, bottom = layout.cut_label_rect(0, labels[1])
    assert layout.cut_label_at((left + right) / 2, (top + bottom) / 2) == 1
    assert [mark.cut_index for mark in layout.cut_marks(1)] == [2]


def test_a_cut_across_the_origin_is_marked_in_both_rows() -> None:
    metrics = Metrics(
        char_width=8, line_height=16, bar_height=14, gutter_width=40, cut_label_height=12
    )
    mark = CutMark(0, 99, 3, 4, 30.0)  # top strand cut at the end, bottom after the origin
    assert mark.wraps
    layout = SequenceLayout(100, [], 50, metrics, [mark])
    assert layout.cut_marks(0) == layout.cut_marks(1) == (mark,)
    assert [label.cut_index for label in layout.cut_labels(1)] == [0]


def test_the_sequence_layout_after_an_edit_equals_a_fresh_one(qapp) -> None:
    import random

    from PySide6.QtGui import QFont

    from core.analysis.restriction import CutSiteSearch, select_enzymes
    from core.model import SequenceRecord, Topology
    from gui.sequence_paint import PreviousLayout, SequenceFonts, lay_out

    rng = random.Random(4)
    sequence = "".join(rng.choice("ACGT") for _ in range(6000))
    enzymes = select_enzymes(rebase_enzymes().enzymes, min_specific_bases=4)
    search = CutSiteSearch.run(sequence, enzymes, circular=True, methylation=("Dam", "Dcm"))
    fonts = SequenceFonts.for_screen(QFont())
    record = SequenceRecord("r", sequence, Topology.CIRCULAR)
    layout = lay_out(record, fonts, 900, strands=2, cuts=search.cuts)
    taken_over = 0
    for _ in range(8):
        position = rng.randrange(len(sequence))
        sequence = sequence[:position] + "GAATTC"[: rng.randrange(1, 7)] + sequence[position + 2 :]
        old_cuts = search.cuts
        search = search.for_sequence(sequence)
        record = SequenceRecord("r", sequence, Topology.CIRCULAR)
        previous = PreviousLayout(layout, fonts, old_cuts)
        layout = lay_out(record, fonts, 900, strands=2, cuts=search.cuts, previous=previous)
        fresh = lay_out(record, fonts, 900, strands=2, cuts=search.cuts)
        assert layout.cuts == fresh.cuts
        assert layout.total_height == fresh.total_height
        for row in range(fresh.row_count):
            assert layout.cut_labels(row) == fresh.cut_labels(row)
            assert layout.cut_marks(row) == fresh.cut_marks(row)
            assert layout.row_top(row) == fresh.row_top(row)
        taken_over += sum(a is b for a, b in zip(layout.cuts, previous.layout.cuts, strict=False))
    assert taken_over  # in front of the edits the marks were taken over


def test_the_map_says_how_many_cut_sites_lack_a_label(loaded: MainWindow, qapp) -> None:
    window = loaded
    window.show()
    window.set_cut_filter(CutFilter.ALL)
    window.map_view.resize(260, 220)  # far too small for every site
    window.map_view.grab()  # lays the map out
    missing = window.map_view.unlabelled_cuts()
    assert 0 < missing <= len(window.map_view.cut_sites)
    window.set_cut_sites_shown(False)
    window.map_view.grab()
    assert window.map_view.unlabelled_cuts() == 0


def test_numbers_stand_right_in_the_enzyme_table(loaded: MainWindow) -> None:
    model = loaded.enzyme_model
    role = Qt.ItemDataRole.TextAlignmentRole
    for column in (model.COLUMN_CUTS, model.COLUMN_POSITIONS):
        header = model.headerData(column, Qt.Orientation.Horizontal, role)
        for alignment in (model.index(0, column).data(role), header):
            assert alignment is not None
            assert Qt.AlignmentFlag(alignment) & Qt.AlignmentFlag.AlignRight
