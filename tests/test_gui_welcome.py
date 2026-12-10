"""The start page and the list of recently opened files."""

from __future__ import annotations

from datetime import datetime
from pathlib import Path

import pytest
from PySide6.QtCore import QRectF, Qt
from PySide6.QtGui import QColor, QImage, QPainter
from PySide6.QtWidgets import QMessageBox

from core.model import Feature, Location, Segment, SequenceRecord, Strand, Topology
from gui import recent_files
from gui.feature_style import FeatureClass, Theme
from gui.fonts import FIGURE_FAMILY
from gui.main_window import MainWindow
from gui.recent_files import MAX_RECENT, RecentFile, summarise
from gui.settings import settings
from gui.welcome import paint_preview, size_text, when_text


def _record(length: int = 1000, circular: bool = True) -> SequenceRecord:
    def feature(kind: str, start: int, end: int, strand: Strand = Strand.FORWARD) -> Feature:
        return Feature(kind, Location((Segment(start, end, strand),)), ())

    return SequenceRecord(
        name="pTest",
        sequence="A" * length,
        topology=Topology.CIRCULAR if circular else Topology.LINEAR,
        features=(
            feature("source", 0, length),
            feature("promoter", 10, 40),
            feature("CDS", 50, 650),
            feature("rep_origin", 700, 900, Strand.REVERSE),
        ),
    )


def test_summary_keeps_the_largest_drawn_features(tmp_path: Path) -> None:
    entry = summarise(tmp_path / "p.gb", [_record()])
    assert (entry.name, entry.length, entry.circular, entry.record_count) == (
        "pTest",
        1000,
        True,
        1,
    )
    # "source" is not drawn; the largest feature comes first
    assert [span.feature_class for span in entry.features] == [
        FeatureClass.CODING,
        FeatureClass.ORIGIN,
        FeatureClass.REGULATORY,
    ]
    assert entry.features[1].reverse


def test_list_is_newest_first_without_duplicates_and_bounded(tmp_path: Path) -> None:
    for index in range(MAX_RECENT + 3):
        recent_files.remember(summarise(tmp_path / f"{index}.gb", [_record()]))
    recent_files.remember(summarise(tmp_path / "5.gb", [_record()]))
    names = [entry.path.name for entry in recent_files.recent_files()]
    assert len(names) == MAX_RECENT
    assert names[:2] == ["5.gb", f"{MAX_RECENT + 2}.gb"]
    assert names.count("5.gb") == 1

    assert "5.gb" not in [entry.path.name for entry in recent_files.forget(tmp_path / "5.gb")]
    recent_files.clear()
    assert recent_files.recent_files() == []


def test_list_survives_a_round_trip(tmp_path: Path) -> None:
    entry = summarise(tmp_path / "p.gb", [_record(), _record()])
    recent_files.remember(entry)
    assert recent_files.recent_files() == [entry]


@pytest.mark.parametrize("value", ["not json", "{}", '[{"path": 1}]', '[["x"]]'])
def test_unreadable_settings_are_skipped(value: str) -> None:
    settings().setValue("recent/files", value)
    assert recent_files.recent_files() == []


def test_texts() -> None:
    now = datetime(2026, 11, 18, 15, 0)
    assert when_text(datetime(2026, 11, 18, 9, 12), now).startswith("Today, ")
    assert when_text(datetime(2026, 11, 17, 9, 12), now) == "Yesterday"
    one = RecentFile(Path("a.gb"), "a", 4361, True, 1, now)
    assert size_text(one).endswith(" bp · circular")
    assert size_text(RecentFile(Path("a.fa"), "a", 10, False, 3, now)) == "3 records"


@pytest.mark.parametrize("circular", [True, False])
def test_preview_draws_the_features(qapp, tmp_path: Path, circular: bool) -> None:
    entry = summarise(tmp_path / "p.gb", [_record(circular=circular)])
    image = QImage(160, 90, QImage.Format.Format_ARGB32)
    image.fill(Qt.GlobalColor.transparent)
    painter = QPainter(image)
    theme = Theme.from_palette(qapp.palette())
    paint_preview(painter, QRectF(0, 0, 160, 90), entry, theme)
    painter.end()
    coding = theme.fill(FeatureClass.CODING)
    colours = {
        QColor.fromRgba(image.pixel(x, y)).rgb()
        for y in range(image.height())
        for x in range(image.width())
    }
    assert coding.rgb() in colours


def test_opening_a_file_puts_it_on_the_start_page(window: MainWindow, reference_dir: Path) -> None:
    path = reference_dir / "synthetic_circular.gb"
    window.load_file(path)
    listed = window.placeholder.recent_list
    assert listed.count() == 1
    assert listed.item(0).toolTip() == str(path)

    window._fill_recent_menu()
    texts = [action.text() for action in window.recent_menu.actions()]
    assert texts[0] == path.name

    window.clear_recent_files()
    assert window.placeholder.recent_list.isHidden()
    assert recent_files.recent_files() == []


def test_a_missing_file_is_taken_off_the_list(
    window: MainWindow, tmp_path: Path, monkeypatch
) -> None:
    gone = tmp_path / "gone.gb"
    recent_files.remember(summarise(gone, [_record()]))
    window.placeholder.set_files(recent_files.recent_files())
    told = []
    monkeypatch.setattr(QMessageBox, "information", lambda *args: told.append(args))
    assert not window.open_recent(gone)
    assert told
    assert window.placeholder.recent_list.count() == 0


def test_choosing_a_card_opens_the_file(window: MainWindow, reference_dir: Path) -> None:
    path = reference_dir / "synthetic_circular.gb"
    recent_files.remember(summarise(path, [_record()]))
    window.placeholder.set_files(recent_files.recent_files())
    window.placeholder.recent_list.file_chosen.emit(path)
    assert window.pages.currentWidget() is not window.placeholder


def test_the_filter_shows_from_six_files_and_matches_names(qapp) -> None:
    from gui.welcome import FILTER_FROM, WelcomePage

    now = datetime(2026, 11, 30, 9, 0)
    page = WelcomePage("GenBank")
    few = [RecentFile(Path(f"p{i}.gb"), "p", 100, True, 1, now) for i in range(FILTER_FROM - 1)]
    page.set_files(few)
    assert page.filter_edit.isHidden()

    names = ["pUC19.gb", "pET28a.gb", "pBR322.gb", "lacZ.fa", "pUC18.gb", "gfp.gb"]
    page.set_files([RecentFile(Path(name), "x", 100, True, 1, now) for name in names])
    assert not page.filter_edit.isHidden()
    page.filter_edit.setText("puc")
    shown = [
        page.recent_list.item(row).text()
        for row in range(page.recent_list.count())
        if not page.recent_list.item(row).isHidden()
    ]
    assert shown == ["pUC19.gb", "pUC18.gb"]
    page.set_files([RecentFile(Path(name), "x", 100, True, 1, now) for name in names])
    assert page.filter_edit.text() == ""


def test_start_page_headings_use_the_figure_font(window: MainWindow) -> None:
    page = window.placeholder
    for label in (page.heading, page.drop_zone.title_label):
        assert label.font().family() == FIGURE_FAMILY
