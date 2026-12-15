"""The history tab of panel C shows how the record came to be, and says so when its
sequence was changed outside Klados (gui/history_table.py)."""

from __future__ import annotations

import shutil
from datetime import UTC, datetime
from pathlib import Path

from PySide6.QtCore import QDateTime, QLocale, Qt
from PySide6.QtGui import QColor

from core.io import read_file, write_file
from core.model import SequenceChange
from core.model.history import (
    CHANGED_OUTSIDE,
    OPERATION_IMPORT,
    OPERATION_IMPORT_CHANGED,
    OPERATION_PCR,
    HistoryEntry,
    base_edit_entry,
)
from gui.history_table import HistoryPanel, HistoryTableModel
from gui.main_window import MainWindow
from gui.theme import current_tokens

WHEN = datetime(2026, 11, 18, 10, 2, tzinfo=UTC)
IMPORT = HistoryEntry(OPERATION_IMPORT, "Imported from p.gb (GenBank)", ("C:\\lab\\p.gb",), WHEN)
OUTSIDE = HistoryEntry(OPERATION_IMPORT_CHANGED, "Imported from p.gb (GenBank)" + CHANGED_OUTSIDE)


def _row(model: HistoryTableModel, row: int, role=Qt.ItemDataRole.DisplayRole) -> list:
    return [model.data(model.index(row, column), role) for column in range(model.columnCount())]


def test_steps_are_listed_in_order_with_time_kind_and_values(qapp) -> None:
    model = HistoryTableModel()
    pcr = HistoryEntry(OPERATION_PCR, "PCR with fw and rv on p: 512 bp", ("p", "fw", "rv"), WHEN)
    model.set_entries((IMPORT, base_edit_entry(SequenceChange(9, 9, 3)), pcr))
    time = QLocale().toString(
        QDateTime.fromSecsSinceEpoch(int(WHEN.timestamp())), QLocale.FormatType.ShortFormat
    )
    assert _row(model, 0) == ["1", time, "Import", "Imported from p.gb (GenBank)"]
    assert _row(model, 1)[2:] == ["Insertion", "Inserted 3 bp at 9^10"]
    assert _row(model, 2)[2:] == ["PCR", "PCR with fw and rv on p: 512 bp"]
    # The tooltip gives the whole text and what went in, such as the file read.
    tooltip = model.data(model.index(0, model.COLUMN_DETAILS), Qt.ItemDataRole.ToolTipRole)
    assert tooltip == "Imported from p.gb (GenBank)\nC:\\lab\\p.gb"


def test_a_step_of_a_newer_version_shows_its_own_name(qapp) -> None:
    model = HistoryTableModel()
    model.set_entries((HistoryEntry("gateway", "LR reaction", (), WHEN),))
    assert _row(model, 0)[2:] == ["gateway", "LR reaction"]


def test_a_sequence_changed_outside_is_flagged(qapp) -> None:
    panel = HistoryPanel()
    panel.show_history((IMPORT, base_edit_entry(SequenceChange(0, 4, 0)), OUTSIDE))
    assert not panel.notice.isHidden()
    assert "after step 2" in panel.notice.text()
    model = panel.model
    assert _row(model, 2)[2] == "Changed outside Klados"
    warn = QColor(current_tokens(panel.palette()).warn_bg)
    assert _row(model, 2, Qt.ItemDataRole.BackgroundRole)[0] == warn
    assert _row(model, 1, Qt.ItemDataRole.BackgroundRole)[0] is None


def test_no_history_is_a_quiet_empty_table(qapp) -> None:
    panel = HistoryPanel()
    panel.show_history(())
    assert panel.model.rowCount() == 0
    assert panel.notice.isHidden()
    assert panel.info_label.text() == "0"


def test_history_tab_follows_edits_and_undo(loaded: MainWindow) -> None:
    window = loaded
    model = window.history_panel.model
    assert model.rowCount() == 1
    window.selection.select_range(45, 45)
    window.insert_bases("GATC")
    assert _row(model, 1)[2] == "Insertion"
    window.undo_action.trigger()
    assert model.rowCount() == 1


def test_a_file_changed_elsewhere_shows_the_warning(
    window: MainWindow, reference_dir: Path, tmp_path: Path, qapp
) -> None:
    path = tmp_path / "construct.gb"
    shutil.copyfile(reference_dir / "synthetic_circular.gb", path)
    write_file(read_file(path).records, path)  # now it carries a history block
    text = path.read_text(encoding="utf-8")
    origin = text.index("ORIGIN")
    path.write_text(text[:origin] + text[origin:].replace("a", "c", 1), encoding="utf-8")
    window.load_file(path)
    qapp.processEvents()
    assert not window.history_panel.notice.isHidden()
    assert "after step 1" in window.history_panel.notice.text()
