"""Feature libraries in the user interface: the manager, the main window, the dialogs."""

from __future__ import annotations

import random
from pathlib import Path

import pytest
from PySide6.QtCore import QCoreApplication, QEvent, Qt
from PySide6.QtWidgets import QWidget

import gui.libraries as libraries_module
from core.annotation import (
    FeatureLibrary,
    LibraryEntry,
    LibraryError,
    read_library,
    standard_library,
)
from core.io import FileFormat, write_file
from core.model import Location, SequenceRecord, Strand, Topology
from gui.libraries import LibraryManager
from gui.library_dialogs import AddToLibraryDialog, AnnotateDialog, LibraryDialog
from gui.main_window import MainWindow

# Rows of the feature table for tests/reference/synthetic_circular.gb
FORWARD_BLOCK, REV_A, CUT_SITE = 2, 3, 7


@pytest.fixture
def manager(tmp_path: Path, qapp) -> LibraryManager:
    return LibraryManager(tmp_path / "libraries")


@pytest.fixture
def holder(qapp):
    """A parent for dialogs, so that Qt rather than Python disposes of them."""
    widget = QWidget()
    yield widget
    widget.deleteLater()
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)


@pytest.fixture
def window_with_libraries(loaded: MainWindow, tmp_path: Path) -> MainWindow:
    loaded.libraries.set_directory(tmp_path / "libraries")
    return loaded


def _spacer(length: int, seed: int) -> str:
    generator = random.Random(seed)
    return "".join(generator.choice("ACGT") for _ in range(length))


# ---------------------------------------------------------------------- manager


def test_manager_creates_renames_and_fills_libraries(manager: LibraryManager) -> None:
    signals = []
    manager.changed.connect(lambda: signals.append(None))

    stored = manager.create("Lab markers")
    assert manager.directory.is_dir()
    with pytest.raises(LibraryError, match="already"):
        manager.create("lab MARKERS")
    with pytest.raises(LibraryError, match="already"):
        manager.create("standard")
    with pytest.raises(LibraryError, match="name"):
        manager.create("  ")

    entry = LibraryEntry("tag", "misc_feature", "ACGTACGTACGTAAAA")
    assert manager.add_entries(stored.path, [entry, entry]) == (1, 1)
    assert manager.add_entries(stored.path, [entry]) == (0, 1)
    manager.update_entry(stored.path, 0, LibraryEntry("tag2", "CDS", entry.sequence))
    manager.rename(stored.path, "Markers")

    on_disk = read_library(stored.path)
    assert on_disk.name == "Markers"
    assert [(e.name, e.type) for e in on_disk.entries] == [("tag2", "CDS")]
    manager.remove_entries(stored.path, [0])
    assert len(manager.library(stored.path)) == 0
    assert signals

    searchable = manager.searchable()
    assert searchable[0] == standard_library()
    assert [library.name for library in searchable[1:]] == ["Markers"]


def test_manager_deletes_to_the_recycle_bin(
    manager: LibraryManager, monkeypatch: pytest.MonkeyPatch
) -> None:
    stored = manager.create("Old")
    trashed = []

    def fake_trash(path: Path) -> bool:
        trashed.append(path)
        path.unlink()
        return True

    monkeypatch.setattr(libraries_module, "_move_to_trash", fake_trash)
    manager.delete(stored.path)
    assert trashed == [stored.path]
    assert manager.user_libraries() == []

    stored = manager.create("Stuck")
    monkeypatch.setattr(libraries_module, "_move_to_trash", lambda path: False)
    with pytest.raises(LibraryError, match="recycle bin"):
        manager.delete(stored.path)
    assert stored.path.exists()


def test_manager_imports_exports_and_reports_broken_files(
    manager: LibraryManager, tmp_path: Path
) -> None:
    exported = tmp_path / "standard copy.json"
    manager.export(None, exported)
    with pytest.raises(LibraryError, match="already"):
        manager.import_file(exported)  # it is called Standard

    other = tmp_path / "shared.json"
    manager.export(manager.create("Shared").path, other)
    with pytest.raises(LibraryError, match="already"):
        manager.import_file(other)

    (manager.directory / "broken.json").write_text("{", encoding="utf-8")
    manager.reload()
    assert len(manager.problems()) == 1


def test_entries_from_a_sequence_file(manager: LibraryManager, reference_dir: Path) -> None:
    entries, messages = manager.entries_from_file(reference_dir / "synthetic_circular.gb")
    assert "forward block" in {entry.name for entry in entries}
    assert any("cut site" in message for message in messages)


# ---------------------------------------------------------------------- main window


def test_actions_are_in_the_sequence_menu(window: MainWindow) -> None:
    features_menu = next(
        action.menu() for action in window.menuBar().actions() if action.text() == "&Sequence"
    )
    assert {
        window.annotate_action,
        window.add_to_library_action,
        window.manage_libraries_action,
    } <= set(features_menu.actions())
    assert not window.annotate_action.isEnabled()
    assert window.manage_libraries_action.isEnabled()


def test_features_go_into_a_library_and_are_found_again(
    window_with_libraries: MainWindow, reference_dir: Path, qapp
) -> None:
    window = window_with_libraries
    path = window.libraries.create("Mine").path
    assert window.add_features_to_library([FORWARD_BLOCK, REV_A], path) == (2, 0)
    assert window.add_features_to_library([FORWARD_BLOCK], path) == (0, 1)
    with pytest.raises(LibraryError):
        window.add_features_to_library([CUT_SITE], path)
    library = window.libraries.library(path)
    assert library.entries[0].source == "synthetic_circular.gb: SYNTH_CIRC 11..40"

    # In the record they came from, both are already there.
    detections = window.detect_library_features([library])
    assert [d.already_annotated for d in detections] == [True, True]

    # frag_A holds the first 80 bases of the construct, without features.
    window.load_file(reference_dir / "two_fragments.fasta")
    qapp.processEvents()
    detections = window.detect_library_features([library])
    assert [(d.entry.name, d.location) for d in detections] == [
        ("forward block", Location.simple(10, 40)),
        ("revA", Location.simple(50, 80, Strand.REVERSE)),
    ]
    assert not any(d.already_annotated for d in detections)

    window.add_detected_features(detections)
    record = window.current_record
    assert [f.label for f in record.features] == ["forward block", "revA"]
    assert window.feature_model.rowCount() == 2
    assert window.document.undo_stack.undoText() == "Annotate 2 features"
    window.document.undo_stack.undo()
    assert window.current_record.features == ()


def test_the_standard_library_is_searched(window: MainWindow, tmp_path: Path, qapp) -> None:
    ampr = next(e for e in standard_library().entries if e.name == "AmpR")
    sequence = _spacer(300, 1) + ampr.sequence + _spacer(300, 2)
    path = tmp_path / "plasmid.fasta"
    write_file([SequenceRecord("plasmid", sequence, Topology.LINEAR)], path, FileFormat.FASTA)
    window.load_file(path)
    qapp.processEvents()

    detections = window.detect_library_features(window.libraries.searchable()[:1])
    assert [(d.entry.name, d.location, d.is_exact) for d in detections] == [
        ("AmpR", Location.simple(300, 300 + len(ampr)), True)
    ]


# ---------------------------------------------------------------------- dialogs


def test_annotate_dialog_ticks_new_hits_only(window_with_libraries: MainWindow, holder) -> None:
    window = window_with_libraries
    record = window.current_record
    known = LibraryEntry("forward block", "misc_feature", record.sequence[10:40])
    new = LibraryEntry("new site", "misc_feature", record.sequence[60:90])
    library = FeatureLibrary("Test", (known, new))
    calls = []

    def search(libraries, identity, coverage):
        calls.append((tuple(lib.name for lib in libraries), identity, coverage))
        return window.detect_library_features(
            libraries, min_identity=identity, min_coverage=coverage
        )

    dialog = AnnotateDialog([standard_library(), library], search, parent=holder)
    assert calls == [(("Standard", "Test"), 0.95, 0.95)]
    assert dialog.table.rowCount() == 2
    assert [d.entry.name for d in dialog.chosen()] == ["new site"]
    assert dialog.current_step() == dialog.MATCHES
    ok = dialog.next_button
    assert ok.isEnabled()

    dialog.table.item(1, 0).setCheckState(Qt.CheckState.Unchecked)
    assert dialog.chosen() == []
    assert not ok.isEnabled()

    dialog.library_list.item(1).setCheckState(Qt.CheckState.Unchecked)
    dialog.identity_spin.setValue(90)
    dialog.run_search()
    assert calls[-1] == (("Standard",), 0.9, 0.95)
    assert dialog.table.rowCount() == 0
    assert "Nothing found" in dialog.summary.text()

    # Back to the search: without a library it stays there and says why.
    dialog.back()
    dialog.library_list.item(0).setCheckState(Qt.CheckState.Unchecked)
    dialog.next_step()
    assert dialog.current_step() == dialog.SEARCH
    assert dialog.next_button.isEnabled() and "library" in dialog.message.text()


def test_add_to_library_dialog(manager: LibraryManager, holder) -> None:
    entries = [
        LibraryEntry("a", "CDS", "ACGTACGTACGTAAAA"),
        LibraryEntry("b", "CDS", "TTTTACGTACGTACGT"),
    ]
    dialog = AddToLibraryDialog(manager, entries, preselected={1}, parent=holder)
    ok = dialog.next_button
    assert dialog.target() is None
    assert not ok.isEnabled()  # no library yet

    dialog.create_library("New one")
    assert dialog.target() == manager.user_libraries()[0].path
    assert ok.isEnabled()
    assert dialog.chosen() == [entries[1]]
    assert dialog.chosen_rows() == [1]

    # With a library there, it is chosen at once.
    again = AddToLibraryDialog(manager, entries, parent=holder)
    assert again.target() == manager.user_libraries()[0].path and again.next_button.isEnabled()


def test_library_dialog_lists_and_protects_the_standard_library(
    manager: LibraryManager, holder
) -> None:
    stored = manager.create("Mine")
    manager.add_entries(stored.path, [LibraryEntry("x", "CDS", "ACGTACGTACGTAAAA")])
    dialog = LibraryDialog(manager, parent=holder)

    assert dialog.library_list.count() == 2
    assert dialog.current_path() is None
    assert dialog.entry_table.rowCount() == len(standard_library())
    assert not dialog.delete_button.isEnabled()
    assert not dialog.entry_table.item(0, 0).flags() & Qt.ItemFlag.ItemIsEditable

    dialog.select_library(stored.path)
    assert dialog.current_library().name == "Mine"
    assert dialog.entry_table.rowCount() == 1
    assert dialog.delete_button.isEnabled()
    assert dialog.entry_table.item(0, 0).flags() & Qt.ItemFlag.ItemIsEditable

    # A change from elsewhere shows at once and keeps the library chosen.
    manager.add_entries(stored.path, [LibraryEntry("y", "CDS", "TTTTACGTACGTACGT")])
    assert dialog.current_path() == stored.path
    assert dialog.entry_table.rowCount() == 2


def test_annotating_is_kept_in_the_history_of_the_file(
    window: MainWindow, tmp_path: Path, qapp
) -> None:
    ampr = next(e for e in standard_library().entries if e.name == "AmpR")
    path = tmp_path / "plasmid.fasta"
    sequence = _spacer(300, 1) + ampr.sequence + _spacer(300, 2)
    write_file([SequenceRecord("plasmid", sequence, Topology.LINEAR)], path, FileFormat.FASTA)
    window.load_file(path)
    window.add_detected_features(window.detect_library_features(window.libraries.searchable()[:1]))
    steps = window.current_record.history
    assert [step.operation for step in steps] == ["import", "annotate"]

    # FASTA would lose the step and says so; GenBank keeps it.
    fasta = window.save_as(tmp_path / "again.fasta", FileFormat.FASTA)
    assert any("history" in warning for warning in fasta.warnings)
    window.save_as(tmp_path / "plasmid.gb", FileFormat.GENBANK)
    window.load_file(tmp_path / "plasmid.gb")
    qapp.processEvents()
    assert window.current_record.history == steps
