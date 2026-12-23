"""Annotating and converting a whole folder in the user interface: command and dialog."""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest
from PySide6.QtCore import QCoreApplication, QEvent, Qt
from PySide6.QtWidgets import QWidget

from core.annotation import FeatureLibrary, LibraryEntry
from core.io import FileFormat, read_file
from gui.batch_dialog import BatchDialog
from gui.commands import SEPARATOR
from gui.main_window import MainWindow

COPIED = ("pUC19_L09137.2.gb", "synthetic_circular.embl")


@pytest.fixture
def holder(qapp):
    """A parent for dialogs, so that Qt rather than Python disposes of them."""
    widget = QWidget()
    yield widget
    widget.deleteLater()
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)


@pytest.fixture
def folder(tmp_path: Path, reference_dir: Path) -> Path:
    source = tmp_path / "plasmids"
    source.mkdir()
    for name in COPIED:
        shutil.copy(reference_dir / name, source / name)
    (source / "notes.txt").write_text("not a sequence\n", encoding="utf-8")
    return source


@pytest.fixture
def library() -> FeatureLibrary:
    return FeatureLibrary(
        "Test", (LibraryEntry("lac operator", "protein_bind", "GGAATTGTGAGCGGATAACAATT"),)
    )


def dialog_for(folder: Path, library: FeatureLibrary, holder: QWidget) -> BatchDialog:
    dialog = BatchDialog([library], start=folder, open_paths=(), parent=holder)
    dialog.set_folder(folder)
    return dialog


def test_the_command_is_in_the_registry_without_a_file(window: MainWindow) -> None:
    entries = {entry.action: entry for entry in window.commands.entries()}

    assert window.batch_action in entries
    assert entries[window.batch_action].path == f"File{SEPARATOR}Annotate or Convert Folder"
    assert window.batch_action.isEnabled()  # no file has to be open


def test_the_dialog_lists_the_sequence_files_and_names_the_rest(
    folder: Path, library: FeatureLibrary, holder: QWidget
) -> None:
    dialog = dialog_for(folder, library, holder)

    names = [dialog.file_table.item(row, 0).text() for row in range(dialog.file_table.rowCount())]
    assert names == sorted(COPIED, key=str.lower)
    assert dialog.file_table.item(0, 1).text() == FileFormat.GENBANK.label
    assert "notes.txt" in dialog.skipped_label.text()
    assert "2" in dialog.facts_label.text()


def test_a_run_into_another_folder_fills_the_report(
    folder: Path, library: FeatureLibrary, holder: QWidget, tmp_path: Path
) -> None:
    target = tmp_path / "annotated"
    dialog = dialog_for(folder, library, holder)
    dialog.convert_box.setChecked(True)
    dialog.format_combo.setCurrentIndex(dialog._formats.index(FileFormat.GENBANK))
    before = {path.name: path.read_bytes() for path in folder.iterdir()}

    dialog.next_step()  # to What to do
    dialog.next_step()  # to Where it goes
    assert dialog.current_step() == dialog.WHERE
    dialog.target_field.setText(str(target))
    dialog.next_step()  # runs

    assert dialog.current_step() == dialog.REPORT
    assert {path.name: path.read_bytes() for path in folder.iterdir()} == before
    assert dialog.report_table.rowCount() == len(COPIED)
    written = sorted(path.name for path in target.iterdir())
    assert written == ["pUC19_L09137.2.gb", "synthetic_circular.gb"]
    assert dialog.summary_label.text() == "2 file(s) written, 1 feature(s) added."
    annotated = read_file(target / "pUC19_L09137.2.gb").records[0]
    assert "lac operator" in [feature.label for feature in annotated.features]


def test_the_footer_says_where_the_files_go_before_the_run(
    folder: Path, library: FeatureLibrary, holder: QWidget, tmp_path: Path
) -> None:
    dialog = dialog_for(folder, library, holder)
    dialog.next_step()
    dialog.next_step()

    assert "Choose the folder to write into" in dialog.message.text()

    dialog.target_field.setText(str(tmp_path / "out"))
    dialog._update_where()
    assert dialog.message.text() == "2 file(s) will be written to out."

    dialog.same_files_button.setChecked(True)
    assert dialog.message.text() == (
        "2 file(s) will be written in the folder you chose. 2 file(s) there will be replaced."
    )


def test_the_footer_counts_the_names_the_run_would_write(
    folder: Path, library: FeatureLibrary, holder: QWidget, tmp_path: Path
) -> None:
    """A chosen format changes the suffix, so the file at risk is not the one listed."""
    out = tmp_path / "out"
    out.mkdir()
    (out / "pUC19_L09137.2.gb").write_text("older run\n", encoding="utf-8")
    (out / "synthetic_circular.embl").write_text("same name, but not written\n", encoding="utf-8")
    dialog = dialog_for(folder, library, holder)
    dialog.next_step()
    dialog.convert_box.setChecked(True)
    dialog.format_combo.setCurrentIndex(
        [dialog.format_combo.itemText(i) for i in range(dialog.format_combo.count())].index(
            FileFormat.GENBANK.label
        )
    )
    dialog.next_step()
    dialog.target_field.setText(str(out))
    dialog._update_where()

    # synthetic_circular.embl is written as synthetic_circular.gb, which is not there.
    assert dialog.message.text() == (
        "2 file(s) will be written to out. 1 file(s) there will be replaced."
    )


def test_converting_in_place_does_not_claim_the_sources_are_written_over(
    folder: Path, library: FeatureLibrary, holder: QWidget
) -> None:
    dialog = dialog_for(folder, library, holder)
    dialog.next_step()
    dialog.convert_box.setChecked(True)
    dialog.format_combo.setCurrentIndex(
        [dialog.format_combo.itemText(i) for i in range(dialog.format_combo.count())].index(
            FileFormat.FASTA.label
        )
    )
    dialog.next_step()
    dialog.same_files_button.setChecked(True)

    # Both files become .fasta files next to themselves; nothing of the folder is lost.
    assert dialog.message.text() == "2 file(s) will be written in the folder you chose."


def test_unsaved_changes_of_a_tab_are_named_in_the_report(
    folder: Path, library: FeatureLibrary, holder: QWidget, tmp_path: Path
) -> None:
    unsaved = folder / "pUC19_L09137.2.gb"
    dialog = BatchDialog([library], start=folder, unsaved_paths=[unsaved], parent=holder)
    dialog.set_folder(folder)
    dialog.next_step()
    dialog.next_step()
    dialog.target_field.setText(str(tmp_path / "out"))
    dialog.next_step()

    rows = {
        dialog.report_table.item(row, 0).text(): dialog.report_table.item(row, 4).text()
        for row in range(dialog.report_table.rowCount())
    }
    assert rows["pUC19_L09137.2.gb"] == "Unsaved changes of its tab are not included."
    assert rows["synthetic_circular.embl"] == ""


def test_writing_into_the_folder_itself_is_refused(
    folder: Path, library: FeatureLibrary, holder: QWidget
) -> None:
    dialog = dialog_for(folder, library, holder)
    dialog.next_step()
    dialog.next_step()
    dialog.target_field.setText(str(folder))

    dialog.next_step()

    assert dialog.current_step() == dialog.WHERE
    assert "That is the folder you chose" in dialog.message.text()


def test_a_run_needs_something_to_do(
    folder: Path, library: FeatureLibrary, holder: QWidget
) -> None:
    dialog = dialog_for(folder, library, holder)
    dialog.annotate_box.setChecked(False)
    dialog.next_step()

    dialog.next_step()

    assert dialog.current_step() == dialog.WHAT
    assert "Choose annotating, a format, or both" in dialog.message.text()

    dialog.annotate_box.setChecked(True)
    dialog.library_list.item(0).setCheckState(Qt.CheckState.Unchecked)
    dialog.next_step()
    assert dialog.current_step() == dialog.WHAT
    assert "Tick at least one library" in dialog.message.text()


def test_a_folder_without_sequence_files_does_not_go_on(
    tmp_path: Path, library: FeatureLibrary, holder: QWidget
) -> None:
    empty = tmp_path / "empty"
    empty.mkdir()
    dialog = dialog_for(empty, library, holder)

    dialog.next_step()

    assert dialog.current_step() == dialog.FOLDER
    assert "Choose a folder with sequence files" in dialog.message.text()


def test_a_file_open_in_klados_is_left_out_of_a_run_into_the_same_files(
    folder: Path, library: FeatureLibrary, holder: QWidget
) -> None:
    open_file = folder / "pUC19_L09137.2.gb"
    before = open_file.read_bytes()
    dialog = BatchDialog([library], start=folder, open_paths=[open_file], parent=holder)
    dialog.set_folder(folder)
    dialog.next_step()
    dialog.next_step()
    dialog.same_files_button.setChecked(True)

    assert "1 file(s) will be written in the folder you chose." in dialog.message.text()

    dialog.next_step()

    assert dialog.current_step() == dialog.REPORT
    assert open_file.read_bytes() == before
    problems = [
        dialog.report_table.item(row, 4).text() for row in range(dialog.report_table.rowCount())
    ]
    assert any("Open in Klados" in problem for problem in problems)


def test_the_window_opens_the_dialog_and_remembers_the_folder(
    window: MainWindow, folder: Path, monkeypatch
) -> None:
    opened: list[BatchDialog] = []

    class Spy(BatchDialog):
        def exec(self) -> int:  # the dialog is not shown in a test
            self.set_folder(folder)
            opened.append(self)
            return 0

    monkeypatch.setattr("gui.batch_commands.BatchDialog", Spy)
    window.batch_action.trigger()

    assert len(opened) == 1
    assert window._last_directory == folder


def test_a_folder_that_cannot_be_read_says_so(
    tmp_path: Path, library: FeatureLibrary, holder: QWidget
) -> None:
    dialog = BatchDialog([library], start=tmp_path, open_paths=(), parent=holder)

    dialog.set_folder(tmp_path / "gone")

    assert dialog.file_table.rowCount() == 0
    assert dialog.message.text()
    dialog.next_step()
    assert dialog.current_step() == dialog.FOLDER
