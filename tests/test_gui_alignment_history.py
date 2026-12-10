"""Alignments are listed under the tab of the file they were made for and open again."""

from __future__ import annotations

import shutil
from pathlib import Path

from core.io import AlignmentFormat, write_alignment
from core.model import Trace
from gui.alignment_history import AlignmentKind
from gui.main_window import MainWindow
from gui.multiple_layout import Block
from tests.conftest import REFERENCE_DIR, REFERENCE_SEQUENCE


def _load(window: MainWindow, qapp, name: str = "synthetic_circular.gb") -> None:
    window.load_file(REFERENCE_DIR / name)
    qapp.processEvents()


def _pairwise(window: MainWindow, name: str, sequence: str):
    pairwise = window.show_pairwise_alignment()
    pairwise.origins_box.setChecked(False)
    pairwise.add_text(f">{name}\n{sequence}")
    return pairwise, pairwise.align()


def test_panel_c_has_an_alignments_tab(loaded: MainWindow) -> None:
    keys = loaded.tool_panel.keys()
    assert "alignments" in keys
    assert loaded.alignment_table.rowCount() == 0
    assert not loaded.open_alignment_action.isEnabled()


def test_a_pairwise_alignment_opens_again_from_its_file(window: MainWindow, qapp) -> None:
    _load(window, qapp)
    file = window.current_file
    pairwise, first = _pairwise(
        window, "changed", REFERENCE_SEQUENCE[:30] + "A" + REFERENCE_SEQUENCE[31:]
    )
    pairwise.add_text(">part\n" + REFERENCE_SEQUENCE[10:200])
    second = pairwise.align()
    window.show_source(pairwise)
    entries = window.alignment_history.entries()
    assert [entry.content for entry in entries] == [second, first]  # newest first
    assert window.alignments_panel.info_label.text() == "2"
    assert window.alignment_table.item(0, 1).text().endswith("/ part")

    assert window.close_task(pairwise)  # its alignment is listed: nothing to ask
    assert window.open_saved_alignment(entries[1])
    reopened = window.task_tabs[-1]
    assert reopened.isVisible() and reopened.source is file
    assert reopened.session.run is first
    assert len(file.alignments) == 2  # opening made no new entry

    # aligning the same pair again replaces its entry
    reopened.align()
    assert len(file.alignments) == 2

    # a closed file keeps its list beside it: nothing to ask then either
    assert window.close_file(file)
    assert reopened.may_close()


def test_an_alignment_in_no_list_asks_before_its_tab_closes(window: MainWindow, qapp) -> None:
    pairwise, _ = _pairwise(window, "copy", REFERENCE_SEQUENCE[5:300])
    pairwise.add_text(">part\n" + REFERENCE_SEQUENCE[10:200])
    assert pairwise.align() is not None
    assert pairwise.source is None  # opened from the start page
    assert not pairwise.may_close()


def test_each_file_lists_its_own_alignments(window: MainWindow, qapp) -> None:
    _load(window, qapp)
    _pairwise(window, "copy", REFERENCE_SEQUENCE[5:300])
    _load(window, qapp, "pBR322_J01749.1.gb")
    assert window.alignment_history.entries() == []
    assert window.alignment_table.rowCount() == 0

    window.show_file(window.open_files.files[0])
    assert window.alignment_table.rowCount() == 1
    window.show_start_page()
    assert window.alignment_table.rowCount() == 0


def test_an_entry_can_be_removed(window: MainWindow, qapp) -> None:
    _load(window, qapp)
    pairwise, _ = _pairwise(window, "copy", REFERENCE_SEQUENCE[5:300])
    window.show_source(pairwise)
    window.alignment_table.selectRow(0)
    assert window.remove_alignment_action.isEnabled()
    window.remove_alignment_action.trigger()
    assert window.alignment_history.entries() == []


def test_sanger_reads_are_one_entry_per_tab(window: MainWindow, qapp) -> None:
    _load(window, qapp)
    tab = window.show_sequencing_alignment()
    tab.reads.add_traces([Trace("read_F", REFERENCE_SEQUENCE[100:400])])
    tab.reads.add_traces([Trace("read_R", REFERENCE_SEQUENCE[300:600])])
    (entry,) = tab.source.alignments
    assert entry.kind is AlignmentKind.SEQUENCING
    assert entry.names() == ("read_F", "read_R")

    # another file has a list of its own
    _load(window, qapp, "pBR322_J01749.1.gb")
    assert window.alignment_history.entries() == []

    window.show_source(tab)
    assert window.close_task(tab)
    window.show_file(window.open_files.files[0])
    assert window.open_saved_alignment(entry)
    reopened = window.task_tabs[-1]
    assert [read.name for read in reopened.reads.reads] == ["read_F", "read_R"]
    assert reopened.isVisible()
    window.show_source(reopened)
    assert window.alignment_history.entries() == [entry]


def test_a_new_sanger_tab_starts_a_new_alignment(window: MainWindow, qapp) -> None:
    _load(window, qapp)
    file = window.current_file
    sequencing = window.show_sequencing_alignment()
    first = Trace("read_F", REFERENCE_SEQUENCE[100:400])
    sequencing.reads.add_traces([first])
    assert window.close_task(sequencing)
    assert first in window.read_session.reads

    window.show_file(file)
    sequencing = window.show_sequencing_alignment()
    assert sequencing.read_tabs.tabText(0) == "This Alignment (0)"
    sequencing.reads.add_traces([Trace("read_R", REFERENCE_SEQUENCE[300:600])])
    second, earlier = file.alignments
    assert second.names() == ("read_R",)
    assert earlier.names() == ("read_F",)

    # adding to a reopened entry changes that entry only
    window.show_file(file)
    assert window.open_saved_alignment(earlier)
    window.task_tabs[-1].reads.add_traces([Trace("read_X", REFERENCE_SEQUENCE[500:800])])
    assert earlier.names() == ("read_F", "read_X")
    assert second.names() == ("read_R",)


def test_alignments_come_back_when_the_file_is_opened_again(
    window: MainWindow, qapp, tmp_path: Path, companions
) -> None:
    plasmid = tmp_path / "plasmid.gb"
    shutil.copy(REFERENCE_DIR / "synthetic_circular.gb", plasmid)
    reads = tmp_path / "reads.fastq"
    reads.write_text(f"@read_F\n{REFERENCE_SEQUENCE[10:90]}\n+\n!{'I' * 79}\n", encoding="utf-8")
    window.load_file(plasmid)
    sequencing = window.show_sequencing_alignment()
    sequencing.add_read_files([reads])
    window.show_source(sequencing)
    tab, _ = _pairwise(window, "copy", REFERENCE_SEQUENCE[5:300])
    window.show_source(tab)
    pairwise = window.alignment_history.entries()[0]
    assert (tmp_path / "plasmid.gb.alignments").is_file()

    assert window.close_file()
    window.load_file(plasmid)
    pair, read = window.alignment_history.entries()
    assert pair.content.alignment == pairwise.content.alignment
    assert pair.content.first.is_part_of(window.current_record)
    assert read.names() == ("read_F",)
    assert window.open_saved_alignment(read)
    assert [r.bases for r in window.task_tabs[-1].reads.reads] == [REFERENCE_SEQUENCE[10:90]]

    window.show_source(window.task_tabs[-1])
    window.alignment_table.selectRow(0)
    window.remove_alignment_action.trigger()
    window.alignment_table.selectRow(0)
    window.remove_alignment_action.trigger()
    assert not (tmp_path / "plasmid.gb.alignments").exists()


def test_edits_of_a_multiple_alignment_stay_in_its_entry(
    window: MainWindow, qapp, tmp_path: Path
) -> None:
    _load(window, qapp)
    path = tmp_path / "opened.aln"
    rows = (("one", "ACGT--ACGTAC"), ("two", "ACGTTTACG-AC"), ("three", "AC--TTACGTAC"))
    write_alignment(path, rows, AlignmentFormat.CLUSTAL)
    multiple = window.show_multiple_alignment()
    multiple.open_alignment(path)
    listed = multiple.source.alignments
    (entry,) = listed
    opened = multiple.result

    multiple.view.select_block(Block(2, 3, 0, 12))
    assert multiple.remove_rows()
    assert listed == [entry]
    assert entry.names() == ("one", "two")
    # Kept in the file's list, the edit is not lost when the tab closes.
    assert multiple.may_close()

    multiple.session.undo_stack.undo()
    assert entry.content is opened
    assert len(listed) == 1


def test_opening_a_file_leaves_the_message_window_closed(window: MainWindow, tmp_path) -> None:
    text = (REFERENCE_DIR / "synthetic_circular.gb").read_text(encoding="utf-8")
    damaged = tmp_path / "damaged.gb"
    damaged.write_text(text.replace("11..40", "11..400"), encoding="utf-8")
    window.load_file(damaged)
    assert window.messages_dock.isHidden()
    assert window.message_list.count() == 1
    assert window.messages_button.text() == "1 message"
