"""Asking what a sequence is when a FASTA file does not say it."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtWidgets import QDialog

from core.analysis import RecordKind
from core.io import FileFormat, read_file
from core.model import Topology
from gui.main_window import MainWindow
from gui.properties_dialog import PropertiesDialog, PropertyAnswer, PropertyQuestion

PLASMID_SIZED = ("ACGTTGCA" * 400)[:3000]


def _fasta(path: Path, *records: tuple[str, str]) -> Path:
    path.write_text("".join(f">{name}\n{bases}\n" for name, bases in records), encoding="utf-8")
    return path


class _Asker:
    """Stands in for the dialog: records the questions and gives set answers."""

    def __init__(self, answers: list[PropertyAnswer] | None = None) -> None:
        self.questions: list[PropertyQuestion] = []
        self.calls = 0
        self._answers = answers

    def __call__(self, questions: list[PropertyQuestion]) -> list[PropertyAnswer] | None:
        self.calls += 1
        self.questions = questions
        return self._answers


def test_a_plasmid_name_opens_as_a_ring_without_asking(window: MainWindow, tmp_path) -> None:
    path = _fasta(tmp_path / "export.fasta", ("pUC19 cloning vector", PLASMID_SIZED))
    ask = _Asker()
    window.load_file(path, ask)
    assert ask.calls == 0
    assert window.current_record.is_circular
    assert window.header.details_label.text().split("  ·  ")[1] == "circular"
    assert not window.isWindowModified()
    texts = [window.message_list.item(i).text() for i in range(window.message_list.count())]
    assert "pUC19 is taken to be circular: the name hints at a plasmid (vector, pUC19)." in texts


def test_only_unsure_records_are_asked_about(window: MainWindow, tmp_path) -> None:
    path = _fasta(
        tmp_path / "mixed.fasta",
        ("oligo", "GTAAAACGACGGCCAGT"),  # a primer: sure
        ("construct_7", PLASMID_SIZED),  # plasmid-sized, no hint: unsure
        ("pET-28a", PLASMID_SIZED),  # a plasmid name: sure
        ("linker", "GCGGCCGCAGGCCG"),  # neither T nor U: unsure
    )
    ask = _Asker(
        [
            PropertyAnswer(Topology.CIRCULAR, "DNA", RecordKind.SEQUENCE),
            PropertyAnswer(Topology.LINEAR, "RNA", RecordKind.SEQUENCE),
        ]
    )
    window.load_file(path, ask)
    assert [q.index for q in ask.questions] == [1, 3]
    first, second = ask.questions
    assert first.guess.topology is Topology.LINEAR and not first.guess.topology_sure
    assert first.kind.kind is RecordKind.SEQUENCE
    assert second.guess.topology_sure and not second.guess.molecule_sure
    assert second.kind.kind is RecordKind.PRIMER

    records = window.document.records
    assert [r.topology for r in records] == [
        Topology.LINEAR,
        Topology.CIRCULAR,
        Topology.CIRCULAR,
        Topology.LINEAR,
    ]
    assert records[3].is_rna
    # The kind chosen other than the guess overrules it, until the file is closed.
    assert window.record_kind(3).kind is RecordKind.SEQUENCE
    assert window.record_kind(3).reason == "set by hand"
    assert window.record_kind(1).reason != "set by hand"
    assert not window.document.is_modified


def test_without_answers_the_guesses_stay(window: MainWindow, tmp_path) -> None:
    path = _fasta(tmp_path / "construct.fasta", ("construct_7", PLASMID_SIZED))
    ask = _Asker(None)  # cancelled
    window.load_file(path, ask)
    assert ask.calls == 1
    assert not window.current_record.is_circular
    window.load_file(path, ask)  # open already: not asked again
    assert ask.calls == 1


def test_files_that_state_the_topology_are_not_asked_about(
    window: MainWindow, reference_dir: Path
) -> None:
    ask = _Asker()
    window.load_file(reference_dir / "pBR322_J01749.1.gb", ask)
    assert ask.calls == 0


def test_the_answer_lasts_until_the_file_is_closed(window: MainWindow, tmp_path) -> None:
    path = _fasta(tmp_path / "construct.fasta", ("construct_7", PLASMID_SIZED))
    circular = [PropertyAnswer(Topology.CIRCULAR, "DNA", RecordKind.SEQUENCE)]
    window.load_file(path, _Asker(circular))
    assert window.current_record.is_circular
    assert window.close_file()
    ask = _Asker(None)
    window.load_file(path, ask)
    assert ask.calls == 1 and not window.current_record.is_circular
    assert window.close_file()

    # Saved as GenBank, it keeps it.
    window.load_file(path, _Asker(circular))
    saved = tmp_path / "construct.gb"
    window.save_as(saved, FileFormat.GENBANK)
    assert read_file(saved).records[0].is_circular


def test_the_dialog_offers_the_guesses(qapp, tmp_path) -> None:
    from core.analysis import classify
    from core.analysis.properties import guess_properties
    from core.model import SequenceRecord

    record = SequenceRecord("linker", "GCGGCCGCAGGCCG")
    question = PropertyQuestion(0, record, guess_properties(record), classify(record))
    dialog = PropertiesDialog("linker.fasta", [question])
    assert dialog.answers() == [PropertyAnswer(Topology.LINEAR, "DNA", RecordKind.PRIMER)]
    assert dialog.table.item(0, PropertiesDialog.COLUMN_WHY).text() == "contains neither T nor U"
    assert dialog.table.cellWidget(0, PropertiesDialog.COLUMN_MOLECULE).isEnabled()
    answer = PropertyAnswer(Topology.CIRCULAR, "RNA", RecordKind.SEQUENCE)
    dialog.set_answer(0, answer)
    assert dialog.answers() == [answer]
    dialog.deleteLater()


def test_the_reasons_are_not_cut_off(qapp) -> None:
    from core.analysis import classify
    from core.analysis.properties import guess_properties
    from core.model import SequenceRecord

    # Its reason names a plasmid and a linear piece: the longest one there is.
    record = SequenceRecord("clone3", "ACGT" * 1200, description="pcDNA3.1 with insert")
    question = PropertyQuestion(0, record, guess_properties(record), classify(record))
    dialog = PropertiesDialog("clones.fasta", [question])
    dialog.show()
    qapp.processEvents()
    why = PropertiesDialog.COLUMN_WHY
    assert dialog.table.columnWidth(why) >= dialog.table.sizeHintForColumn(why)
    dialog.deleteLater()


def test_opening_from_the_window_shows_the_dialog(window: MainWindow, tmp_path, monkeypatch):
    path = _fasta(tmp_path / "construct.fasta", ("construct_7", PLASMID_SIZED))
    shown = []

    def exec_(dialog: PropertiesDialog) -> int:
        shown.append(dialog.windowTitle())
        dialog.set_answer(0, PropertyAnswer(Topology.CIRCULAR, "DNA", RecordKind.SEQUENCE))
        return QDialog.DialogCode.Accepted

    monkeypatch.setattr(PropertiesDialog, "exec", exec_)
    assert window.open_path(path)
    assert shown == ["What Is in construct.fasta?"]
    assert window.current_record.is_circular
