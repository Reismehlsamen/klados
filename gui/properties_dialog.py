"""Asking what a sequence is when a FASTA or plain text file does not say it.

When a file is opened, :func:`settle_properties` applies the guesses of
``core.analysis.properties`` to its records. Sure guesses go without asking; a record
that becomes circular that way is named in the messages, with the reason. If a guess is
unsure, :class:`PropertiesDialog` lists the records concerned, one row each, with the
guesses chosen: circular or linear, DNA or RNA, and what kind of record it is. Records
whose guesses are sure are not listed. Cancelling keeps the guesses.

The answers change the records only as they are held in the open file: they last until
the file is closed, and stay only if the file is saved as GenBank. A kind chosen other
than the guess overrules the guess like the record type in the header does.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Callable
from dataclasses import dataclass

from PySide6.QtCore import QCoreApplication, QLocale, Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QDialog,
    QTableWidget,
    QTableWidgetItem,
    QWidget,
)

from core.analysis import Classification, RecordKind, classify
from core.analysis.properties import PropertyGuess, guess_properties
from core.io import ImportResult
from core.model import SequenceRecord, Topology
from gui.dialog_frame import StepDialog, page
from gui.spacing import SPACE_L, SPACE_XL, SPACE_XS
from gui.table_style import MAX_CHARACTERS_WIDE, style_table


def _tr(text: str) -> str:
    return QCoreApplication.translate("PropertiesDialog", text)


@dataclass(frozen=True, slots=True)
class PropertyQuestion:
    """A record whose guess is unsure, at its position in the file."""

    index: int
    record: SequenceRecord
    guess: PropertyGuess
    kind: Classification  # what the record is taken to be with the guesses applied


@dataclass(frozen=True, slots=True)
class PropertyAnswer:
    topology: Topology
    molecule_type: str
    kind: RecordKind


Ask = Callable[[list[PropertyQuestion]], list[PropertyAnswer] | None]


def settle_properties(
    result: ImportResult, ask: Ask | None = None
) -> tuple[ImportResult, dict[int, RecordKind], tuple[str, ...]]:
    """Apply guessed properties to the records of a file that does not state them.

    ``ask`` is called with the records whose guesses are unsure, if there are any, and
    returns an answer for each, or ``None`` to keep the guesses. Without ``ask`` the
    guesses are kept.

    Returns the result with the records changed, the kinds the user chose other than
    the guess (by position, as overrides) and messages to show.
    """
    if result.format.states_topology:
        return result, {}, ()
    records = list(result.records)
    questions: list[PropertyQuestion] = []
    messages: list[str] = []
    for index, record in enumerate(records):
        guess = guess_properties(record, result.path.name)
        records[index] = _with(record, guess.topology, guess.molecule_type)
        if guess.topology_sure and guess.topology is Topology.CIRCULAR:
            messages.append(
                _tr("{0} is taken to be circular: {1}.").format(record.name, guess.topology_reason)
            )
        if not guess.sure:
            kind = classify(records[index], result.path.name)
            questions.append(PropertyQuestion(index, records[index], guess, kind))

    overrides: dict[int, RecordKind] = {}
    answers = ask(questions) if questions and ask is not None else None
    if answers is not None:
        for question, answer in zip(questions, answers, strict=True):
            records[question.index] = _with(
                records[question.index], answer.topology, answer.molecule_type
            )
            if answer.kind is not question.kind.kind:
                overrides[question.index] = answer.kind
    return dataclasses.replace(result, records=tuple(records)), overrides, tuple(messages)


def _with(record: SequenceRecord, topology: Topology, molecule_type: str) -> SequenceRecord:
    if record.topology is topology and record.molecule_type == molecule_type:
        return record
    return dataclasses.replace(record, topology=topology, molecule_type=molecule_type)


class PropertiesDialog(StepDialog):
    """One row per record whose guess is unsure, with the guesses chosen."""

    COLUMN_NAME, COLUMN_LENGTH, COLUMN_TOPOLOGY, COLUMN_MOLECULE, COLUMN_KIND, COLUMN_WHY = range(6)

    def __init__(
        self, file_name: str, questions: list[PropertyQuestion], parent: QWidget | None = None
    ) -> None:
        super().__init__(self.tr("What Is in {0}?").format(file_name), parent)
        self._questions = list(questions)
        intro = (
            self.tr(
                "{0} does not say whether its sequences are circular, and for these the "
                "guesses are unsure. Check them before the file opens."
            ).format(file_name)
            if len(questions) > 1
            else self.tr(
                "{0} does not say whether its sequence is circular, and the guess is "
                "unsure. Check it before the file opens."
            ).format(file_name)
        )

        self.table = QTableWidget(len(questions), 6)
        self.table.setHorizontalHeaderLabels(
            [
                self.tr("Sequence"),
                self.tr("Length"),
                self.tr("Topology"),
                self.tr("Molecule"),
                self.tr("Record type"),
                self.tr("Unsure because"),
            ]
        )
        style_table(self.table, characters=MAX_CHARACTERS_WIDE)  # reasons are sentences
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.NoSelection)
        # The choices are the combo boxes; the cells themselves take no focus.
        self.table.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.table.horizontalHeader().setStretchLastSection(True)

        self._topology: list[QComboBox] = []
        self._molecule: list[QComboBox] = []
        self._kind: list[QComboBox] = []
        for row, question in enumerate(questions):
            self._fill_row(row, question)
        self.table.resizeColumnsToContents()
        if self._kind:  # rows as high as the combo boxes in them
            height = self._kind[0].sizeHint().height() + SPACE_XS
            self.table.verticalHeader().setDefaultSectionSize(height)

        body, _layout = page(self.table)
        self.add_step(
            self.tr("Sequences"),
            body,
            help=intro
            + "\n\n"
            + self.tr(
                "The choice holds until the file is closed. To keep it, save the file "
                "as GenBank. Use Guesses opens the file as guessed."
            ),
            next_text=self.tr("Open"),
        )
        self.cancel_button.setText(self.tr("Use Guesses"))
        width = sum(self.table.columnWidth(c) for c in range(6)) + 2 * SPACE_XL + SPACE_L
        rows = self.table.verticalHeader().defaultSectionSize() * len(questions)
        self.resize(min(max(width, 600), 980), min(200 + rows, 600))

    def answers(self) -> list[PropertyAnswer]:
        """What the dialog says now, one answer per question."""
        return [
            PropertyAnswer(
                self._topology[row].currentData(),
                self._molecule[row].currentData(),
                self._kind[row].currentData(),
            )
            for row in range(len(self._questions))
        ]

    def set_answer(self, row: int, answer: PropertyAnswer) -> None:
        """Choose values in a row, as the user would."""
        for combo, value in (
            (self._topology[row], answer.topology),
            (self._molecule[row], answer.molecule_type),
            (self._kind[row], answer.kind),
        ):
            combo.setCurrentIndex(combo.findData(value))

    def _fill_row(self, row: int, question: PropertyQuestion) -> None:
        record, guess = question.record, question.guess
        name = QTableWidgetItem(record.name)
        name.setToolTip(record.description or record.name)
        self.table.setItem(row, self.COLUMN_NAME, name)
        length = QTableWidgetItem(QLocale().toString(len(record)))
        length.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.table.setItem(row, self.COLUMN_LENGTH, length)

        topology = self._combo(
            [(self.tr("Circular"), Topology.CIRCULAR), (self.tr("Linear"), Topology.LINEAR)],
            guess.topology,
        )
        molecule = self._combo(
            [(self.tr("DNA"), "DNA"), (self.tr("RNA"), "RNA")], guess.molecule_type
        )
        # The readers reject T and U together: a sequence with either is settled.
        molecule.setEnabled(not guess.molecule_sure)
        kind = self._combo(
            [
                (self.tr("Sequence"), RecordKind.SEQUENCE),
                (self.tr("Primer"), RecordKind.PRIMER),
                (self.tr("Sequencing read"), RecordKind.SEQUENCING_READ),
            ],
            question.kind.kind,
        )
        kind.setToolTip(self.tr("Guessed from: {0}").format(question.kind.reason))
        self.table.setCellWidget(row, self.COLUMN_TOPOLOGY, topology)
        self.table.setCellWidget(row, self.COLUMN_MOLECULE, molecule)
        self.table.setCellWidget(row, self.COLUMN_KIND, kind)
        self._topology.append(topology)
        self._molecule.append(molecule)
        self._kind.append(kind)

        reasons = []
        if not guess.topology_sure:
            reasons.append(guess.topology_reason)
        if not guess.molecule_sure:
            reasons.append(guess.molecule_reason)
        why = QTableWidgetItem("; ".join(reasons))
        why.setToolTip(why.text())
        self.table.setItem(row, self.COLUMN_WHY, why)

    @staticmethod
    def _combo(items: list[tuple[str, object]], current: object) -> QComboBox:
        combo = QComboBox()
        for text, value in items:
            combo.addItem(text, value)
        combo.setCurrentIndex(max(combo.findData(current), 0))
        return combo


def ask_in_dialog(file_name: str, parent: QWidget | None) -> Ask:
    """An ``ask`` for :func:`settle_properties` that shows :class:`PropertiesDialog`."""

    def ask(questions: list[PropertyQuestion]) -> list[PropertyAnswer] | None:
        dialog = PropertiesDialog(file_name, questions, parent)
        accepted = dialog.exec() == QDialog.DialogCode.Accepted
        answers = dialog.answers()
        dialog.deleteLater()
        return answers if accepted else None

    return ask
