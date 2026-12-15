"""The dialog for Golden Gate assembly: a destination vector, the parts that go into it and
the overhangs that join them. It designs the primers, builds the ring and opens it.

It collects input and shows results; the work is done in ``core/cloning/golden_gate.py``
through the :class:`~gui.primer_planning.PrimerPlanner`. Every part is amplified from a
region of an open record, with the enzyme's site and an overhang in the tails of its
primers; the overhang behind a part is the one in front of the next, so the list of parts
is also the order of the ring. Steps: the vector with its enzyme, the parts, what primer3
aims for, the pairs it found, and the construct with the amounts.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

from PySide6.QtCore import QCoreApplication, QLocale, Qt
from PySide6.QtGui import QPalette
from PySide6.QtWidgets import (
    QApplication,
    QComboBox,
    QFrame,
    QGridLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QScrollArea,
    QSpinBox,
    QTableWidgetItem,
    QToolButton,
    QWidget,
)

from core.analysis.restriction import Enzyme
from core.cloning.construct import Part
from core.cloning.golden_gate import (
    DEFAULT_PMOL,
    GoldenGatePlan,
    GoldenGatePrimerPair,
    check_overhangs,
    count_sites,
    type_iis,
)
from core.io import SequenceFileError
from core.messages import Message
from core.model import Primer, SequenceRecord
from gui.dialog_frame import StepDialog, form_layout, hint, page
from gui.i18n import message_text
from gui.icons import icon
from gui.primer_check_text import check_note, pair_lines, pair_summary
from gui.primer_dialogs import DesignSettingsBox, details_pane, result_table
from gui.primer_plan_dialogs import primer_table_text
from gui.primer_style import tm_text
from gui.sequence_view import sequence_font
from gui.settings import remember_size
from gui.spacing import SPACE_S

if TYPE_CHECKING:
    from gui.primer_planning import PrimerPlanner


def _tr(text: str) -> str:
    return QCoreApplication.translate("GoldenGateDialog", text)


def _count(value: int) -> str:
    return QLocale().toString(value)


def _site(text: str) -> str:
    return text.strip().upper()


@dataclass(frozen=True, slots=True)
class _Spec:
    """One part as the rows ask for it: the stretch of a record and the overhangs it gets."""

    name: str
    record: SequenceRecord
    start: int
    end: int
    left: str
    right: str


class _PartRow:
    """The widgets of one part, in the order of the columns."""

    def __init__(self, choices: list[tuple[str, SequenceRecord]]) -> None:
        self.source = QComboBox()
        self.source.addItems([label for label, _ in choices])
        self.start_box = QSpinBox()
        self.end_box = QSpinBox()
        self.name_edit = QLineEdit()
        self.left_label = QLabel()
        self.left_label.setFont(sequence_font())
        self.right_edit = QLineEdit()
        self.right_edit.setFont(sequence_font())
        self.right_edit.setMaxLength(8)
        self.right_edit.setFixedWidth(self.right_edit.fontMetrics().horizontalAdvance("W" * 10))
        self.remove_button = QToolButton()
        self.remove_button.setIcon(icon("delete"))
        self.remove_button.setAutoRaise(True)
        self.remove_button.setToolTip(_tr("Remove this part"))
        self.remove_button.setAccessibleName(_tr("Remove this part"))

    def widgets(self) -> list[QWidget]:
        return [
            self.source,
            self.start_box,
            self.end_box,
            self.name_edit,
            self.left_label,
            self.right_edit,
            self.remove_button,
        ]


class GoldenGateDialog(StepDialog):
    """Primers with type IIS tails for several parts, and the ring they make."""

    def __init__(self, planner: PrimerPlanner, parent: QWidget | None = None) -> None:
        super().__init__(_tr("Golden Gate Assembly"), parent)
        self.planner = planner
        self._choices = planner.vector_choices()
        self._enzymes = planner.golden_gate_enzymes()
        self.vector_part: Part | None = None
        self.plan: GoldenGatePlan | None = None
        self._designed: list[tuple[str, GoldenGatePrimerPair]] = []
        self.part_rows: list[_PartRow] = []

        self._build_vector_step()
        self._build_parts_step()
        self._build_primer_steps()
        self._build_construct_step()
        self.cancel_button.setText(self.tr("Close"))
        self.resize(920, 640)
        remember_size(self)
        self._update_vector()
        self._add_row()

    # ------------------------------------------------------------------ building

    def _build_vector_step(self) -> None:
        self.vector_combo = QComboBox()
        self.vector_combo.addItems([label for label, _ in self._choices])
        self.enzyme_combo = QComboBox()
        self.enzyme_combo.addItems([enzyme.name for enzyme in self._enzymes])
        self.enzyme_combo.setCurrentIndex(max(self.enzyme_combo.findText("BsaI"), 0))
        self.vector_note = hint()
        for combo in (self.vector_combo, self.enzyme_combo):
            combo.currentIndexChanged.connect(self._update_vector)
        form = form_layout()
        form.addRow(self.tr("Vector"), self.vector_combo)
        form.addRow(self.tr("Enzyme"), self.enzyme_combo)
        vector_page, layout = page()
        layout.addLayout(form)
        layout.addWidget(self.vector_note)
        layout.addStretch(1)
        self.VECTOR = self.add_step(
            self.tr("Vector"),
            vector_page,
            help=self.tr(
                "The destination vector is cut with the enzyme; the piece that holds none of "
                "its sites stays and gives the overhangs at which the parts join. Only enzymes "
                "of the chosen selection that cut beside their site and leave a 5' overhang "
                "are offered."
            ),
        )

    def _build_parts_step(self) -> None:
        self._grid = QGridLayout()
        self._grid.setHorizontalSpacing(SPACE_S)
        self._grid.setVerticalSpacing(SPACE_S)
        self._headers = [
            QLabel(text)
            for text in (
                self.tr("Part from"),
                self.tr("From"),
                self.tr("To"),
                self.tr("Name"),
                self.tr("In front"),
                self.tr("Behind"),
            )
        ]
        holder, holder_layout = page()
        holder_layout.addLayout(self._grid)
        self.add_part_button = QPushButton(self.tr("Add Part"))
        self.add_part_button.setAutoDefault(False)
        self.add_part_button.clicked.connect(self._add_row)
        holder_layout.addWidget(self.add_part_button, alignment=Qt.AlignmentFlag.AlignLeft)
        holder_layout.addStretch(1)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        scroll.setBackgroundRole(QPalette.ColorRole.Base)
        scroll.viewport().setBackgroundRole(QPalette.ColorRole.Base)
        scroll.setWidget(holder)
        self.parts_note = hint()
        parts_page, layout = page(scroll)
        layout.setStretch(0, 1)
        layout.addWidget(self.parts_note)
        self.PARTS = self.add_step(
            self.tr("Parts"),
            parts_page,
            help=self.tr(
                "Each part is amplified from the bases given, with the site of the enzyme and "
                "an overhang in the tail of each primer. The parts join in the order of this "
                "list: the overhang behind a part is the one in front of the next, and the "
                "last part ends in the overhang of the vector. Overhangs are written as the "
                "top strand of the construct reads them. Choose overhangs that are not "
                "palindromes, not the reverse complement of another and differ from every "
                "other in at least two bases; the set is checked as you type."
            ),
        )

    def _build_primer_steps(self) -> None:
        self.settings_box = DesignSettingsBox(
            self.planner.cloning_settings, region_options=False, pair_count=False
        )
        primers_page, primers_layout = page(self.settings_box)
        primers_layout.addStretch(1)
        self.PRIMERS = self.add_step(
            self.tr("Primers"),
            primers_page,
            help=self.tr(
                "Length and Tm are what primer3 aims for; it may go anywhere between the "
                "lowest and highest value. The Tm is that of the binding part, the tail "
                "does not count."
            ),
            next_text=self.tr("Design"),
        )
        self.table = result_table(
            [
                self.tr("Part"),
                self.tr("Forward"),
                self.tr("Tm"),
                self.tr("Reverse"),
                self.tr("Tm"),
                self.tr("On the sequence"),
                self.tr("Notes"),
            ]
        )
        self.table.setMinimumHeight(self.table.fontMetrics().lineSpacing() * 9)
        self.table.itemSelectionChanged.connect(self._show_details)
        self.details = details_pane()
        pairs_page, pairs_layout = page(self.table, self.details)
        pairs_layout.setStretch(0, 1)
        self.PAIRS = self.add_step(
            self.tr("Pairs"),
            pairs_page,
            help=self.tr(
                "One pair for each part, the one with the fewest problems. The tail of each "
                "primer holds the site of the enzyme and the overhang."
            )
            + "\n\n"
            + check_note(),
        )
        self.copy_button = QPushButton(self.tr("Copy"))
        self.copy_button.setToolTip(self.tr("Copy name and sequence of each primer, one per line"))
        self.copy_button.clicked.connect(self.copy)
        self.list_button = QPushButton(self.tr("Add to Primer List"))
        self.list_button.clicked.connect(self.add_to_list)

    def _build_construct_step(self) -> None:
        self.construct_table = result_table(
            [
                self.tr("Piece"),
                self.tr("Length"),
                self.tr("Amount (ng for {0} pmol)").format(QLocale().toString(DEFAULT_PMOL)),
            ]
        )
        self.construct_table.setMinimumHeight(self.construct_table.fontMetrics().lineSpacing() * 6)
        # The protocol note is one long line: it wraps, and the pane has room for it.
        self.construct_details = details_pane(fit=False)
        self.construct_details.setLineWrapMode(QPlainTextEdit.LineWrapMode.WidgetWidth)
        self.construct_details.setMinimumHeight(
            self.construct_details.fontMetrics().lineSpacing() * 7
        )
        self.name_edit = QLineEdit()
        self.name_edit.setPlaceholderText(self.tr("e.g. pDest-GFP"))
        self.name_edit.setMinimumWidth(240)
        name_row = form_layout()
        name_row.addRow(self.tr("Name"), self.name_edit)
        construct_page, layout = page(self.construct_table, self.construct_details)
        layout.setStretch(0, 1)
        layout.addSpacing(SPACE_S)
        layout.addLayout(name_row)
        self.CONSTRUCT = self.add_step(
            self.tr("Construct"),
            construct_page,
            help=self.tr(
                "The vector and the parts join in the order of their overhangs to a ring that "
                "must hold no site of the enzyme any more. The amounts are the same number of "
                "moles of every piece, which is one to one for insert and vector. The cycling "
                "programme is a note, not a calculation."
            ),
            next_text=self.tr("Open Construct"),
        )
        for button in (self.copy_button, self.list_button):
            self.add_footer_button(button, {self.PAIRS, self.CONSTRUCT})
            button.setEnabled(False)

    # ------------------------------------------------------------------ vector

    def enzyme(self) -> Enzyme | None:
        index = self.enzyme_combo.currentIndex()
        return self._enzymes[index] if 0 <= index < len(self._enzymes) else None

    def vector_record(self) -> SequenceRecord | None:
        index = self.vector_combo.currentIndex()
        return self._choices[index][1] if 0 <= index < len(self._choices) else None

    def _update_vector(self) -> None:
        self.vector_part = None
        record, enzyme = self.vector_record(), self.enzyme()
        if record is None:
            self.vector_note.setText(self.tr("Open the destination vector as a file first."))
        elif enzyme is None:
            self.vector_note.setText(
                self.tr("No enzyme of the chosen selection suits Golden Gate; choose another one.")
            )
        else:
            try:
                self.vector_part = self.planner.golden_gate_vector(record, enzyme)
            except ValueError as exc:
                self.vector_note.setText(message_text(exc))
            else:
                size = type_iis(enzyme).overhang
                self.vector_note.setText(
                    self.tr("{0} bp stay, between the overhangs {1} and {2}.").format(
                        _count(len(self.vector_part)),
                        self.vector_part.sequence[:size],
                        self.vector_part.sequence[-size:],
                    )
                )
        self._refresh_parts()

    # ------------------------------------------------------------------ parts

    def _add_row(self) -> None:
        row = _PartRow(self._choices)
        shown = self.planner.record()
        first = not self.part_rows
        if self.part_rows:  # it is no longer the last: its overhang is for the user to choose
            self.part_rows[-1].right_edit.clear()
        for index, (_, record) in enumerate(self._choices):
            if record is shown:
                row.source.setCurrentIndex(index)
        region = self.planner.insert_region() if first else None
        self.part_rows.append(row)
        self._use_source(row, region if region and region[0] < region[1] else None)
        row.source.currentIndexChanged.connect(lambda _index, row=row: self._use_source(row))
        row.remove_button.clicked.connect(lambda _checked=False, row=row: self._remove_row(row))
        for box in (row.start_box, row.end_box):
            box.valueChanged.connect(self._refresh_parts)
        row.right_edit.textEdited.connect(self._refresh_parts)
        self._place_rows()
        self._refresh_parts()

    def _use_source(self, row: _PartRow, region: tuple[int, int] | None = None) -> None:
        """Point a row at the record chosen in it: the whole record, or ``region``."""
        index = row.source.currentIndex()
        record = self._choices[index][1] if 0 <= index < len(self._choices) else None
        length = len(record) if record is not None else 1
        start, end = region or (0, length)
        for box in (row.start_box, row.end_box):
            box.setRange(1, max(length, 1))
        row.start_box.setValue(start + 1)
        row.end_box.setValue(max(end, 1))
        row.name_edit.setText(record.name if record is not None else "")
        self._refresh_parts()

    def _remove_row(self, row: _PartRow) -> None:
        self.part_rows.remove(row)
        for widget in row.widgets():
            self._grid.removeWidget(widget)
            widget.deleteLater()
        self._place_rows()
        self._refresh_parts()

    def _place_rows(self) -> None:
        for column, header in enumerate(self._headers):
            self._grid.addWidget(header, 0, column)
        for number, row in enumerate(self.part_rows, 1):
            for column, widget in enumerate(row.widgets()):
                self._grid.addWidget(widget, number, column)
            row.remove_button.setEnabled(len(self.part_rows) > 1)

    def _overhang_size(self) -> int:
        enzyme = self.enzyme()
        return type_iis(enzyme).overhang if enzyme is not None else 0

    def _refresh_parts(self) -> None:
        """Show the overhangs in front, and what is wrong with the set and the parts."""
        enzyme, vector, size = self.enzyme(), self.vector_part, self._overhang_size()
        left = vector.sequence[:size] if vector else ""
        previous = vector.sequence[-size:] if vector else ""
        for number, row in enumerate(self.part_rows):
            row.left_label.setText(previous)
            last = number == len(self.part_rows) - 1
            row.right_edit.setReadOnly(last)
            if last:
                row.right_edit.setText(left)
            previous = _site(row.right_edit.text())
        lines = []
        junctions = [left, vector.sequence[-size:] if vector else ""]
        junctions += [_site(row.right_edit.text()) for row in self.part_rows[:-1]]
        if vector and all(self._valid_overhang(site) for site in junctions):
            problems, warnings = check_overhangs(junctions)
            lines += [message_text(message) for message in (*problems, *warnings)]
        for row in self.part_rows:
            index = row.source.currentIndex()
            if enzyme is None or not 0 <= index < len(self._choices):
                continue
            part = self._choices[index][1].sequence[row.start_box.value() - 1 : row.end_box.value()]
            inside = len(count_sites(part, enzyme).cuts)
            if inside:
                lines.append(
                    message_text(
                        Message(
                            "golden_gate.site_inside",
                            part=row.name_edit.text().strip(),
                            count=inside,
                            enzyme=enzyme.name,
                        )
                    )
                )
        self.parts_note.setText("\n".join(lines))

    def _valid_overhang(self, site: str) -> bool:
        return len(site) == self._overhang_size() and set(site) <= set("ACGT")

    def specs(self) -> list[_Spec]:
        """The parts the rows ask for.

        Raises:
            ValueError: with what is wrong, in the language of the window.
        """
        enzyme, vector = self.enzyme(), self.vector_part
        if enzyme is None or vector is None or not self.part_rows:
            raise ValueError(self.tr("Choose the vector and the enzyme first."))
        size = self._overhang_size()
        names = [vector.name]
        specs: list[_Spec] = []
        previous = vector.sequence[-size:]
        for number, row in enumerate(self.part_rows):
            name = row.name_edit.text().strip()
            if not name or name in names:
                raise ValueError(self.tr("Give every part a name of its own."))
            names.append(name)
            start, end = row.start_box.value() - 1, row.end_box.value()
            if end <= start:
                raise ValueError(self.tr("{0}: the bases end before they start.").format(name))
            last = number == len(self.part_rows) - 1
            right = vector.sequence[:size] if last else _site(row.right_edit.text())
            if not self._valid_overhang(right):
                raise ValueError(
                    self.tr("Overhangs of {0} are {1} bases of A, C, G and T.").format(
                        enzyme.name, size
                    )
                )
            record = self._choices[row.source.currentIndex()][1]
            specs.append(_Spec(name, record, start, end, previous, right))
            previous = right
        problems, _ = check_overhangs(
            [vector.sequence[:size], vector.sequence[-size:], *(s.right for s in specs[:-1])]
        )
        if problems:
            raise ValueError(problems[0])
        return specs

    # ------------------------------------------------------------------ moving

    def leave_step(self, step: int) -> bool:
        if step == self.VECTOR and self.vector_part is None:
            self.set_message(self.vector_note.text(), warning=True)
            return False
        if step == self.PARTS:
            try:
                self.specs()
            except ValueError as exc:
                self.set_message(message_text(exc), warning=True)
                return False
        if step == self.PRIMERS:
            return self.run()
        return True

    def enter_step(self, step: int) -> None:
        self.next_button.setEnabled(True)
        if step == self.PARTS:
            self._refresh_parts()
        elif step == self.PAIRS:
            self.table.selectRow(0)
            self.set_message(
                self.tr("{0} pairs, one for each part.").format(_count(len(self._designed)))
            )
        elif step == self.CONSTRUCT:
            self._show_plan()

    def run(self) -> bool:
        """Design a pair for every part and fill the table; ``False`` if one has none."""
        enzyme = self.enzyme()
        try:
            specs = self.specs()
        except ValueError as exc:
            self.set_message(message_text(exc), warning=True)
            return False
        settings = self.settings_box.settings()
        designed: list[tuple[str, GoldenGatePrimerPair]] = []
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            for spec in specs:
                pairs = self.planner.design_golden_gate(
                    spec.record,
                    spec.start,
                    spec.end,
                    enzyme,
                    spec.left,
                    spec.right,
                    settings=settings,
                )
                if not pairs:
                    self.set_message(
                        self.tr("primer3 found no pair for {0}.").format(spec.name), warning=True
                    )
                    return False
                designed.append((spec.name, pairs[0]))
        except ValueError as exc:
            self.set_message(message_text(exc), warning=True)
            return False
        finally:
            QApplication.restoreOverrideCursor()
        self._designed = designed
        self.table.setRowCount(len(designed))
        for row, (name, design) in enumerate(designed):
            pair = design.pair
            for column, value in enumerate(
                [
                    name,
                    pair.forward.sequence,
                    tm_text(pair.forward.tm),
                    pair.reverse.sequence,
                    tm_text(pair.reverse.tm),
                    pair_summary(design.check) if design.check else "",
                    "; ".join(map(message_text, pair.all_problems)),
                ]
            ):
                item = QTableWidgetItem(value)
                if column in (1, 3):
                    item.setFont(sequence_font())
                self.table.setItem(row, column, item)
        self.list_button.setEnabled(True)
        self.copy_button.setEnabled(True)
        return True

    # ------------------------------------------------------------------ results

    def _show_details(self) -> None:
        rows = self.table.selectionModel().selectedRows()
        if not rows or not self._designed:
            self.details.clear()
            return
        name, design = self._designed[rows[0].row()]
        pair = design.pair
        lines = []
        if design.check is not None:
            lines += pair_lines(design.check, self.planner.conditions, (f"{name}-F", f"{name}-R"))
        if pair.all_problems:
            lines.append(
                self.tr("Problems: {0}").format("; ".join(map(message_text, pair.all_problems)))
            )
        lines.append(self.tr("Forward: 5'-{0}-3'").format(pair.forward.sequence))
        lines.append(self.tr("Reverse: 5'-{0}-3'").format(pair.reverse.sequence))
        self.details.setPlainText("\n".join(lines))

    def _plan(self, name: str) -> GoldenGatePlan:
        parts = [self.vector_part] + [design.part(part) for part, design in self._designed]
        return self.planner.plan_golden_gate(self.enzyme(), parts, name)

    def _show_plan(self) -> None:
        plan = self.plan = self._plan(self.name_edit.text().strip() or self.tr("construct"))
        self.construct_table.setRowCount(len(plan.amounts))
        for row, amount in enumerate(plan.amounts):
            for column, value in enumerate(
                [amount.name, _count(amount.bp), QLocale().toString(amount.ng, "f", 1)]
            ):
                self.construct_table.setItem(row, column, QTableWidgetItem(value))
        chain = ", ".join(
            f"{site} {name}" for site, name in zip(plan.overhangs, plan.order, strict=True)
        )
        lines = [self.tr("Order: {0}, then back to {1}").format(chain, plan.overhangs[0])]
        if plan.product is not None:
            lines.append(
                self.tr("Construct: {0} bp, circular").format(_count(len(plan.product.record)))
            )
        lines += [self.tr("Problem: {0}").format(message_text(m)) for m in plan.problems]
        lines += [self.tr("Warning: {0}").format(message_text(m)) for m in plan.warnings]
        lines += [message_text(note) for note in plan.notes]
        self.construct_details.setPlainText("\n".join(lines))
        ready = plan.product is not None and not plan.problems
        self.next_button.setEnabled(ready)
        if plan.problems:
            self.set_message(message_text(plan.problems[0]), warning=True)

    def primers(self) -> list[Primer]:
        what = self.tr("Golden Gate with {0}").format(self.enzyme().name)
        return [
            Primer(f"{name}-{end}", sequence, what)
            for name, design in self._designed
            for end, sequence in (
                ("F", design.pair.forward.sequence),
                ("R", design.pair.reverse.sequence),
            )
        ]

    def add_to_list(self) -> None:
        primers = self.primers()
        try:
            self.planner.add_to_primer_list(primers)
        except SequenceFileError as exc:
            QMessageBox.critical(self, self.windowTitle(), message_text(exc))
            return
        self.list_button.setEnabled(False)
        self.set_message(
            self.tr("Added {0} primers to the primer list.").format(_count(len(primers)))
        )

    def copy(self) -> None:
        QApplication.clipboard().setText(primer_table_text(self.primers()))

    def finish(self) -> None:
        name = self.name_edit.text().strip()
        if not name:
            self.set_message(self.tr("Give the construct a name."), warning=True)
            self.name_edit.setFocus()
            return
        plan = self._plan(name)
        if plan.product is not None and self.planner.open_construct(plan.product.record, self):
            self.accept()
