"""Dialogs for cloning primers: restriction sites, assembly overlaps and mutagenesis.

They collect input and show results; the work is done by the
:class:`~gui.primer_planning.PrimerPlanner` they are given, which calls
``core/cloning``. What the three have in common is in :class:`_CloningDialog`: the two
last steps, the settings primer3 aims for and the candidates with their details, the
name and the way onto the lab's primer list. Each dialog adds its own steps in front:
the enzymes, the vector, the change. What used to stand as explanations on the pages
sits behind the "?" of the step it belongs to.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, ClassVar

from PySide6.QtCore import QCoreApplication, QLocale, Qt
from PySide6.QtWidgets import (
    QApplication,
    QComboBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QRadioButton,
    QSpinBox,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from core.analysis.restriction import Enzyme
from core.cloning.assembly import MAX_OVERLAP, MIN_OVERLAP, AssemblyPrimerPair
from core.cloning.mutagenesis import ChangeKind, MutagenesisDesign, SilentChange, SilentGoal
from core.cloning.primers import TailedPair
from core.cloning.restriction_cloning import EnzymeSuitability, RestrictionPrimerPair
from core.io import SequenceFileError
from core.model import Primer, SequenceRecord, parse_bases
from gui.cut_text import end_text
from gui.dialog_frame import StepDialog, form_layout, hint, page, range_row
from gui.i18n import message_text
from gui.primer_check_text import check_note, pair_lines, pair_summary
from gui.primer_dialogs import DesignSettingsBox, details_pane, result_table
from gui.primer_plan_dialogs import primer_table_text
from gui.primer_style import tm_text
from gui.sequence_view import sequence_font
from gui.settings import MAX_EXTRA_BASES, remember_size
from gui.spacing import SPACE_S, SPACE_XL

if TYPE_CHECKING:
    from core.cloning.gateway import GatewayPrimerPair
    from gui.primer_planning import PrimerPlanner


#: How many silent solutions are shown; about as many rows as the table holds.
SILENT_SOLUTIONS = 6


def _tr(text: str) -> str:
    return QCoreApplication.translate("CloningDialogs", text)


def _count(value: int) -> str:
    return QLocale().toString(value)


def _shorten(bases: str, keep: int = 12) -> str:
    """A long stretch as its two ends and its length, so a preview stays on one line."""
    if len(bases) <= 2 * keep + 1:
        return bases
    return f"{bases[:keep]}\u2026{bases[-keep:]} ({_count(len(bases))} bp)"


def region_text(region: tuple[int, int] | None) -> str:
    if region is None:
        return _tr("nothing selected")
    return f"{region[0] + 1}..{region[1]}"


class _CloningDialog(StepDialog):
    """What the cloning dialogs share: the primer settings, the candidates with their
    details, the name and the primer list. ``add_primer_steps`` puts those two steps
    behind the steps a dialog adds itself."""

    columns: ClassVar[list[str]] = []
    needs_region = True

    def __init__(self, planner: PrimerPlanner, title: str, parent: QWidget | None = None) -> None:
        region = planner.insert_region()
        facts = region_text(region) if self.needs_region and region is not None else ""
        super().__init__(title, parent, facts=facts)
        self.planner = planner
        self.region = region
        self._result_note = ""
        self.settings_box = DesignSettingsBox(
            planner.cloning_settings, region_options=False, pair_count=False
        )
        self.table = result_table(self.columns)
        # Room for about six candidates, so the table is not squeezed to one row.
        self.table.setMinimumHeight(self.table.fontMetrics().lineSpacing() * 9)
        self.table.itemSelectionChanged.connect(self._show_details)
        self.details = details_pane()
        self.name_edit = QLineEdit()
        self.name_edit.setPlaceholderText(self.tr("e.g. tetA"))
        self.name_edit.setMinimumWidth(240)
        self.name_edit.textChanged.connect(lambda: self.set_message(""))
        self.copy_button = QPushButton(self.tr("Copy"))
        self.copy_button.setToolTip(self.tr("Copy name and sequence of each primer, one per line"))
        self.copy_button.clicked.connect(self.copy)
        self.cancel_button.setText(self.tr("Close"))
        if self.needs_region and self.region is None:
            self.set_message(self.tr("Select the region to amplify first."), warning=True)

    # -- building

    def add_primer_steps(self, note: str) -> None:
        """The last two steps: what primer3 aims for, then the pairs it found."""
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
        name_row = form_layout()
        name_row.addRow(self.tr("Name"), self.name_edit)
        pairs_page, pairs_layout = page(self.table, self.details)
        pairs_layout.setStretch(0, 1)
        pairs_layout.addSpacing(SPACE_S)
        pairs_layout.addLayout(name_row)
        self.PAIRS = self.add_step(
            self.tr("Pairs"),
            pairs_page,
            help=note + "\n\n" + check_note(),
            next_text=self.tr("Add to Primer List"),
        )
        self.add_footer_button(self.copy_button, {self.PAIRS})
        self.copy_button.setEnabled(False)
        self.resize(920, 640)
        remember_size(self)

    # -- moving

    def leave_step(self, step: int) -> bool:
        if step == self.PRIMERS:
            return self.run()
        return True

    def note_result(self, text: str) -> None:
        """What the design came to. Kept, because moving to the pairs clears the footer."""
        self._result_note = text
        self.set_message(text)

    def enter_step(self, step: int) -> None:
        if step == self.PAIRS:
            self.set_message(self._result_note)
            self._show_details()
        else:
            self.next_button.setEnabled(not self.needs_region or self.region is not None)

    def finish(self) -> None:
        if self.add_to_list():
            self.accept()

    # -- what the subclasses fill in

    def run(self) -> bool:
        """Design with what was entered and fill the table; ``False`` (with the reason in
        the footer) if nothing came of it."""
        raise NotImplementedError

    def selected_pair(self) -> TailedPair | None:
        raise NotImplementedError

    def selected_check(self):
        raise NotImplementedError

    def what(self) -> str:
        """How the primers are described in the primer list."""
        return self.tr("cloning primer")

    # -- results

    def _show_details(self) -> None:
        pair = self.selected_pair()
        if self.current_step() == self.PAIRS:
            self.next_button.setEnabled(pair is not None)
        self.copy_button.setEnabled(pair is not None)
        self.details.setVisible(pair is not None)
        if pair is None:
            self.details.clear()
            return
        lines = []
        check = self.selected_check()
        if check is not None:
            lines += pair_lines(check, self.planner.conditions)
        if pair.all_problems:
            lines.append(
                self.tr("Problems: {0}").format("; ".join(map(message_text, pair.all_problems)))
            )
        lines.append(self.tr("Forward: 5'-{0}-3'").format(pair.forward.sequence))
        lines.append(self.tr("Reverse: 5'-{0}-3'").format(pair.reverse.sequence))
        self.details.setPlainText("\n".join(lines))

    def primers(self) -> list[Primer]:
        pair = self.selected_pair()
        if pair is None:
            return []
        name = self.name_edit.text().strip() or self.tr("primer")
        return self.planner.cloning_primers(pair, name, self.what())

    def add_to_list(self) -> bool:
        if not self.name_edit.text().strip():
            self.set_message(self.tr("Give the pair a name."), warning=True)
            self.name_edit.setFocus()
            return False
        primers = self.primers()
        if not primers:
            return False
        try:
            self.planner.add_to_primer_list(primers)
        except SequenceFileError as exc:
            QMessageBox.critical(self, self.windowTitle(), message_text(exc))
            return False
        self.set_message(
            self.tr("Added {0} and {1} to the primer list.").format(
                primers[0].name, primers[1].name
            )
        )
        return True

    def copy(self) -> None:
        QApplication.clipboard().setText(primer_table_text(self.primers()))

    def _fill_row(self, row: int, values: list[str]) -> None:
        for column, value in enumerate(values):
            item = QTableWidgetItem(value)
            if column in (0, 2):
                item.setFont(sequence_font())
            self.table.setItem(row, column, item)

    def _tail_row(self, pair: TailedPair) -> list[str]:
        return [
            f"{len(pair.forward.tail)} + {len(pair.forward.annealed)} nt",
            tm_text(pair.forward.tm),
            f"{len(pair.reverse.tail)} + {len(pair.reverse.annealed)} nt",
            tm_text(pair.reverse.tm),
        ]


class _VectorBox(QWidget):
    """Pick a vector from the open files and say where it is opened: a form of its own,
    with the chosen vector named under it. A dialog may add rows to ``form``, and
    disable the whole box when it is not cloning into a vector."""

    def __init__(self, planner: PrimerPlanner, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.planner = planner
        self.combo = QComboBox()
        self._records: list[SequenceRecord] = []
        for label, record in planner.vector_choices():
            self.combo.addItem(label)
            self._records.append(record)
        self.start_box = QSpinBox()
        self.end_box = QSpinBox()
        for box in (self.start_box, self.end_box):
            box.setRange(1, 1_000_000)
        self.combo.currentIndexChanged.connect(self._fit_to_vector)
        self.details = hint()
        self.form = form_layout()
        self.form.addRow(_tr("Vector"), self.combo)
        self.form.addRow(_tr("Replace bases"), range_row(self.start_box, self.end_box))
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(SPACE_S)
        layout.addLayout(self.form)
        layout.addWidget(self.details)
        self._fit_to_vector()

    def record(self) -> SequenceRecord | None:
        index = self.combo.currentIndex()
        return self._records[index] if 0 <= index < len(self._records) else None

    def _fit_to_vector(self) -> None:
        record = self.record()
        if record is None:
            self.details.setText(_tr("No sequence is open to use as a vector."))
            return
        length = len(record)
        for box in (self.start_box, self.end_box):
            box.setMaximum(length)
        self.start_box.setValue(min(self.start_box.value(), length))
        self.end_box.setValue(min(max(self.end_box.value(), self.start_box.value()), length))
        self.details.setText(
            _tr("{0}, {1} bp, {2}").format(
                record.name,
                _count(length),
                _tr("circular") if record.is_circular else _tr("linear"),
            )
        )

    def stretch(self) -> tuple[int, int]:
        """The stretch that makes way, as 0-based half-open positions."""
        return self.start_box.value() - 1, self.end_box.value()

    def backbone(self) -> str:
        """Raises ``ValueError`` if no vector is chosen or the stretch does not fit."""
        record = self.record()
        if record is None:
            raise ValueError(_tr("Open the vector as a file first."))
        return self.planner.backbone_of(record, *self.stretch())


class RestrictionCloningDialog(_CloningDialog):
    """Primers that add a restriction site and the bases in front of it."""

    columns: ClassVar[list[str]] = [
        _tr("Forward"),
        _tr("Tm"),
        _tr("Reverse"),
        _tr("Tm"),
        _tr("Ends"),
        _tr("On the sequence"),
        _tr("Notes"),
    ]

    def __init__(self, planner: PrimerPlanner, parent: QWidget | None = None) -> None:
        super().__init__(planner, _tr("Cloning Primers with Restriction Sites"), parent)
        self._designs: list[RestrictionPrimerPair] = []
        self._rated: list[EnzymeSuitability] = []

        self.forward_combo = QComboBox()
        self.reverse_combo = QComboBox()
        self.forward_extra = self._extra_box(planner.restriction_extra[0])
        self.reverse_extra = self._extra_box(planner.restriction_extra[1])
        self.enzyme_note = hint()

        enzyme_form = form_layout()
        for label, combo, extra in (
            (self.tr("Forward (5' end)"), self.forward_combo, self.forward_extra),
            (self.tr("Reverse (3' end)"), self.reverse_combo, self.reverse_extra),
        ):
            row = QHBoxLayout()
            row.setSpacing(SPACE_S)
            row.addWidget(combo, stretch=1)
            row.addWidget(QLabel(self.tr("extra bases")))
            row.addWidget(extra)
            enzyme_form.addRow(label, row)
        enzyme_page, enzyme_layout = page()
        enzyme_layout.addLayout(enzyme_form)
        enzyme_layout.addWidget(self.enzyme_note)
        enzyme_layout.addStretch(1)
        self.ENZYMES = self.add_step(
            self.tr("Enzymes"),
            enzyme_page,
            help=self.tr(
                "Only enzymes that do not cut the insert are offered. The extra bases keep "
                "the enzyme away from the very end of the product; six is the usual advice."
            ),
        )

        self.insert_only = QRadioButton(self.tr("Insert only"))
        self.into_vector = QRadioButton(self.tr("Into a vector"))
        self.insert_only.setChecked(True)
        self.vector_box = _VectorBox(planner, self)
        self.vector_box.setEnabled(False)
        self.into_vector.toggled.connect(self.vector_box.setEnabled)
        self.into_vector.toggled.connect(self._rate)
        self.vector_box.combo.currentIndexChanged.connect(self._rate)
        # Indented, so that the form plainly belongs to the second choice.
        self.vector_box.setContentsMargins(SPACE_XL, 0, 0, 0)
        vector_page, vector_layout = page(self.insert_only, self.into_vector, self.vector_box)
        vector_layout.addStretch(1)
        self.VECTOR = self.add_step(
            self.tr("Vector"),
            vector_page,
            help=self.tr(
                "With a vector, only enzymes that cut it exactly once are offered, and the "
                "stretch given makes way for the insert; give the same base twice to open "
                "the vector without removing anything. Without one, every enzyme that "
                "leaves the insert whole is offered."
            ),
        )
        self.add_primer_steps(
            self.tr(
                "The product is cut at both ends, so it goes into a vector cut with the "
                "same enzymes."
            )
        )
        self._rate()

    def _extra_box(self, value: int) -> QSpinBox:
        box = QSpinBox()
        box.setRange(0, MAX_EXTRA_BASES)
        box.setValue(value)
        box.setSuffix(" nt")
        return box

    def _vector(self) -> SequenceRecord | None:
        return self.vector_box.record() if self.into_vector.isChecked() else None

    def _rate(self) -> None:
        if self.region is None:
            return
        try:
            insert = self.planner.insert_sequence(self.region)
        except ValueError as exc:
            self.set_message(message_text(exc), warning=True)
            return
        self._rated = self.planner.rate_cloning_enzymes(insert, self._vector())
        suitable = [entry for entry in self._rated if entry.is_suitable]
        for combo in (self.forward_combo, self.reverse_combo):
            current = combo.currentText()
            combo.clear()
            for entry in suitable:
                combo.addItem(entry.enzyme.name)
            if current:
                combo.setCurrentIndex(max(combo.findText(current), 0))
        if len(suitable) > 1 and self.reverse_combo.currentIndex() == 0:
            self.reverse_combo.setCurrentIndex(1)
        unusable = len(self._rated) - len(suitable)
        self.enzyme_note.setText(
            self.tr(
                "{0} of {1} enzymes fit; {2} cut the insert or do not suit this method."
            ).format(len(suitable), len(self._rated), unusable)
        )

    def _enzyme(self, combo: QComboBox) -> Enzyme | None:
        name = combo.currentText()
        return next((e.enzyme for e in self._rated if e.enzyme.name == name), None)

    def leave_step(self, step: int) -> bool:
        if step == self.ENZYMES and (
            self._enzyme(self.forward_combo) is None or self._enzyme(self.reverse_combo) is None
        ):
            self.set_message(self.tr("Choose an enzyme for each end."), warning=True)
            return False
        if (
            step == self.VECTOR
            and self.into_vector.isChecked()
            and self.vector_box.record() is None
        ):
            self.set_message(self.tr("Open the vector as a file first."), warning=True)
            return False
        return super().leave_step(step)

    def run(self) -> bool:
        forward, reverse = self._enzyme(self.forward_combo), self._enzyme(self.reverse_combo)
        if self.region is None or forward is None or reverse is None:
            self.set_message(self.tr("Choose an enzyme for each end."), warning=True)
            return False
        try:
            designs = self.planner.design_restriction(
                self.region,
                forward,
                reverse,
                forward_extra=self.forward_extra.value(),
                reverse_extra=self.reverse_extra.value(),
                settings=self.settings_box.settings(),
            )
        except ValueError as exc:
            self.set_message(message_text(exc), warning=True)
            return False
        return self.show_designs(designs)

    def show_designs(self, designs: list[RestrictionPrimerPair]) -> bool:
        self._designs = designs
        self.table.setRowCount(len(designs))
        for row, design in enumerate(designs):
            pair = design.pair
            ends = self.tr("{0} / {1}").format(
                end_text(design.forward_end.end_kind, design.forward_end.overhang),
                end_text(design.reverse_end.end_kind, design.reverse_end.overhang),
            )
            self._fill_row(
                row,
                [
                    pair.forward.sequence,
                    tm_text(pair.forward.tm),
                    pair.reverse.sequence,
                    tm_text(pair.reverse.tm),
                    ends,
                    pair_summary(design.check) if design.check else "",
                    "; ".join(map(message_text, pair.all_problems)),
                ],
            )
        if not designs:
            self.set_message(self.tr("primer3 found no pair."), warning=True)
            return False
        self.table.selectRow(0)
        self.note_result(
            self.tr("The two ends differ: the insert can only go in one way round.")
            if designs[0].compatible_ends
            else self.tr("The two ends fit each other: the insert can go in either way round.")
        )
        return True

    def _selected(self) -> RestrictionPrimerPair | None:
        rows = self.table.selectionModel().selectedRows()
        return self._designs[rows[0].row()] if rows and self._designs else None

    def selected_pair(self) -> TailedPair | None:
        design = self._selected()
        return design.pair if design else None

    def selected_check(self):
        design = self._selected()
        return design.check if design else None

    def what(self) -> str:
        design = self._selected()
        if design is None:
            return self.tr("cloning primer")
        return self.tr("cloning with {0}/{1}").format(
            design.forward_enzyme.name, design.reverse_enzyme.name
        )


class AssemblyPrimersDialog(_CloningDialog):
    """Primers whose tails are the ends of a linearised vector (Gibson, HiFi)."""

    columns: ClassVar[list[str]] = [
        _tr("Forward"),
        _tr("Tm"),
        _tr("Reverse"),
        _tr("Tm"),
        _tr("Product"),
        _tr("On the sequence"),
        _tr("Notes"),
    ]

    def __init__(self, planner: PrimerPlanner, parent: QWidget | None = None) -> None:
        super().__init__(planner, _tr("Cloning Primers with Gibson/HiFi Overlaps"), parent)
        self._designs: list[AssemblyPrimerPair] = []
        self.vector_box = _VectorBox(planner, self)
        self.vector_box.combo.currentIndexChanged.connect(lambda: self.set_message(""))
        self.overlap_box = QSpinBox()
        self.overlap_box.setRange(MIN_OVERLAP, MAX_OVERLAP)
        self.overlap_box.setValue(planner.overlap)
        self.overlap_box.setSuffix(" nt")
        self.vector_box.form.addRow(self.tr("Overlap with the vector"), self.overlap_box)

        vector_page, vector_layout = page(self.vector_box)
        vector_layout.addStretch(1)
        self.VECTOR = self.add_step(
            self.tr("Vector"),
            vector_page,
            help=self.tr(
                "The insert goes where the stretch is taken out; give the same base twice "
                "to open the vector without removing anything. Each primer carries one end "
                "of the vector, so the product ends in what the vector ends in. 20 to 25 "
                "bases of overlap are usual."
            ),
        )
        self.add_primer_steps(
            self.tr("The overlaps are assembled by the exonuclease; no enzyme site is needed.")
        )

    def leave_step(self, step: int) -> bool:
        if step == self.VECTOR and self.vector_box.record() is None:
            self.set_message(self.tr("Open the vector as a file first."), warning=True)
            return False
        return super().leave_step(step)

    def run(self) -> bool:
        if self.region is None:
            return False
        try:
            backbone = self.vector_box.backbone()
            designs = self.planner.design_assembly(
                self.region,
                backbone,
                overlap=self.overlap_box.value(),
                settings=self.settings_box.settings(),
            )
        except ValueError as exc:
            self.set_message(message_text(exc), warning=True)
            return False
        return self.show_designs(designs)

    def show_designs(self, designs: list[AssemblyPrimerPair]) -> bool:
        self._designs = designs
        self.table.setRowCount(len(designs))
        for row, design in enumerate(designs):
            pair = design.pair
            self._fill_row(
                row,
                [
                    pair.forward.sequence,
                    tm_text(pair.forward.tm),
                    pair.reverse.sequence,
                    tm_text(pair.reverse.tm),
                    self.tr("{0} bp assembled").format(_count(len(design.assembled))),
                    pair_summary(design.check) if design.check else "",
                    "; ".join(map(message_text, pair.all_problems)),
                ],
            )
        if not designs:
            self.set_message(self.tr("primer3 found no pair."), warning=True)
            return False
        self.table.selectRow(0)
        self.note_result(
            self.tr("Overlaps of {0} bases, Tm {1} and {2}.").format(
                len(designs[0].upstream),
                tm_text(designs[0].upstream.tm),
                tm_text(designs[0].downstream.tm),
            )
        )
        return True

    def _selected(self) -> AssemblyPrimerPair | None:
        rows = self.table.selectionModel().selectedRows()
        return self._designs[rows[0].row()] if rows and self._designs else None

    def selected_pair(self) -> TailedPair | None:
        design = self._selected()
        return design.pair if design else None

    def selected_check(self):
        design = self._selected()
        return design.check if design else None

    def _show_details(self) -> None:
        super()._show_details()
        design = self._selected()
        if design is None:
            return
        upstream, downstream = design.junctions
        text = self.details.toPlainText()
        self.details.setPlainText(
            self.tr("Joins (vector | insert): {0} and {1}").format(upstream, downstream)
            + "\n"
            + text
        )

    def what(self) -> str:
        return self.tr("Gibson/HiFi cloning")


class GatewayPrimersDialog(_CloningDialog):
    """Primers whose tails are the attB sites a Gateway BP reaction recombines."""

    columns: ClassVar[list[str]] = [
        _tr("Forward"),
        _tr("Tm"),
        _tr("Reverse"),
        _tr("Tm"),
        _tr("Product"),
        _tr("On the sequence"),
        _tr("Notes"),
    ]

    def __init__(self, planner: PrimerPlanner, parent: QWidget | None = None) -> None:
        super().__init__(planner, _tr("Cloning Primers with attB Tails (Gateway BP)"), parent)
        self._designs: list[GatewayPrimerPair] = []
        self.add_primer_steps(
            self.tr(
                "Each tail is attB1 or attB2 and four G in front of it, as Hartley et al. "
                "(2000) print them. The product carries attB1 at one end and attB2 at the "
                "other, which is what a BP reaction with a donor takes; the sites in that "
                "donor are not needed here."
            )
        )

    def run(self) -> bool:
        if self.region is None:
            return False
        try:
            designs = self.planner.design_gateway(
                self.region, settings=self.settings_box.settings()
            )
        except ValueError as exc:
            self.set_message(message_text(exc), warning=True)
            return False
        return self.show_designs(designs)

    def show_designs(self, designs: list[GatewayPrimerPair]) -> bool:
        self._designs = designs
        self.table.setRowCount(len(designs))
        for row, design in enumerate(designs):
            pair = design.pair
            self._fill_row(
                row,
                [
                    pair.forward.sequence,
                    tm_text(pair.forward.tm),
                    pair.reverse.sequence,
                    tm_text(pair.reverse.tm),
                    self.tr("{0} bp with the tails").format(_count(len(pair.product))),
                    pair_summary(design.check) if design.check else "",
                    "; ".join(map(message_text, pair.all_problems)),
                ],
            )
        if not designs:
            self.set_message(self.tr("primer3 found no pair."), warning=True)
            return False
        self.table.selectRow(0)
        self.note_result(
            self.tr("Tails of {0} bases; the product is {1} bp.").format(
                len(designs[0].pair.forward.tail), _count(len(designs[0].pair.product))
            )
        )
        return True

    def _selected(self) -> GatewayPrimerPair | None:
        rows = self.table.selectionModel().selectedRows()
        return self._designs[rows[0].row()] if rows and self._designs else None

    def selected_pair(self) -> TailedPair | None:
        design = self._selected()
        return design.pair if design else None

    def selected_check(self):
        design = self._selected()
        return design.check if design else None

    def what(self) -> str:
        return self.tr("Gateway BP cloning")


class MutagenesisDialog(_CloningDialog):
    """Back-to-back primers that change, insert or delete bases (Q5 SDM style), or put a
    restriction site into a gene and take one out of it without changing the protein."""

    columns: ClassVar[list[str]] = [
        _tr("Forward"),
        _tr("Tm"),
        _tr("Reverse"),
        _tr("Tm"),
        _tr("Change"),
        _tr("On the sequence"),
        _tr("Notes"),
    ]
    needs_region = False

    def __init__(self, planner: PrimerPlanner, parent: QWidget | None = None) -> None:
        super().__init__(planner, _tr("Mutagenesis Primers"), parent)
        self._designs: list[MutagenesisDesign] = []
        self._changes: list[SilentChange] = []
        record = planner.record()
        length = len(record) if record is not None else 1

        self.kind_combo = QComboBox()
        for label, kind in (
            (self.tr("Replace bases"), ChangeKind.SUBSTITUTION),
            (self.tr("Insert bases"), ChangeKind.INSERTION),
            (self.tr("Delete bases"), ChangeKind.DELETION),
            (self.tr("Add a site, silently"), SilentGoal.ADD),
            (self.tr("Remove a site, silently"), SilentGoal.REMOVE),
        ):
            self.kind_combo.addItem(label, kind)
        self.start_box = QSpinBox()
        self.end_box = QSpinBox()
        for box in (self.start_box, self.end_box):
            box.setRange(1, max(length, 1))
        if self.region is not None:
            self.start_box.setValue(self.region[0] + 1)
            self.end_box.setValue(max(self.region[1], self.region[0] + 1))
        self.start_label = QLabel()
        self.to_label = QLabel("\u2013")
        self.replacement_edit = QLineEdit()
        self.replacement_edit.setFont(sequence_font())
        self.replacement_edit.setPlaceholderText(self.tr("the new bases"))
        self._enzymes = planner.enzymes()
        self.enzyme_combo = QComboBox()
        for enzyme in self._enzymes:
            self.enzyme_combo.addItem(enzyme.name)
        self.enzyme_label = QLabel(self.tr("Enzyme"))
        self.preview = details_pane(fit=False)
        self.preview.setFixedHeight(self.preview.fontMetrics().lineSpacing() * 2 + 3 * SPACE_S)
        # Two lines, shortened to fit: scrollbars would only eat one of them.
        off = Qt.ScrollBarPolicy.ScrollBarAlwaysOff
        self.preview.setHorizontalScrollBarPolicy(off)
        self.preview.setVerticalScrollBarPolicy(off)
        self.kind_combo.currentIndexChanged.connect(self._kind_changed)
        for widget in (self.start_box, self.end_box):
            widget.valueChanged.connect(self._describe)
        self.replacement_edit.textChanged.connect(self._describe)
        self.enzyme_combo.currentIndexChanged.connect(self._describe)

        form = form_layout()
        form.addRow(self.tr("What"), self.kind_combo)
        row = QHBoxLayout()
        row.setSpacing(SPACE_S)
        row.addWidget(self.start_box)
        row.addWidget(self.to_label)
        row.addWidget(self.end_box)
        row.addStretch(1)
        form.addRow(self.start_label, row)
        self.replacement_label = QLabel(self.tr("With"))
        form.addRow(self.replacement_label, self.replacement_edit)
        form.addRow(self.enzyme_label, self.enzyme_combo)
        change_page, change_layout = page()
        change_layout.addLayout(form)
        change_layout.addSpacing(SPACE_S)
        change_layout.addWidget(self.preview)
        change_layout.addStretch(1)
        self.CHANGE = self.add_step(
            self.tr("Change"),
            change_page,
            help=self.tr(
                "The positions are those of the sequence shown; an insertion puts the new "
                "bases in front of the base given and removes nothing. Long changes are "
                "shared between the two primers. A silent change needs a stretch inside a "
                "CDS: every codon it touches may become another codon of the same residue, "
                "so the protein stays as it is. Removing takes out every site of the "
                "enzyme in the stretch, adding puts in one."
            ),
        )
        self.add_primer_steps(
            self.tr(
                "The two primers meet at the change and point away from each other; the new "
                "bases ride on their 5' ends. The product is ligated and the template "
                "digested afterwards (a KLD step)."
            )
        )
        self._kind_changed()

    def kind(self) -> ChangeKind | None:
        """What is to be changed, or ``None`` for a silent change."""
        data = self.kind_combo.currentData()
        return data if isinstance(data, ChangeKind) else None

    def goal(self) -> SilentGoal | None:
        """What a silent change is to achieve, or ``None`` for an ordinary change."""
        data = self.kind_combo.currentData()
        return data if isinstance(data, SilentGoal) else None

    def enzyme(self) -> Enzyme | None:
        index = self.enzyme_combo.currentIndex()
        return self._enzymes[index] if 0 <= index < len(self._enzymes) else None

    def _kind_changed(self) -> None:
        kind = self.kind()
        silent = self.goal() is not None
        inserting = kind is ChangeKind.INSERTION
        bases = kind is ChangeKind.SUBSTITUTION
        self.start_label.setText(self.tr("Before base") if inserting else self.tr("Bases"))
        self.end_box.setVisible(not inserting)
        self.to_label.setVisible(not inserting)
        self.replacement_edit.setVisible(inserting or bases)
        self.replacement_label.setVisible(inserting or bases)
        self.enzyme_combo.setVisible(silent)
        self.enzyme_label.setVisible(silent)
        self._describe()

    def change(self) -> tuple[int, int, str]:
        """The change entered: start and end 0-based half-open, and the new bases.

        An insertion puts the bases before the base shown, so it removes nothing
        (``start == end``); a deletion has no new bases, and neither has the stretch a
        silent change works in.
        """
        kind = self.kind()
        start = self.start_box.value() - 1
        if kind is ChangeKind.INSERTION:
            return start, start, parse_bases(self.replacement_edit.text())
        end = max(self.end_box.value(), start + 1)
        if kind is ChangeKind.SUBSTITUTION:
            return start, end, parse_bases(self.replacement_edit.text())
        return start, end, ""

    def _describe(self) -> None:
        try:
            start, end, replacement = self.change()
        except ValueError as exc:
            self.preview.setPlainText(message_text(exc))
            return
        if self.goal() is not None:
            self.preview.setPlainText(self._silent_preview(start, end))
            return
        if end == start and not replacement:
            self.preview.setPlainText(self.tr("Nothing would change."))
            return
        record = self.planner.record()
        if record is None:
            return
        before = record.sequence[max(start - 15, 0) : start]
        after = record.sequence[end : end + 15]
        old = _shorten(record.sequence[start:end])
        was, is_now = self.tr("before"), self.tr("after")
        width = max(len(was), len(is_now))  # the bases line up
        self.preview.setPlainText(
            f"{was:<{width}}: ...{before}[{old}]{after}...\n"
            f"{is_now:<{width}}: ...{before}[{_shorten(replacement)}]{after}..."
        )

    def _silent_preview(self, start: int, end: int) -> str:
        """The stretch the silent change may work in, and what is looked for in it."""
        record = self.planner.record()
        enzyme = self.enzyme()
        if record is None or enzyme is None:
            return self.tr("Choose an enzyme.")
        before = record.sequence[max(start - 15, 0) : start]
        after = record.sequence[end : end + 15]
        found = self.tr("{0} reads {1}; the protein stays as it is.").format(
            enzyme.name, enzyme.site
        )
        return f"...{before}[{_shorten(record.sequence[start:end])}]{after}...\n{found}"

    def leave_step(self, step: int) -> bool:
        if step == self.CHANGE:
            try:
                start, end, replacement = self.change()
            except ValueError as exc:
                self.set_message(message_text(exc), warning=True)
                return False
            if self.goal() is not None:
                if self.enzyme() is None:
                    self.set_message(self.tr("Choose an enzyme."), warning=True)
                    return False
            elif end == start and not replacement:
                self.set_message(self.tr("Nothing would change."), warning=True)
                return False
        return super().leave_step(step)

    def run(self) -> bool:
        goal, enzyme = self.goal(), self.enzyme()
        if goal is not None and enzyme is None:
            self.set_message(self.tr("Choose an enzyme."), warning=True)
            return False
        try:
            start, end, replacement = self.change()
            if goal is not None and enzyme is not None:
                found = self.planner.design_silent(
                    start,
                    end,
                    enzyme,
                    goal,
                    settings=self.settings_box.settings(),
                    limit=SILENT_SOLUTIONS,
                )
                self._changes = [change for change, _ in found]
                self._designs = [design for _, design in found]
            else:
                self._changes = []
                self._designs = [
                    self.planner.design_mutagenesis(
                        start, end, replacement, settings=self.settings_box.settings()
                    )
                ]
        except ValueError as exc:
            self.set_message(message_text(exc), warning=True)
            self.table.setRowCount(0)
            self._designs = []
            self._changes = []
            return False
        self.show_designs()
        return True

    def show_designs(self) -> None:
        self.table.setRowCount(len(self._designs))
        for row, design in enumerate(self._designs):
            pair = design.pair
            self._fill_row(
                row,
                [
                    pair.forward.sequence,
                    tm_text(pair.forward.tm),
                    pair.reverse.sequence,
                    tm_text(pair.reverse.tm),
                    self._what_changes(row),
                    pair_summary(design.check) if design.check else "",
                    "; ".join(map(message_text, pair.all_problems)),
                ],
            )
        self.table.selectRow(0)
        self.note_result(self._note())

    def _what_changes(self, row: int) -> str:
        if not self._changes:
            return self._designs[row].kind.value
        return self.tr("%n base(s) changed", "", self._changes[row].changes)

    def _note(self) -> str:
        if self._changes:
            return self.tr(
                "%n silent change(s); the protein stays as it is.", "", len(self._changes)
            )
        design = self._designs[0]
        return self.tr("{0}: the molecule becomes {1} bp.").format(
            design.kind.value, _count(len(design.result))
        )

    def _selected(self) -> MutagenesisDesign | None:
        rows = self.table.selectionModel().selectedRows()
        return self._designs[rows[0].row()] if rows and self._designs else None

    def _show_details(self) -> None:
        super()._show_details()
        rows = self.table.selectionModel().selectedRows()
        record = self.planner.record()
        if not rows or not self._changes or record is None:
            return
        change = self._changes[rows[0].row()]
        text = self.details.toPlainText()
        self.details.setPlainText(
            self.tr("Silent change at {0}: {1} becomes {2}").format(
                region_text((change.start, change.end)),
                record.sequence[change.start : change.end],
                change.replacement,
            )
            + "\n"
            + text
        )

    def selected_pair(self) -> TailedPair | None:
        design = self._selected()
        return design.pair if design else None

    def selected_check(self):
        design = self._selected()
        return design.check if design else None

    def what(self) -> str:
        if self._changes:
            return self.tr("silent mutagenesis")
        design = self._selected()
        return self.tr("mutagenesis") if design is None else design.kind.value
