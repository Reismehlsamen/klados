"""The classical ligation: a vector and inserts from the open files, their ends, the molecules
they can make and the amounts for the reaction.

It collects input and shows results; the calculations are those of ``core/cloning``
(``construct.py``, ``ligation.py``), and the chosen molecule goes to the main window as a new
file. Four steps: the parts (record, enzymes, fragment, phosphate), their ends (blunting and
which ends fit), the products with their orientation, and the amounts.
"""

from __future__ import annotations

from dataclasses import replace
from typing import TYPE_CHECKING

from PySide6.QtCore import QLocale, Qt, Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFrame,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QScrollArea,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from core.analysis import EndKind, Enzyme
from core.analysis.digest import digest
from core.cloning.construct import Blunting, Part, mismatch, parts_from_digest
from core.cloning.ligation import (
    Dephosphorylation,
    LigationPlan,
    ProductKind,
    insert_mass_ng,
    plan_ligation,
    pmol,
)
from core.model import SequenceRecord
from gui.cut_text import end_text
from gui.dialog_frame import StepDialog, form_layout, hint, page, section
from gui.i18n import message_text
from gui.primer_dialogs import result_table
from gui.settings import remember_size
from gui.spacing import SPACE_S
from gui.tabs.digest import ask_for_lanes

if TYPE_CHECKING:
    from gui.main_window import MainWindow

#: Inserts a ligation takes. Blunt ends fit everywhere, so more parts make
#: ``(n - 1)! * 2 ** (n - 1)`` products (``core/cloning/construct.py``).
MAX_INSERTS = 3


def _count(value: int) -> str:
    return QLocale().toString(value)


def _amount(value: float, decimals: int) -> str:
    """A number as the spin boxes beside it write it."""
    return QLocale().toString(value, "f", decimals)


def _capital(text: str) -> str:
    """The first letter upper case: reasons from core start in the middle of a sentence."""
    return text[:1].upper() + text[1:]


def _end_text(part: Part, side: str) -> str:
    """An end as the fragment table reads it: ``5' AATT`` or ``blunt``."""
    if side == "left":
        return end_text(part.left.kind, part.left_overhang)
    return end_text(part.right.kind, part.right_overhang)


class _PartBox(QWidget):
    """One part: a record of an open file, the enzymes that cut it, and one fragment."""

    changed = Signal()
    remove_requested = Signal(object)

    def __init__(
        self,
        window: MainWindow,
        title: str,
        *,
        vector: bool,
        preferred: int = 0,
        removable: bool = False,
        parent: QWidget | None = None,
    ) -> None:
        super().__init__(parent)
        self._window = window
        self._vector = vector
        self._enzymes: tuple[Enzyme, ...] = ()
        self._parts: tuple[Part, ...] = ()
        self._records: list[SequenceRecord] = []

        self.record_combo = QComboBox()
        for label, record in window.primer_planner.vector_choices():
            self.record_combo.addItem(label)
            self._records.append(record)
        self.record_combo.setCurrentIndex(min(preferred, max(len(self._records) - 1, 0)))
        self.enzymes_label = QLabel()
        self.enzymes_button = QPushButton(self.tr("Choose Enzymes..."))
        self.enzymes_button.setAutoDefault(False)
        self.fragment_combo = QComboBox()
        self.phosphate_box = QCheckBox(
            self.tr("Dephosphorylated (CIP, rSAP)")
            if vector
            else self.tr("Phosphorylated (T4 PNK)")
        )
        self.status = hint()
        self.status.setVisible(False)

        enzymes_row = QWidget()
        enzymes_layout = QHBoxLayout(enzymes_row)
        enzymes_layout.setContentsMargins(0, 0, 0, 0)
        enzymes_layout.addWidget(self.enzymes_label)
        enzymes_layout.addWidget(self.enzymes_button)
        enzymes_layout.addStretch(1)
        form = form_layout()
        form.addRow(self.tr("Record"), self.record_combo)
        form.addRow(self.tr("Cut with"), enzymes_row)
        form.addRow(self.tr("Fragment"), self.fragment_combo)
        form.addRow("", self.phosphate_box)

        self.title_label = section(title)
        heading = QHBoxLayout()
        heading.addWidget(self.title_label)
        heading.addStretch(1)
        if removable:
            remove = QPushButton(self.tr("Remove"))
            remove.setAutoDefault(False)
            remove.clicked.connect(lambda: self.remove_requested.emit(self))
            heading.addWidget(remove)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(SPACE_S)
        layout.addLayout(heading)
        layout.addLayout(form)
        layout.addWidget(self.status)

        self.record_combo.currentIndexChanged.connect(lambda _row: self._recut())
        self.enzymes_button.clicked.connect(self._choose_enzymes)
        self.fragment_combo.currentIndexChanged.connect(lambda _row: self.changed.emit())
        self.phosphate_box.toggled.connect(lambda _on: self.changed.emit())
        self._recut()

    def record(self) -> SequenceRecord | None:
        row = self.record_combo.currentIndex()
        return self._records[row] if 0 <= row < len(self._records) else None

    def part(self) -> Part | None:
        """The chosen fragment, with the phosphate state the box says (a vector ticked
        dephosphorylated has none, an insert ticked phosphorylated has it)."""
        row = self.fragment_combo.currentIndex()
        if row < 0:
            return None
        part = self._parts[row]
        return part.with_phosphate(not self._vector) if self.phosphate_box.isChecked() else part

    def problem(self) -> str:
        """Why there is no fragment to take, or an empty text."""
        return "" if self.status.isHidden() else self.status.text()

    def _choose_enzymes(self) -> None:
        record = self.record()
        if record is None:
            return
        lanes = ask_for_lanes(
            self,
            self._window.analysis.enzyme_cut_counts(record),
            self.tr("Choose Enzymes"),
            [enzyme.name for enzyme in self._enzymes],
            propose=False,
            action=self.tr("OK"),
        )
        if lanes is not None:
            self._enzymes = lanes[0]
            self._recut()

    def _recut(self) -> None:
        record = self.record()
        self._parts = ()
        problem = self.tr("No sequence is open.")
        if record is not None:
            problem = ""
            try:
                result = digest(
                    record.sequence,
                    self._enzymes,
                    circular=record.is_circular,
                    methylation=self._window.analysis.methylation,
                )
                self._parts = parts_from_digest(record, result)
            except ValueError as error:
                problem = message_text(error)
        self.enzymes_label.setText(" + ".join(e.name for e in self._enzymes) or self.tr("Uncut"))
        self.fragment_combo.blockSignals(True)
        self.fragment_combo.clear()
        for number, part in enumerate(self._parts, 1):
            self.fragment_combo.addItem(
                self.tr("{0}: {1} bp, {2} | {3}").format(
                    number, _count(len(part)), _end_text(part, "left"), _end_text(part, "right")
                )
            )
        if self._parts:
            # A vector is the backbone, the largest piece; an insert is the largest piece of
            # a linear record (a cut PCR product) and the smallest of a ring (cut out of it).
            pick = max if self._vector or not self.record().is_circular else min
            self.fragment_combo.setCurrentIndex(self._parts.index(pick(self._parts, key=len)))
        self.fragment_combo.blockSignals(False)
        self.status.setText(problem)
        self.status.setVisible(bool(problem))
        self.changed.emit()


class LigationDialog(StepDialog):
    """Ligate a vector and inserts: the parts, their ends, the products, the amounts."""

    PARTS, ENDS, PRODUCTS, AMOUNTS = range(4)

    def __init__(self, window: MainWindow, parent: QWidget | None = None) -> None:
        super().__init__(self.tr("Ligation"), parent or window)
        self._window = window
        self._parts_seen: list[Part] = []  # the parts the ends page was built for
        self._combos: dict[tuple[int, str], QComboBox] = {}
        self._plan: LigationPlan | None = None
        self._ligated: list[Part] = []  # vector first, then the inserts, as treated

        records = [r for _, r in window.primer_planner.vector_choices()]
        self._record_count = len(records)
        shown = next((i for i, r in enumerate(records) if r is window.current_record), 0)
        self.vector_box = _PartBox(window, self.tr("Vector"), vector=True, preferred=shown)
        self.insert_boxes: list[_PartBox] = []
        self._inserts_layout = QVBoxLayout()
        self._inserts_layout.setContentsMargins(0, 0, 0, 0)
        self.add_insert_button = QPushButton(self.tr("Add Insert"))
        self.add_insert_button.setAutoDefault(False)
        self.add_insert_button.clicked.connect(self._add_insert)
        # The button follows the last insert, which goes in before it (``_add_insert``).
        self._inserts_layout.addWidget(self.add_insert_button, alignment=Qt.AlignmentFlag.AlignLeft)
        self._inserts_layout.addStretch(1)
        inserts = QWidget()
        inserts.setLayout(self._inserts_layout)
        scroll = QScrollArea()
        scroll.setWidget(inserts)
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        parts_page, parts_layout = page(self.vector_box)
        parts_layout.addWidget(scroll, stretch=1)
        self.add_step(
            self.tr("Parts"),
            parts_page,
            help=self.tr(
                "Each part is a fragment of a record of an open file, cut with the enzymes "
                "you choose. Without enzymes a linear record is taken whole, with blunt ends "
                "and no 5' phosphate, as a PCR product has them. A cut leaves a 5' phosphate "
                "on its ends. Tick Dephosphorylated for a vector treated with a phosphatase, "
                "and Phosphorylated for an insert treated with T4 PNK. The vector starts as "
                "the largest fragment; an insert as the largest of a linear record and the "
                "smallest of a ring."
            ),
        )

        self._ends_form = form_layout()
        ends_widget = QWidget()
        ends_widget.setLayout(self._ends_form)
        self.fit_table = result_table([self.tr("End"), self.tr("With"), self.tr("Result")])
        ends_page, ends_layout = page(ends_widget)
        ends_layout.addWidget(section(self.tr("Which ends fit")))
        ends_layout.addWidget(self.fit_table, stretch=1)
        self.add_step(
            self.tr("Ends"),
            ends_page,
            help=self.tr(
                "Two ends fit when both are blunt, or both are 5' overhangs, or both are 3' "
                "overhangs of the same length and complementary bases. Filling in lets a "
                "polymerase with dNTPs (Klenow, T4 DNA polymerase) complete a 5' overhang: "
                "the end becomes blunt and the overhang bases stay as double strand. Trimming "
                "removes the overhang (T4 DNA polymerase for 3' overhangs, mung bean nuclease "
                "for both): the end becomes blunt and the bases are gone. A blunt end fits "
                "every other blunt end, so blunt ligations make many products. A part whose "
                "two ends are blunt can take a 3' tail of one base instead: an A, as Taq and "
                "other polymerases without proofreading leave on a PCR product, or a T, as a "
                "vector made for those products carries (TA cloning, and TOPO, where a "
                "topoisomerase joins the same ends without a ligase). A T end does not fit "
                "another T end, so such a vector cannot close on itself; but one base pair "
                "per junction ligates poorly with T4 DNA ligase."
            ),
        )

        self.advice_label = hint()
        self.products_table = result_table(
            [
                self.tr("Product"),
                self.tr("Orientation"),
                self.tr("Length (bp)"),
                self.tr("Warnings"),
            ]
        )
        self.products_table.itemSelectionChanged.connect(self._show_nicks)
        self.nicks_label = hint()
        products_page, products_layout = page(self.advice_label)
        products_layout.addWidget(self.products_table, stretch=1)
        products_layout.addWidget(self.nicks_label)
        self.add_step(
            self.tr("Products"),
            products_page,
            help=self.tr(
                "Every molecule these parts can make. The vector keeps its direction; "
                "an insert reads forward when it runs as in its own record and reversed when "
                "it is turned round. The vector closed on itself is the background. A nick is "
                "a junction where only one strand has a 5' phosphate: the host repairs it."
            ),
        )

        self.vector_ng_box = QDoubleSpinBox()
        self.vector_ng_box.setRange(0.1, 10_000)
        self.vector_ng_box.setDecimals(1)
        self.vector_ng_box.setValue(50)
        self.vector_ng_box.setSuffix(" ng")
        self.ratio_box = QDoubleSpinBox()
        self.ratio_box.setRange(0.1, 100)
        self.ratio_box.setDecimals(1)
        self.ratio_box.setValue(3)
        self.name_edit = QLineEdit()
        self.name_edit.setMinimumWidth(280)
        ratio_row = QWidget()
        ratio_layout = QHBoxLayout(ratio_row)
        ratio_layout.setContentsMargins(0, 0, 0, 0)
        ratio_layout.addWidget(QLabel("1 :"))
        ratio_layout.addWidget(self.ratio_box)
        ratio_layout.addStretch(1)
        amounts_form = form_layout()
        amounts_form.addRow(self.tr("Vector"), self.vector_ng_box)
        amounts_form.addRow(self.tr("Vector : insert (molar)"), ratio_row)
        amounts_form.addRow(self.tr("Name of the construct"), self.name_edit)
        self.amounts_table = result_table(
            [self.tr("Part"), self.tr("Length (bp)"), self.tr("ng"), self.tr("pmol")]
        )
        amounts_widget = QWidget()
        amounts_widget.setLayout(amounts_form)
        amounts_page, amounts_layout = page(amounts_widget)
        amounts_layout.addWidget(self.amounts_table, stretch=1)
        self.add_step(
            self.tr("Amounts"),
            amounts_page,
            help=self.tr(
                "pmol = ng * 1000 / (bp * 650). The inserts are weighed so that each has the "
                "chosen molar excess over the vector; 50 ng of vector and three times as many "
                "molecules of insert is the usual start. The lengths are those of the "
                "treated parts."
            ),
            next_text=self.tr("Create Construct"),
        )
        self.vector_ng_box.valueChanged.connect(lambda _v: self._fill_amounts())
        self.ratio_box.valueChanged.connect(lambda _v: self._fill_amounts())

        self._add_insert()
        self.resize(760, 680)
        remember_size(self)

    # ------------------------------------------------------------------ parts

    def _add_insert(self) -> None:
        count = len(self.insert_boxes)
        box = _PartBox(
            self._window,
            self.tr("Insert {0}").format(count + 1),
            vector=False,
            preferred=1 if self._record_count > 1 else 0,
            removable=count > 0,
        )
        box.remove_requested.connect(self._remove_insert)
        self._inserts_layout.insertWidget(count, box)
        self.insert_boxes.append(box)
        self.add_insert_button.setEnabled(len(self.insert_boxes) < MAX_INSERTS)

    def _remove_insert(self, box: _PartBox) -> None:
        self.insert_boxes.remove(box)
        self._inserts_layout.removeWidget(box)
        box.deleteLater()
        for number, remaining in enumerate(self.insert_boxes, 1):
            remaining.title_label.setText(self.tr("Insert {0}").format(number))
        self.add_insert_button.setEnabled(True)

    def _boxes(self) -> list[_PartBox]:
        return [self.vector_box, *self.insert_boxes]

    def _roles(self) -> list[str]:
        return [
            self.tr("Vector"),
            *(self.tr("Insert {0}").format(n) for n in range(1, len(self.insert_boxes) + 1)),
        ]

    def leave_step(self, step: int) -> bool:
        if step == self.PARTS:
            for role, box in zip(self._roles(), self._boxes(), strict=True):
                if box.part() is None:
                    problem = box.problem() or self.tr("no fragment")
                    self.set_message(f"{role}: {problem}", warning=True)
                    return False
        elif step == self.ENDS:
            problem = self._plan_ligation()
            if problem:
                self.set_message(problem, warning=True)
                return False
        elif step == self.PRODUCTS and self._chosen() is None:
            self.set_message(self.tr("Choose a product."), warning=True)
            return False
        return True

    def enter_step(self, step: int) -> None:
        if step == self.ENDS:
            self._fill_ends()
        elif step == self.PRODUCTS:
            self._fill_products()
        elif step == self.AMOUNTS:
            self._fill_amounts()

    # ------------------------------------------------------------------ ends

    def _fill_ends(self) -> None:
        """Offer the treatments of the ends of the parts of step one; keep earlier choices
        while the parts are the same."""
        parts = [box.part() for box in self._boxes()]
        if parts == self._parts_seen:
            return
        self._parts_seen = parts
        while self._ends_form.rowCount():
            self._ends_form.removeRow(0)
        self._combos.clear()
        for index, (role, part) in enumerate(zip(self._roles(), parts, strict=True)):
            for side, label in (("left", self.tr("left end")), ("right", self.tr("right end"))):
                end = part.left if side == "left" else part.right
                combo = QComboBox()
                combo.addItem(self.tr("Leave as it is"), None)
                if end.kind is EndKind.FIVE_PRIME:
                    combo.addItem(self.tr("Fill in"), Blunting.FILL_IN)
                if end.size:
                    combo.addItem(self.tr("Trim"), Blunting.TRIM)
                combo.currentIndexChanged.connect(lambda _row: self._fill_fits())
                self._combos[(index, side)] = combo
                self._ends_form.addRow(f"{role}, {label}: {_end_text(part, side)}", combo)
            if part.left.kind is part.right.kind is EndKind.BLUNT:
                combo = QComboBox()
                combo.addItem(self.tr("Leave blunt"), None)
                combo.addItem(self.tr("Add 3' A (Taq)"), "A")
                combo.addItem(self.tr("Add 3' T (T-vector)"), "T")
                combo.currentIndexChanged.connect(lambda _row: self._fill_fits())
                self._combos[(index, "tail")] = combo
                self._ends_form.addRow(self.tr("{0}, both ends").format(role), combo)
        self._fill_fits()

    def _treated(self) -> list[Part]:
        """The parts with the treatments of the ends chosen."""
        parts = []
        for index, part in enumerate(self._parts_seen):
            part = part.blunted(
                self._combos[(index, "left")].currentData(),
                self._combos[(index, "right")].currentData(),
            )
            # The tail is offered for two blunt ends only, so there is nothing to blunt first.
            tail = self._combos.get((index, "tail"))
            parts.append(part.tailed(tail.currentData()) if tail and tail.currentData() else part)
        return parts

    def _fill_fits(self) -> None:
        parts = self._treated()
        roles = self._roles()
        ends = [(index, side) for index in range(len(parts)) for side in ("left", "right")]
        rows = []
        for position, (i, side_a) in enumerate(ends):
            for j, side_b in ends[position + 1 :]:
                if i == j and i > 0:
                    continue  # an insert closing on itself is not part of the plan
                # Turn each part so that its end is the right end of a, the left end of b.
                a = parts[i] if side_a == "right" else parts[i].flipped()
                b = parts[j] if side_b == "left" else parts[j].flipped()
                reason = mismatch(a, b)
                rows.append(
                    (
                        f"{roles[i]}, {side_a}: {_end_text(parts[i], side_a)}",
                        f"{roles[j]}, {side_b}: {_end_text(parts[j], side_b)}",
                        self.tr("Fits") if reason is None else _capital(message_text(reason)),
                    )
                )
        self.fit_table.setRowCount(len(rows))
        for row, cells in enumerate(rows):
            for column, text in enumerate(cells):
                self.fit_table.setItem(row, column, QTableWidgetItem(text))

    # ------------------------------------------------------------------ products

    def _kind_text(self, kind: ProductKind) -> str:
        return {
            ProductKind.WANTED: self.tr("Construct"),
            ProductKind.REORIENTED: self.tr("Construct, other orientation"),
            ProductKind.EMPTY_VECTOR: self.tr("Vector alone (background)"),
            ProductKind.LINEAR: self.tr("Linear molecule only"),
        }[kind]

    def _advice_text(self, advice: Dephosphorylation) -> str:
        return {
            Dephosphorylation.NOT_NEEDED: self.tr(
                "The ends of the vector do not fit each other: it cannot close on itself."
            ),
            Dephosphorylation.RECOMMENDED: self.tr(
                "The vector can close on itself: dephosphorylate it, the insert brings the "
                "phosphate."
            ),
            Dephosphorylation.DONE: self.tr(
                "The vector has no 5' phosphate; the insert brings it."
            ),
            Dephosphorylation.PREVENTS_PRODUCT: "",  # the plan's own note says it
        }[advice]

    def _plan_ligation(self) -> str:
        """Plan the ligation of the treated parts; the reason why nothing forms, or an
        empty text."""
        self._ligated = self._treated()
        self._plan = None
        try:
            self._plan = plan_ligation(self._ligated[0], self._ligated[1:])
        except ValueError as error:
            return message_text(error)
        # The vector closing on itself is no construct: it can form while the insert fits nothing.
        if any(item.kind is not ProductKind.EMPTY_VECTOR for item in self._plan.products):
            return ""
        notes = self._plan.notes
        return message_text(notes[0]) if notes else self.tr("No molecule forms.")

    def _fill_products(self) -> None:
        plan = self._plan
        roles = dict(zip((part.name for part in self._ligated), self._roles(), strict=True))
        lines = [self._advice_text(plan.dephosphorylation), *map(message_text, plan.notes)]
        self.advice_label.setText("\n".join(filter(None, lines)))
        self.products_table.setRowCount(len(plan.products))
        for row, item in enumerate(plan.products):
            product = item.product
            ring = product.record.is_circular
            forward, reversed_ = self.tr("forward"), self.tr("reversed")
            turned = [
                f"{roles[placed.name]} {reversed_ if placed.flipped else forward}"
                for placed in product.placed[1 if ring else 0 :]
            ]
            warnings = product.warnings  # a property: it checks the reading frames anew
            cells = (
                self._kind_text(item.kind),
                ", ".join(turned) or self.tr("none"),
                _count(len(product.record)),
                str(len(warnings)) if warnings else "-",
            )
            for column, text in enumerate(cells):
                self.products_table.setItem(row, column, QTableWidgetItem(text))
        wanted = next(
            (i for i, p in enumerate(plan.products) if p.kind is ProductKind.WANTED), None
        )
        if wanted is None:
            wanted = next(
                (i for i, p in enumerate(plan.products) if p.kind is ProductKind.REORIENTED), 0
            )
        if plan.products:
            self.products_table.selectRow(wanted)
        self._show_nicks()

    def _show_nicks(self) -> None:
        item = self._chosen()
        self.nicks_label.setText(
            "\n".join(message_text(w) for w in item.product.warnings) if item else ""
        )

    def _chosen(self):
        rows = self.products_table.selectionModel().selectedRows()
        if not rows or self._plan is None:
            return None
        return self._plan.products[rows[0].row()]

    # ------------------------------------------------------------------ amounts

    def _fill_amounts(self) -> None:
        if not self._ligated:
            return
        vector, inserts = self._ligated[0], self._ligated[1:]
        ng = self.vector_ng_box.value()
        rows = [(self.tr("Vector"), len(vector), ng)]
        rows += [
            (
                self.tr("Insert {0}").format(number),
                len(insert),
                insert_mass_ng(ng, len(vector), len(insert), self.ratio_box.value()),
            )
            for number, insert in enumerate(inserts, 1)
        ]
        self.amounts_table.setRowCount(len(rows))
        for row, (label, bp, mass) in enumerate(rows):
            cells = (label, _count(bp), _amount(mass, 1), _amount(pmol(mass, bp), 4))
            for column, text in enumerate(cells):
                self.amounts_table.setItem(row, column, QTableWidgetItem(text))
        if not self.name_edit.isModified():
            names = [box.record().name for box in self._boxes() if box.record() is not None]
            self.name_edit.setText("+".join(dict.fromkeys(names)))

    def construct(self):
        """The molecule chosen in the table of products, named as asked."""
        item = self._chosen()
        if item is None:
            return None
        return replace(item.product.record, name=self.name_edit.text().strip() or "Construct")

    def finish(self) -> None:
        record = self.construct()
        if record is not None and self._window.open_construct(record):
            self.accept()


__all__ = ["MAX_INSERTS", "LigationDialog"]
