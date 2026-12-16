"""Simulate a PCR: two primers on the record shown, and the products they make.

It collects the primers (one of the list, or typed in) and shows the result; the
calculation is ``core/cloning/pcr.py``. A product goes to the main window as a new file, or
the pair of primers goes to the gel of the digest tab as a lane.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6.QtCore import QLocale, QTimer
from PySide6.QtWidgets import QComboBox, QPushButton, QTableWidgetItem, QWidget

from core.analysis.polymerase import AnnealingSuggestion
from core.analysis.primer import melting_temperature
from core.cloning.pcr import MAX_PRODUCT_SIZE, PcrProduct, PcrResult, simulate_pcr
from core.model import Primer
from gui.dialog_frame import StepDialog, form_layout, hint, page, section
from gui.i18n import message_text
from gui.polymerase_dialogs import program_lines
from gui.primer_dialogs import details_pane, result_table
from gui.settings import remember_size

if TYPE_CHECKING:
    from gui.main_window import MainWindow

# How long after the last keystroke the products are worked out again.
_TYPING_MS = 300


def _count(value: int) -> str:
    return QLocale().toString(value)


class PcrDialog(StepDialog):
    """Two primers, the products of a PCR with them, and what to do with a product."""

    def __init__(self, window: MainWindow, parent: QWidget | None = None) -> None:
        super().__init__(self.tr("Simulate PCR"), parent or window)
        self._window = window
        record = window.current_record
        assert record is not None
        self._record = record
        self._primers = window.primer_library.primers()
        self._result: PcrResult | None = None
        self._pair: tuple[Primer, Primer] | None = None
        self.set_facts(f"{record.name}  ·  {self._window.length_text(len(record))}")

        self.first_combo = self._primer_combo()
        self.second_combo = self._primer_combo()
        form = form_layout()
        form.addRow(self.tr("Primer 1"), self.first_combo)
        form.addRow(self.tr("Primer 2"), self.second_combo)
        form_widget = QWidget()
        form_widget.setLayout(form)
        self.advice_label = hint()
        self.products_table = result_table(
            [
                self.tr("Length (bp)"),
                self.tr("Forward primer"),
                self.tr("5' overhang"),
                self.tr("Reverse primer"),
                self.tr("5' overhang"),
                self.tr("Template"),
            ]
        )
        self.products_table.itemSelectionChanged.connect(self._show_program)
        self.program_pane = details_pane()
        self.program_note = hint()
        body, layout = page(form_widget)
        layout.addWidget(self.advice_label)
        layout.addWidget(section(self.tr("Products")))
        layout.addWidget(self.products_table, stretch=1)
        layout.addWidget(self.program_pane)
        layout.addWidget(self.program_note)
        self.add_step(
            self.tr("PCR"),
            body,
            help=self.tr(
                "Pick a primer of your list or type its sequence, 5' to 3'. Every product the "
                "two primers can make is listed, shortest first, up to {0} bp: a primer binds "
                "where its 3' end pairs with the template, on either strand, and two sites "
                "make a product when they face each other. The 5' part of a primer that does "
                "not bind (a restriction site, an overlap, a tag) is in the product and makes "
                "it longer than the stretch it amplifies; a base where a primer does not pair "
                "with the template is the primer's, not the template's. The features of the "
                "template come along. The program below is the one the polymerase profile's "
                "supplier prints, with the annealing temperature of the two primers and the "
                "extension time of the product filled in; the simulation itself knows no "
                "temperature, cycles or yield. "
                "Add to Gel runs the products next to the digests; Create Record saves the "
                "chosen product as a file of its own."
            ).format(_count(MAX_PRODUCT_SIZE)),
            next_text=self.tr("Create Record"),
        )
        self.gel_button = QPushButton(self.tr("Add to Gel"))
        self.gel_button.clicked.connect(self.add_to_gel)
        self.add_footer_button(self.gel_button)

        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(_TYPING_MS)
        self._timer.timeout.connect(self.simulate)
        self.resize(820, 560)
        remember_size(self)
        self.simulate()

    def _primer_combo(self) -> QComboBox:
        combo = QComboBox()
        combo.setEditable(True)
        combo.setInsertPolicy(QComboBox.InsertPolicy.NoInsert)
        combo.addItems([primer.name for primer in self._primers])
        combo.setCurrentIndex(-1)
        combo.lineEdit().setPlaceholderText(self.tr("Pick a primer or type its sequence"))
        combo.setMinimumWidth(420)
        combo.editTextChanged.connect(lambda _text: self._timer.start())
        return combo

    def _primer_of(self, combo: QComboBox, number: int) -> Primer | None:
        """The primer in a box: the one of the list that is picked, else the sequence typed.

        Raises:
            ValueError: if the text is no primer.
        """
        text = combo.currentText().strip()
        if not text:
            return None
        index = combo.currentIndex()
        if not (0 <= index < len(self._primers) and combo.itemText(index) == text):
            index = combo.findText(text)
        if index >= 0:
            return self._primers[index]
        return Primer(self.tr("Primer{0}").format(number), text)

    @property
    def result(self) -> PcrResult | None:
        """The products of the primers as they are now."""
        return self._result

    def simulate(self) -> None:
        """Work out the products of the two primers in the boxes and list them."""
        self._timer.stop()
        self._result = self._pair = None
        self.products_table.setRowCount(0)
        self._show_program()
        self.advice_label.setText("")
        self.set_message("")
        try:
            first = self._primer_of(self.first_combo, 1)
            second = self._primer_of(self.second_combo, 2)
            if first is None or second is None:
                self.advice_label.setText(self.tr("Choose two primers."))
                return
            result = simulate_pcr(self._record, first, second, rules=self._window.binding_rules)
        except ValueError as error:
            self.set_message(message_text(error), warning=True)
            return
        self._result, self._pair = result, (first, second)
        self.advice_label.setText("\n".join(message_text(problem) for problem in result.problems))
        self.products_table.setRowCount(len(result.products))
        for row, product in enumerate(result.products):
            cells = (
                _count(product.size),
                product.forward.name,
                product.forward_overhang or self.tr("none"),
                product.reverse.name,
                product.reverse_overhang or self.tr("none"),
                product.location.to_insdc(),
            )
            for column, text in enumerate(cells):
                self.products_table.setItem(row, column, QTableWidgetItem(text))
        if result.products:
            self.products_table.selectRow(0)

    def _show_program(self) -> None:
        """The supplier's PCR program for the product chosen in the table."""
        self.program_pane.clear()
        self.program_note.clear()
        product = self.chosen()
        profile = self._window.polymerase_profile
        lines = (
            program_lines(profile, self._annealing(product), product.size)
            if product is not None
            else []
        )
        self.program_pane.setPlainText("\n".join(lines))
        self.program_pane.setVisible(bool(lines))
        self.program_note.setText(profile.cycling.note if lines else "")

    def _annealing(self, product: PcrProduct) -> AnnealingSuggestion | None:
        """The Ta for a product, from the Tm of the parts of its primers that anneal."""
        try:
            tms = [
                melting_temperature(site.annealed, self._window.primer_conditions)
                for site in (product.forward_site, product.reverse_site)
            ]
        except ValueError:  # a degenerate primer has no Tm
            return None
        return self._window.polymerase_profile.suggest_annealing(*tms)

    def chosen(self):
        """The product chosen in the table, or ``None``."""
        rows = self.products_table.selectionModel().selectedRows()
        if not rows or self._result is None:
            return None
        return self._result.products[rows[0].row()]

    def add_to_gel(self) -> None:
        """Run the two primers on the gel of the digest of the record, and close."""
        if self._pair is None:
            self.set_message(self.tr("Choose two primers first."), warning=True)
            return
        self._window.add_pcr_lane(*self._pair)
        self.accept()

    def finish(self) -> None:
        product = self.chosen()
        if product is None:
            self.set_message(self.tr("There is no product to create."), warning=True)
        elif self._window.open_construct(product.record):
            self.accept()


__all__ = ["PcrDialog"]
