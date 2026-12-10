"""The secondary structure tab: the drawing, ΔG, temperature and salt, and the sequence
with its structure in brackets.

The tab is open at most once and shows one fold at a time, of no file in particular: the
next fold takes its place. It folds through ``gui/structure_run.py``; whether to fold at
all is asked by the main window (``confirm_fold``), before every fold. Closing the tab
stops a fold still running. Folding again and copying are also commands of the window
that act on this tab while it is shown (``gui/structure_commands.py``), so that the
palette lists them."""

from __future__ import annotations

from typing import TYPE_CHECKING, NamedTuple

from PySide6.QtCore import QCoreApplication, QLocale, Qt
from PySide6.QtGui import QCloseEvent
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QDoubleSpinBox,
    QHBoxLayout,
    QLabel,
    QPlainTextEdit,
    QPushButton,
    QSizePolicy,
    QToolButton,
    QWidget,
)

from core.analysis.structure import (
    DEFAULT_TEMPERATURE,
    MAX_DNA_TEMPERATURE,
    MAX_RNA_TEMPERATURE,
    MAX_SODIUM_MM,
    MIN_SODIUM_MM,
    MIN_TEMPERATURE,
    STANDARD_SODIUM_MM,
    Fold,
)
from gui.panel import secondary
from gui.sequence_paint import sequence_font
from gui.spacing import SPACE_S
from gui.structure_layout import StructureLayout, layout_structure, transformed
from gui.structure_run import FoldRun, duration_text, estimate
from gui.structure_view import ProbabilityLegend, StructureView
from gui.tabs.base import TaskTab

if TYPE_CHECKING:
    from gui.main_window import MainWindow
    from gui.open_files import OpenFile

_PER_LINE = 60
_PER_BLOCK = 10


class FoldTarget(NamedTuple):
    """What a fold is asked for: a name to show, the bases 5'→3', DNA or RNA."""

    title: str
    sequence: str
    is_rna: bool


def structure_text(sequence: str, dot_bracket: str, probabilities: tuple[float, ...] = ()) -> str:
    """Sequence and brackets in lines of 60 in blocks of ten, the brackets under the bases,
    each group of lines numbered and followed by an empty line. With ``probabilities`` a
    third line gives each base's probability in tenths (9 is 90 % and more)."""
    width = len(str(max(len(sequence), 1)))
    tenths = "".join(str(min(int(p * 10), 9)) for p in probabilities)

    def blocks(text: str) -> str:
        return " ".join(text[i : i + _PER_BLOCK] for i in range(0, len(text), _PER_BLOCK))

    lines = []
    for start in range(0, len(sequence), _PER_LINE):
        lines.append(f"{start + 1:>{width}}  {blocks(sequence[start : start + _PER_LINE])}")
        lines.append(f"{'':>{width}}  {blocks(dot_bracket[start : start + _PER_LINE])}")
        if tenths:
            lines.append(f"{'':>{width}}  {blocks(tenths[start : start + _PER_LINE])}")
        lines.append("")
    return "\n".join(lines[:-1])


def _number(value: float, decimals: int) -> str:
    return QLocale().toString(value, "f", decimals)


def title() -> str:
    return QCoreApplication.translate("StructureTab", "Secondary Structure")


class StructureTab(TaskTab):
    def __init__(
        self, window: MainWindow, source: OpenFile | None, parent: QWidget | None = None
    ) -> None:
        super().__init__(window, source, title, parent)
        self.confirm = window.confirm_fold
        self.run = FoldRun(self)
        self.run.finished.connect(self._show_fold)
        self.run.failed.connect(self._show_problem)
        self.target: FoldTarget | None = None
        self.result: Fold | None = None
        self._drawing: StructureLayout | None = None
        self._turns = 0
        self._mirrored = False

        self.title_label = QLabel()
        self.title_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.temperature = QDoubleSpinBox()
        self.temperature.setRange(MIN_TEMPERATURE, MAX_RNA_TEMPERATURE)
        self.temperature.setDecimals(1)
        self.temperature.setSuffix(" °C")
        self.temperature.setValue(DEFAULT_TEMPERATURE)
        self.temperature.valueChanged.connect(self._update_actions)
        self.sodium = QDoubleSpinBox()
        self.sodium.setRange(MIN_SODIUM_MM, MAX_SODIUM_MM)
        self.sodium.setDecimals(0)
        self.sodium.setSuffix(" mM Na⁺")
        self.sodium.setValue(STANDARD_SODIUM_MM)
        self.sodium.setToolTip(
            self.tr(
                "Monovalent ions. Taken from the polymerase profile, with Mg²⁺ counted as "
                "120·√(Mg²⁺ - dNTP) mM Na⁺ as for Tm (von Ahsen 2001), an approximation for "
                "folding. 1021 mM is the standard state of the energy tables."
            )
        )
        self.sodium.valueChanged.connect(self._update_actions)
        self.refold_button = QPushButton(self.tr("Fold A&gain"))
        self.refold_button.setToolTip(self.tr("Fold again at the temperature and salt set"))
        self.refold_button.clicked.connect(self.refold)
        self.delta_g_label = QLabel()
        self.share_label = secondary(QLabel())
        self.share_label.setToolTip(
            self.tr(
                "How much of the ensemble of all structures the one shown makes up "
                "(partition function, McCaskill 1990). Several similar structures often "
                "share the rest."
            )
        )
        self.color_box = QCheckBox(self.tr("Color by probability"))
        self.color_box.setChecked(True)
        self.color_box.setToolTip(
            self.tr(
                "Fill each base by how probable its state is: paired with that partner, or unpaired"
            )
        )
        self.legend = ProbabilityLegend()
        self.legend.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
        self.color_box.toggled.connect(self._set_coloring)

        self.rotate_left_button = self._tool(self.tr("Rotate Left"), self.rotate_left)
        self.rotate_right_button = self._tool(self.tr("Rotate Right"), self.rotate_right)
        self.mirror_button = self._tool(self.tr("Mirror"), self.mirror)

        self.status_label = secondary(QLabel())
        self.status_label.setWordWrap(True)
        self.cancel_button = QPushButton(self.tr("Ca&ncel Fold"))
        self.cancel_button.clicked.connect(self.cancel)
        self.cancel_button.setVisible(False)

        self.view = StructureView()
        self.view.setToolTip(
            self.tr("Wheel: zoom · drag: move · double-click: fit the drawing to the window")
        )
        self.text = QPlainTextEdit()
        self.text.setReadOnly(True)
        self.text.setFont(sequence_font())
        self.text.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        self.text.setMaximumHeight(self.text.fontMetrics().lineSpacing() * 9)
        self.text.setToolTip(
            self.tr(
                "Sequence, structure in brackets and, below, each base's probability in "
                "tenths (9: 90 % and more)"
            )
        )

        self.copy_button = QPushButton(self.tr("C&opy"))
        self.copy_button.setToolTip(self.tr("Copy the sequence and its structure in brackets"))
        self.copy_button.clicked.connect(self.copy)

        top = QHBoxLayout()
        top.addWidget(QLabel(self.tr("Temperature")))
        top.addWidget(self.temperature)
        top.addWidget(self.sodium)
        top.addWidget(self.refold_button)
        top.addSpacing(16)
        top.addWidget(self.delta_g_label, stretch=1)
        top.addWidget(self.rotate_left_button)
        top.addWidget(self.rotate_right_button)
        top.addWidget(self.mirror_button)
        status = QHBoxLayout()
        status.addWidget(self.status_label, stretch=1)
        status.addWidget(self.share_label)
        status.addWidget(self.cancel_button)
        colors = QHBoxLayout()
        colors.addWidget(self.color_box)
        colors.addSpacing(12)
        colors.addWidget(self.legend)
        colors.addStretch(1)
        bottom = QHBoxLayout()
        bottom.addStretch(1)
        bottom.addWidget(self.copy_button)
        layout = self.content_layout
        layout.setContentsMargins(SPACE_S, SPACE_S, SPACE_S, SPACE_S)
        layout.addWidget(self.title_label)
        layout.addLayout(top)
        layout.addLayout(status)
        layout.addWidget(self.view, stretch=1)
        layout.addLayout(colors)
        layout.addWidget(self.text)
        layout.addLayout(bottom)
        self._update_actions()

    def _tool(self, text: str, slot) -> QToolButton:
        button = QToolButton()
        button.setText(text)
        button.clicked.connect(slot)
        return button

    # --- folding --------------------------------------------------------------------------

    def fold(
        self, title: str, sequence: str, *, is_rna: bool, temperature: float, sodium_mm: float
    ) -> None:
        """Fold this stretch; the drawing of the last one goes."""
        self.target = FoldTarget(title, sequence, is_rna)
        self.result = None
        self._drawing = None
        self._set_limits(is_rna)
        for box, value in ((self.temperature, temperature), (self.sodium, sodium_mm)):
            box.blockSignals(True)
            box.setValue(value)
            box.blockSignals(False)
        self.title_label.setText(
            self.tr("{0} · {1} nt · {2}").format(
                title, QLocale().toString(len(sequence)), "RNA" if is_rna else "DNA"
            )
        )
        self.view.set_structure(None, "")
        self.text.clear()
        self.delta_g_label.clear()
        self.share_label.clear()
        self.status_label.setText(
            self.tr("Folding, {0} …").format(duration_text(estimate(len(sequence), is_rna)))
        )
        self.cancel_button.setVisible(True)
        self.run.start(sequence, is_rna=is_rna, temperature=temperature, sodium_mm=sodium_mm)
        self._update_actions()

    def _set_limits(self, is_rna: bool) -> None:
        """DNA only up to 45 °C: ViennaRNA's DNA energies are not reliable above that."""
        self.temperature.blockSignals(True)
        self.temperature.setMaximum(MAX_RNA_TEMPERATURE if is_rna else MAX_DNA_TEMPERATURE)
        self.temperature.blockSignals(False)
        self.temperature.setToolTip(
            self.tr("Temperature of the fold, up to {0} °C").format(_number(MAX_RNA_TEMPERATURE, 0))
            if is_rna
            else self.tr(
                "Temperature of the fold, up to {0} °C for DNA: above that, the DNA energies "
                "of ViennaRNA no longer behave physically"
            ).format(_number(MAX_DNA_TEMPERATURE, 0))
        )

    def refold(self) -> None:
        """Fold the same stretch at the temperature and salt now set, if the user agrees."""
        target = self.target
        if target is None or self.run.is_running:
            return
        temperature = self.temperature.value()
        sodium = self.sodium.value()
        if not self.confirm(len(target.sequence), target.is_rna, temperature, sodium):
            return
        self.fold(
            target.title,
            target.sequence,
            is_rna=target.is_rna,
            temperature=temperature,
            sodium_mm=sodium,
        )

    def cancel(self) -> None:
        if not self.run.is_running:
            return
        self.run.cancel()
        self.cancel_button.setVisible(False)
        self.status_label.setText(self.tr("Cancelled."))
        self._update_actions()

    def _show_fold(self, result: Fold) -> None:
        self.result = result
        self._drawing = layout_structure(result.length, result.pairs)
        self.view.set_structure(self._oriented(), result.sequence, result.probabilities)
        conditions = self.tr("{0} °C, {1} mM Na⁺").format(
            _number(result.temperature, 1), _number(result.sodium_mm, 0)
        )
        if result.pairs:
            self.delta_g_label.setText(
                self.tr("ΔG {0} kcal/mol at {1} ({2}, ViennaRNA)").format(
                    _number(result.delta_g, 1), conditions, result.model
                )
            )
        else:
            self.delta_g_label.setText(
                self.tr("No structure is more stable than the open chain at {0} ({1})").format(
                    conditions, result.model
                )
            )
        self.share_label.setText(
            self.tr("This structure: {0} % of the ensemble").format(
                _number(100 * result.ensemble_share, 1)
            )
        )
        self.text.setPlainText(
            structure_text(result.sequence, result.dot_bracket, result.probabilities)
        )
        self.status_label.clear()
        self.cancel_button.setVisible(False)
        self._update_actions()

    def _show_problem(self, message: str) -> None:
        self.status_label.setText(message)
        self.cancel_button.setVisible(False)
        self._update_actions()

    def _set_coloring(self, on: bool) -> None:
        self.view.set_color_by_probability(on)
        self.legend.setVisible(on)

    def _update_actions(self) -> None:
        running = self.run.is_running
        result = self.result
        changed = (
            result is None
            or abs(self.temperature.value() - result.temperature) > 1e-9
            or abs(self.sodium.value() - result.sodium_mm) > 1e-9
        )
        self.refold_button.setEnabled(self.target is not None and not running and changed)
        has_drawing = self._drawing is not None
        for button in (self.rotate_left_button, self.rotate_right_button, self.mirror_button):
            button.setEnabled(has_drawing)
        self.copy_button.setEnabled(result is not None)
        self.main_window.update_structure_actions()

    # --- the drawing ----------------------------------------------------------------------

    def _oriented(self) -> StructureLayout | None:
        if self._drawing is None:
            return None
        return transformed(self._drawing, self._turns, mirrored=self._mirrored)

    def _reorient(self) -> None:
        oriented = self._oriented()
        if oriented is not None:
            self.view.replace_layout(oriented)

    def rotate_left(self) -> None:
        self._turns = (self._turns + 1) % 4
        self._reorient()

    def rotate_right(self) -> None:
        self._turns = (self._turns - 1) % 4
        self._reorient()

    def mirror(self) -> None:
        self._mirrored = not self._mirrored
        self._reorient()

    def copy(self) -> None:
        """Sequence and brackets on two lines, as most folding programs read them."""
        if self.result is not None:
            QApplication.clipboard().setText(f"{self.result.sequence}\n{self.result.dot_bracket}")

    def closeEvent(self, event: QCloseEvent) -> None:
        self.run.cancel()  # the window closes the tab before it goes
        self.cancel_button.setVisible(False)
        super().closeEvent(event)
