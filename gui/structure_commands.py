"""Secondary structure of DNA and RNA: the command that folds, and the commands that act on
the structure tab while it is shown (``gui/tabs/structure.py``), so that the palette lists
them.

A part of the main window (``MainWindow`` inherits it); its methods use the window's
state as ``self``.
"""

from __future__ import annotations

from collections.abc import Callable

from PySide6.QtCore import QLocale
from PySide6.QtGui import QAction
from PySide6.QtWidgets import QMessageBox

from core.analysis import RecordKind
from core.analysis.structure import (
    DEFAULT_TEMPERATURE,
    MAX_DNA_TEMPERATURE,
    MAX_SODIUM_MM,
    MIN_SODIUM_MM,
    StructureError,
    is_available,
    prepare,
    sodium_equivalent_mm,
)
from gui.commands import SEPARATOR
from gui.structure_run import duration_text, estimate
from gui.tabs.structure import FoldTarget, StructureTab, title


class StructureCommands:
    """Secondary structure of DNA and RNA."""

    def _build_structure_actions(self) -> None:
        self.structure_action = self._action(
            self.tr("Secondary &Structure..."), self.show_secondary_structure
        )
        self.structure_action.setToolTip(
            self.tr(
                "Fold the selection, or the whole sequence, and show its most stable "
                "secondary structure (not for primers: see Primer Properties)"
            )
        )
        self.refold_action = self._action(
            self.tr("Fold A&gain"), lambda: self._with_shown_structure(StructureTab.refold)
        )
        self.refold_action.setToolTip(self.tr("Fold again at the temperature and salt set"))
        self.copy_structure_action = self._action(
            self.tr("&Copy Structure"), lambda: self._with_shown_structure(StructureTab.copy)
        )
        self.copy_structure_action.setToolTip(
            self.tr("Copy the sequence and its structure in brackets")
        )
        # Without ViennaRNA, which Klados does not come with, there is nothing to fold with.
        for action in (self.structure_action, self.refold_action, self.copy_structure_action):
            action.setVisible(is_available())
        self.update_structure_actions()

    def _structure_menu_items(self) -> list[tuple[str, QAction | None]]:
        return [("sequence", None), ("sequence", self.structure_action)]

    def _register_structure_commands(self) -> None:
        """Put the commands of the tab in the palette, under "Secondary Structure"."""
        for action in (self.refold_action, self.copy_structure_action):
            self.commands.register(
                action, f"{title()}{SEPARATOR}{action.iconText()}", self._why_no_structure
            )

    def _why_no_structure(self) -> str | None:
        if isinstance(self._shown_task, StructureTab):
            return None
        return self.tr("Show a secondary structure first.")

    def _with_shown_structure(self, method: Callable[[StructureTab], object]) -> None:
        if isinstance(self._shown_task, StructureTab):
            method(self._shown_task)

    def update_structure_actions(self) -> None:
        """The commands act on the structure tab in front as its buttons do; without it,
        they are off."""
        tab = self._shown_task
        shown = isinstance(tab, StructureTab)
        self.refold_action.setEnabled(shown and tab.refold_button.isEnabled())
        self.copy_structure_action.setEnabled(shown and tab.copy_button.isEnabled())

    def fold_target(self) -> FoldTarget | None:
        """What "Secondary Structure" would fold: a selected feature on its own strand, else
        the selected bases as shown on the top strand, else the whole sequence. ``None``
        without a record, for an empty one and for primers (primer3 folds those)."""
        record = self.current_record
        if record is None or not record.sequence:
            return None
        if self.record_kind().kind is RecordKind.PRIMER:
            return None
        location = self.selection.location
        index = self.selection.feature_index
        if index is not None and index < len(record.features):
            feature = record.features[index]
            title = f"{record.name}: {feature.label} {feature.location.to_insdc()}"
            return FoldTarget(title, record.extract(feature.location), record.is_rna)
        if location is not None and location.length > 0:
            title = f"{record.name} {location.to_insdc()}"
            return FoldTarget(title, self.selected_sequence(), record.is_rna)
        return FoldTarget(record.name, record.sequence, record.is_rna)

    def _can_fold(self) -> bool:
        """Whether :meth:`fold_target` has something, without cutting out bases."""
        record = self.current_record
        return (
            record is not None
            and bool(record.sequence)
            and self.record_kind().kind is not RecordKind.PRIMER
        )

    def confirm_fold(self, length: int, is_rna: bool, temperature: float, sodium_mm: float) -> bool:
        """Ask before a fold, with how long it is expected to take."""
        text = self.tr(
            "Fold {0} bases of {1} at {2} °C and {3} mM Na⁺?\n\nThis takes {4}. The fold "
            "runs in the background and can be cancelled."
        ).format(
            QLocale().toString(length),
            "RNA" if is_rna else "DNA",
            QLocale().toString(temperature, "f", 1),
            QLocale().toString(sodium_mm, "f", 0),
            duration_text(estimate(length, is_rna)),
        )
        answer = QMessageBox.question(self, self.tr("Secondary Structure"), text)
        return answer == QMessageBox.StandardButton.Yes

    def fold_sodium_mm(self) -> float:
        """Na+ for a new fold: the buffer of the polymerase profile, Mg2+ counted as Na+ as
        for Tm, within the range the model takes."""
        conditions = self.primer_conditions
        sodium = sodium_equivalent_mm(
            conditions.monovalent_mm, conditions.divalent_mm, conditions.dntp_mm
        )
        return float(min(max(round(sodium), MIN_SODIUM_MM), MAX_SODIUM_MM))

    def show_secondary_structure(self) -> None:
        """Fold what :meth:`fold_target` names, after asking, in the structure tab (open at
        most once; the fold takes the place of the one shown)."""
        target = self.fold_target()
        if target is None:
            return
        try:
            prepared = prepare(target.sequence, is_rna=target.is_rna)
        except StructureError as error:
            QMessageBox.information(self, self.tr("Secondary Structure"), str(error))
            return
        tab = next((tab for tab in self.task_tabs if isinstance(tab, StructureTab)), None)
        temperature = tab.temperature.value() if tab is not None else DEFAULT_TEMPERATURE
        if not target.is_rna:
            temperature = min(temperature, MAX_DNA_TEMPERATURE)
        sodium = self.fold_sodium_mm()
        if not self.confirm_fold(len(prepared), target.is_rna, temperature, sodium):
            return
        tab = self._only_tab(StructureTab, "structure")
        tab.fold(
            target.title,
            target.sequence,
            is_rna=target.is_rna,
            temperature=temperature,
            sodium_mm=sodium,
        )
