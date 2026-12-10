"""The translation of one feature: to read, copy, save as FASTA and look up in AlphaFold DB."""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

from PySide6.QtCore import QLocale, Qt, QUrl
from PySide6.QtGui import QColor, QDesktopServices, QPalette
from PySide6.QtWidgets import (
    QApplication,
    QFrame,
    QHBoxLayout,
    QPlainTextEdit,
    QPushButton,
    QWidget,
)

from core.analysis.composition import protein_molecular_weight
from core.analysis.translation import FeatureTranslation
from core.io.alphafold_db import AlphaFoldEntry, protein_checksum
from gui.alphafold_lookup import AlphaFoldLookup
from gui.composition_text import mass_text
from gui.dialog_frame import StepDialog, hint, page
from gui.panel import ChipLabel
from gui.sequence_paint import sequence_font
from gui.spacing import SPACE_S
from gui.theme import current_tokens

_PER_LINE = 60
_PER_BLOCK = 10


def wrapped_protein(protein: str) -> str:
    """The protein in lines of 60 residues in blocks of ten, each line numbered."""
    width = len(str(max(len(protein), 1)))
    lines = []
    for start in range(0, len(protein), _PER_LINE):
        line = protein[start : start + _PER_LINE]
        blocks = [line[i : i + _PER_BLOCK] for i in range(0, len(line), _PER_BLOCK)]
        lines.append(f"{start + 1:>{width}}  {' '.join(blocks)}")
    return "\n".join(lines)


class TranslationDialog(StepDialog):
    """Shows the protein; the primary button copies it, Close closes.

    ``save`` asks where and writes the protein as FASTA (the main window does that); it
    returns the file, or ``None`` if there is none. ``lookup`` asks AlphaFold DB for the
    protein; a test gives its own, so that nothing goes online.
    """

    def __init__(
        self,
        name: str,
        translation: FeatureTranslation,
        parent: QWidget | None = None,
        *,
        save: Callable[[], Path | None],
        lookup: AlphaFoldLookup | None = None,
    ) -> None:
        super().__init__(self.tr("Translation of {0}").format(name), parent)
        self.translation = translation
        self._save = save
        self._lookup = AlphaFoldLookup(self) if lookup is None else lookup
        self._lookup.found.connect(self._show_entries)
        self._lookup.failed.connect(self._show_failure)
        self._entry: AlphaFoldEntry | None = None
        # The footer shows names from the network.
        self.message.setTextFormat(Qt.TextFormat.PlainText)
        protein = translation.protein.rstrip("*")
        self._stop_inside = "*" in protein
        locale = QLocale()
        facts = [self.tr("{0} aa").format(locale.toString(len(protein)))]
        weight = protein_molecular_weight(protein) if not self._stop_inside else None
        if weight is not None:
            facts.append(mass_text(weight))
        facts.append(self.tr("genetic code {0}").format(translation.table))
        facts.append(self.tr("codon start {0}").format(translation.codon_start))
        self.set_facts(ChipLabel.CHIP_SEPARATOR.join(facts))
        self.facts_label.setToolTip(self.tr("Average mass of the chain, without modifications"))

        # The protein on the quiet stripe colour, without a frame, like the details of a row.
        self.text = QPlainTextEdit(wrapped_protein(translation.protein))
        self.text.setReadOnly(True)
        self.text.setFont(sequence_font())
        self.text.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        self.text.setFrameShape(QFrame.Shape.NoFrame)
        self.text.viewport().setBackgroundRole(QPalette.ColorRole.AlternateBase)
        self.text.document().setDocumentMargin(SPACE_S)

        self.problems_label = hint("\n".join(translation.problems))
        self.problems_label.setVisible(bool(translation.problems))
        warn = self.problems_label.palette()
        warn.setColor(self.problems_label.foregroundRole(), QColor(current_tokens(warn).warn_text))
        self.problems_label.setPalette(warn)

        self.search_button = QPushButton(self.tr("Search AlphaFold DB"))
        self.search_button.setToolTip(
            self.tr(
                "Look for a prediction of exactly this protein. Only a checksum of it is "
                "sent to EMBL-EBI."
            )
        )
        self.search_button.clicked.connect(self.search_or_open)
        self.search_button.setEnabled(bool(protein) and not self._stop_inside)
        if self._stop_inside:
            self.search_button.setToolTip(
                self.tr("The protein has a stop inside; AlphaFold DB holds no such protein.")
            )
        self.save_button = QPushButton(self.tr("Save as FASTA..."))
        self.save_button.clicked.connect(self.save_fasta)
        self.save_button.setEnabled(bool(protein))
        # On the page, not in the footer: there they would leave no room for the message.
        buttons = QHBoxLayout()
        for button in (self.search_button, self.save_button):
            button.setAutoDefault(False)
            buttons.addWidget(button)
        buttons.addStretch(1)

        body, layout = page(self.problems_label, self.text)
        layout.setStretch(1, 1)
        layout.addLayout(buttons)
        self.add_step(
            self.tr("Protein"),
            body,
            help=self.tr(
                "Copy takes the protein as one line, without numbers and spaces. "
                "The translation follows /codon_start and /transl_table of the feature. "
                "Search AlphaFold DB looks for a predicted structure of exactly this protein "
                "and sends only a checksum of it; tags, fusions and mutations prevent a match. "
                "Save as FASTA writes the protein for a prediction service such as "
                "AlphaFold Server."
            ),
            next_text=self.tr("&Copy"),
        )
        self.cancel_button.setText(self.tr("Close"))
        lines = self.text.blockCount()
        self.resize(640, min(280 + lines * self.text.fontMetrics().lineSpacing(), 600))

    def finish(self) -> None:
        self.copy()
        self.set_message(self.tr("Copied."))

    def done(self, result: int) -> None:
        self._lookup.abort()
        super().done(result)

    def search_or_open(self) -> None:
        """Look for the protein in AlphaFold DB; once found, open its page."""
        if self._entry is not None:
            QDesktopServices.openUrl(QUrl(self._entry.page_url))
            return
        self.search_button.setEnabled(False)
        self.set_message(self.tr("Searching AlphaFold DB..."))
        self._lookup.start(protein_checksum(self.translation.protein))

    def _show_entries(self, entries: tuple[AlphaFoldEntry, ...]) -> None:
        if not entries:
            self.set_message(self.tr("No prediction for exactly this protein."))
            return
        self._entry = entry = entries[0]
        parts = [entry.identifier, entry.description]
        if entry.mean_plddt is not None:
            parts.append(f"pLDDT {QLocale().toString(entry.mean_plddt, 'f', 1)}")
        text = " · ".join(filter(None, parts))
        if len(entries) > 1:
            text += self.tr(" (+{0} more)").format(len(entries) - 1)
        self.set_message(text)
        self.search_button.setText(self.tr("Open in AlphaFold DB"))
        self.search_button.setToolTip("")
        self.search_button.setEnabled(True)

    def _show_failure(self, reason: str) -> None:
        self.set_message(
            self.tr("Search in AlphaFold DB failed: {0}").format(reason), warning=True
        )
        self.search_button.setEnabled(True)

    def save_fasta(self) -> None:
        path = self._save()
        if path is None:
            return
        text = self.tr("Saved as {0}.")
        if self._stop_inside:
            text = self.tr(
                "Saved as {0}. The protein has a stop inside; prediction services refuse *."
            )
        self.set_message(text.format(path.name), warning=self._stop_inside)

    def copy(self) -> None:
        """Copy the protein as one line, without numbers."""
        QApplication.clipboard().setText(self.translation.protein)
