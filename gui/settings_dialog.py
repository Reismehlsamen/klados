"""The settings dialog. It only collects input; the main window applies it."""

from __future__ import annotations

from collections.abc import Callable

from PySide6.QtCore import QLocale, QSize, Qt
from PySide6.QtGui import QColor, QPalette
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QFormLayout,
    QFrame,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QSpinBox,
    QStackedWidget,
    QWidget,
)

from core.analysis import Ladder, LadderDefaults
from core.analysis.orf import MIN_CODONS_FLOOR
from gui.appinfo import APP_NAME
from gui.dialog_frame import StepDialog, form_layout, hint, page
from gui.settings import DEFAULT_METHYLATION, OrfSettings
from gui.spacing import SPACE_S, SPACE_XL
from gui.theme import current_tokens

_CATEGORY_WIDTH = 168


class SettingsDialog(StepDialog):
    """One page per subject, chosen in a list on the left: the language, the gel's default
    ladders, methylation, the ORF search; :meth:`add_page` adds more. The "?" explains the
    page in front."""

    def __init__(
        self,
        ladder_defaults: LadderDefaults,
        ladders: list[Ladder],
        parent: QWidget | None = None,
        *,
        orf_settings: OrfSettings | None = None,
        methylation: frozenset[str] = DEFAULT_METHYLATION,
        language: str = "system",
        updates: tuple[bool, str] = (True, "ask"),
    ) -> None:
        super().__init__(self.tr("Settings"), parent)
        self._page_helps: list[str] = []
        self._page_checks: list[Callable[[], object] | None] = []

        self.categories = category_list()
        self.category_pages = QStackedWidget()
        body = QWidget()
        row = QHBoxLayout(body)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(SPACE_XL)
        row.addWidget(self.categories)
        row.addWidget(self.category_pages, stretch=1)
        self.add_step(self.tr("Settings"), body, next_text=self.tr("Save"))

        self.add_page(
            self.tr("General"),
            self._general_page(language, updates),
            help=self.tr(
                "With updates checked at start, {0} asks GitHub once a day whether there "
                "is a newer version; it sends nothing else. The setup is checked against its "
                "checksum before it runs. Help \u203a Check for Updates asks at any time."
            ).format(APP_NAME),
        )
        self.add_page(
            self.tr("Gel"),
            self._gel_page(ladder_defaults, ladders),
            help=self.tr(
                "The gel loads these ladders unless you pick one yourself. If a "
                "digest has fragments of both kinds, both ladders are loaded: the one "
                "for long fragments on the left, the one for short fragments on the "
                "right."
            ),
        )
        self.add_page(
            self.tr("Enzymes"),
            self._enzyme_page(methylation),
            help=self.tr(
                "Plasmids from the usual E. coli strains (DH5\u03b1, TOP10, XL1-Blue ...) are "
                "Dam and Dcm methylated; PCR products and DNA from dam- dcm- "
                "strains are not. Sites that methylation blocks according to REBASE stay "
                "marked in the map and the sequence but are not cut in the virtual digest."
            ),
        )
        self.add_page(
            self.tr("ORFs"),
            self._orf_page(orf_settings or OrfSettings()),
            help=self.tr(
                "An ORF runs from the first start codon after a stop to the next stop "
                "in the same frame. ORFs are candidates for coding regions, not genes."
            ),
        )
        self.categories.currentRowChanged.connect(self._show_page)
        self.categories.setCurrentRow(0)
        self.resize(820, 500)

    def add_page(
        self,
        title: str,
        widget: QWidget,
        *,
        help: str = "",
        check: Callable[[], object] | None = None,
    ) -> None:
        """A category with its page. The help defaults to the page's ``help_text()``;
        ``check`` raises ``ValueError`` while the page's values contradict each other."""
        if not help and hasattr(widget, "help_text"):
            help = widget.help_text()
        if widget.layout() is not None:  # the frame has the margins
            widget.layout().setContentsMargins(0, 0, 0, 0)
        add_category(self.categories, title)
        self.category_pages.addWidget(widget)
        self._page_helps.append(help)
        self._page_checks.append(check)

    def _show_page(self, row: int) -> None:
        if row < 0:
            return
        self.category_pages.setCurrentIndex(row)
        self.set_help(0, self._page_helps[row])
        self.set_message("")

    def finish(self) -> None:
        if self.check_pages():
            self.accept()

    def check_pages(self) -> bool:
        """Whether the values of every page fit together; if not, the first page whose
        do not comes to the front and says why."""
        for row, check in enumerate(self._page_checks):
            if check is None:
                continue
            try:
                check()
            except ValueError as exc:
                self.categories.setCurrentRow(row)
                self.set_message(str(exc), warning=True)
                return False
        return True

    def done(self, result: int) -> None:
        # In the settings tab (gui/tabs/settings.py) Save applies and the page stays.
        if self.isWindow():
            super().done(result)
        elif result == QDialog.DialogCode.Accepted:
            self.accepted.emit()

    def _gel_page(self, ladder_defaults: LadderDefaults, ladders: list[Ladder]) -> QWidget:
        self.boundary_box = QSpinBox()
        self.boundary_box.setRange(1, 1_000_000)
        self.boundary_box.setSingleStep(100)
        self.boundary_box.setGroupSeparatorShown(True)
        self.boundary_box.setSuffix(" " + self.tr("bp"))
        self.boundary_box.setValue(ladder_defaults.boundary)
        self.small_combo = self._ladder_combo(ladders, ladder_defaults.small)
        self.large_combo = self._ladder_combo(ladders, ladder_defaults.large)
        self.small_label = QLabel()
        self.large_label = QLabel()
        form = form_layout()
        form.addRow(self.tr("Short fragments are shorter than"), self.boundary_box)
        form.addRow(self.small_label, self.small_combo)
        form.addRow(self.large_label, self.large_combo)
        self.boundary_box.valueChanged.connect(self._update_labels)
        self._update_labels()
        return _form_page(form)

    def ladder_defaults(self) -> LadderDefaults:
        return LadderDefaults(
            self.small_combo.currentData(),
            self.large_combo.currentData(),
            self.boundary_box.value(),
        )

    def language(self) -> str:
        return self.language_combo.currentData()

    def _general_page(self, language: str, updates: tuple[bool, str]) -> QWidget:
        self.language_combo = QComboBox()
        # The languages are named in themselves, so that each finds its own.
        for text, value in (
            (self.tr("System"), "system"),
            ("Deutsch", "de"),
            ("English", "en"),
        ):
            self.language_combo.addItem(text, value)
        self.language_combo.setCurrentIndex(max(self.language_combo.findData(language), 0))
        form = form_layout()
        form.addRow(self.tr("Language"), self.language_combo)
        restart = hint(self.tr("Takes effect after restart."))
        restart.setWordWrap(False)  # the field column is only as wide as the combo
        form.addRow("", restart)
        check, mode = updates
        self.update_check_box = QCheckBox(self.tr("Check for updates at start"))
        self.update_check_box.setChecked(check)
        self.update_mode_combo = QComboBox()
        for text, value in (
            (self.tr("Ask before installing"), "ask"),
            (self.tr("Install when {0} closes").format(APP_NAME), "on_exit"),
        ):
            self.update_mode_combo.addItem(text, value)
        self.update_mode_combo.setCurrentIndex(max(self.update_mode_combo.findData(mode), 0))
        form.addRow(self.tr("Updates"), self.update_check_box)
        form.addRow("", self.update_mode_combo)
        return _form_page(form)

    def updates(self) -> tuple[bool, str]:
        """Whether to check for updates at start, and how to install them."""
        return self.update_check_box.isChecked(), self.update_mode_combo.currentData()

    def methylation(self) -> frozenset[str]:
        return frozenset(filter(None, self.methylation_combo.currentData().split(",")))

    def _enzyme_page(self, methylation: frozenset[str]) -> QWidget:
        self.methylation_combo = QComboBox()
        # The data are the methylases as text: Qt cannot compare Python sets in findData.
        for text, value in (
            (self.tr("Dam and Dcm"), "Dam,Dcm"),
            (self.tr("Dam only"), "Dam"),
            (self.tr("Dcm only"), "Dcm"),
            (self.tr("None"), ""),
        ):
            self.methylation_combo.addItem(text, value)
        chosen = self.methylation_combo.findData(",".join(sorted(methylation)))
        self.methylation_combo.setCurrentIndex(max(chosen, 0))
        form = form_layout()
        form.addRow(self.tr("Methylation of the DNA"), self.methylation_combo)
        return _form_page(form)

    def orf_settings(self) -> OrfSettings:
        return OrfSettings(
            min_codons=self.orf_length_box.value(),
            starts=self.orf_starts_combo.currentData(),
            table=self.orf_table_combo.currentData(),
            include_open_ends=self.orf_open_ends_box.isChecked(),
        )

    def _orf_page(self, orf: OrfSettings) -> QWidget:
        self.orf_length_box = QSpinBox()
        self.orf_length_box.setRange(MIN_CODONS_FLOOR, 100_000)
        self.orf_length_box.setSingleStep(25)
        self.orf_length_box.setGroupSeparatorShown(True)
        self.orf_length_box.setSuffix(" " + self.tr("codons"))
        self.orf_length_box.setValue(orf.min_codons)
        self.orf_length_box.setToolTip(
            self.tr("Without the stop codon. NCBI ORFfinder starts at 25 codons (75 nt).")
        )
        self.orf_starts_combo = QComboBox()
        for text, mode in (
            (self.tr("ATG only"), "atg"),
            (self.tr("ATG and alternative start codons"), "alternative"),
            (self.tr("Any codon (stop to stop)"), "any"),
        ):
            self.orf_starts_combo.addItem(text, mode)
        self.orf_starts_combo.setCurrentIndex(max(self.orf_starts_combo.findData(orf.starts), 0))
        self.orf_table_combo = QComboBox()
        for text, table in (
            (self.tr("1  Standard"), 1),
            (self.tr("11  Bacteria, archaea and plastids"), 11),
        ):
            self.orf_table_combo.addItem(text, table)
        self.orf_table_combo.setCurrentIndex(max(self.orf_table_combo.findData(orf.table), 0))
        self.orf_open_ends_box = QCheckBox(
            self.tr("Also ORFs that run off the end of a linear sequence")
        )
        self.orf_open_ends_box.setChecked(orf.include_open_ends)
        form = form_layout()
        form.addRow(self.tr("Minimum length"), self.orf_length_box)
        form.addRow(self.tr("Start codons"), self.orf_starts_combo)
        form.addRow(self.tr("Genetic code"), self.orf_table_combo)
        form.addRow(self.orf_open_ends_box)
        return _form_page(form)

    def _ladder_combo(self, ladders: list[Ladder], chosen: str | None) -> QComboBox:
        combo = QComboBox()
        combo.addItem(self.tr("(no ladder)"), None)
        for ladder in ladders:
            combo.addItem(ladder.name, ladder.name)
            combo.setItemData(combo.count() - 1, ladder.description, Qt.ItemDataRole.ToolTipRole)
        if chosen is not None and combo.findData(chosen) < 0:
            # A ladder of the user that has gone since; kept until another is chosen.
            combo.addItem(self.tr("{0}  (not found)").format(chosen), chosen)
        combo.setCurrentIndex(max(combo.findData(chosen), 0))
        return combo

    def _update_labels(self) -> None:
        boundary = QLocale().toString(self.boundary_box.value())
        self.small_label.setText(self.tr("Ladder for fragments under {0} bp").format(boundary))
        self.large_label.setText(self.tr("Ladder for fragments from {0} bp").format(boundary))


def category_list() -> QListWidget:
    """The categories on the left of the settings and the management tab: the one in
    front in the accent tint, the others on the background."""
    categories = QListWidget()
    categories.setFrameShape(QFrame.Shape.NoFrame)
    categories.setFixedWidth(_CATEGORY_WIDTH)
    t = current_tokens(categories.palette())
    quiet = categories.palette()
    quiet.setColor(QPalette.ColorRole.Highlight, QColor(t.accent_tint))
    quiet.setColor(QPalette.ColorRole.HighlightedText, QColor(t.accent_ink))
    categories.setPalette(quiet)
    return categories


def add_category(categories: QListWidget, title: str) -> None:
    item = QListWidgetItem(title)
    item.setSizeHint(QSize(0, categories.fontMetrics().height() + 2 * SPACE_S + 2))
    categories.addItem(item)


def _form_page(form: QFormLayout) -> QWidget:
    """A page of the settings: the form at the top."""
    widget, layout = page()
    layout.addLayout(form)
    layout.addStretch(1)
    return widget
