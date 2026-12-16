"""Dialogs for primers: entering one, looking at its properties, designing a pair, and the
page of the settings dialog. They collect input and show results; the main window does
the work through the callables it hands them.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import replace

from PySide6.QtCore import QCoreApplication, QLocale, Qt
from PySide6.QtGui import QPalette
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFormLayout,
    QFrame,
    QLineEdit,
    QPlainTextEdit,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from core.analysis.polymerase import AnnealingSuggestion, PolymeraseProfile
from core.analysis.primer import (
    LONGEST_STRUCTURE_OLIGO,
    STRUCTURE_TM_LIMIT,
    BindingRules,
    Conditions,
    DesignResult,
    DesignSettings,
    PrimerPair,
    PrimerReport,
    Structure,
    StructureKind,
)
from core.analysis.primer_check import PairCheck, SiteCheck
from core.analysis.primer_plan import CheckedDesign
from core.model import Primer, parse_bases
from gui.dialog_frame import StepDialog, form_layout, hint, page, range_row, section
from gui.i18n import message_text
from gui.polymerase_dialogs import program_lines, rule_text, suggestion_text, tm_model_text
from gui.primer_check_text import check_note, pair_lines, pair_summary, site_lines
from gui.primer_style import tm_text
from gui.sequence_view import sequence_font
from gui.settings import remember_size
from gui.spacing import SPACE_S
from gui.table_style import MAX_CHARACTERS_WIDE, style_table


def _tr(text: str) -> str:
    return QCoreApplication.translate("PrimerDialogs", text)


# The longest oligo primer3 computes hairpins and dimers for; a longer selection is no
# primer either.
LONGEST_PRIMER = LONGEST_STRUCTURE_OLIGO


def _number(value: float, decimals: int = 1) -> str:
    return QLocale().toString(value, "f", decimals)


class PrimerDialog(StepDialog):
    """Asks for the name, sequence and description of a primer: adds a new one, or saves
    the changes to ``primer``."""

    def __init__(self, title: str, primer: Primer | None = None, parent: QWidget | None = None):
        super().__init__(title, parent)
        self.name_edit = QLineEdit(primer.name if primer else "")
        self.sequence_edit = QPlainTextEdit(primer.sequence if primer else "")
        self.sequence_edit.setFont(sequence_font())
        self.sequence_edit.setTabChangesFocus(True)
        self.sequence_edit.setPlaceholderText(self.tr("5'→ 3', a tail in front of it"))
        self.description_edit = QLineEdit(primer.description if primer else "")
        for edit in (self.name_edit, self.description_edit):
            edit.textChanged.connect(lambda: self.set_message(""))
        self.sequence_edit.textChanged.connect(lambda: self.set_message(""))

        form = form_layout()
        form.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
        form.addRow(self.tr("Name"), self.name_edit)
        form.addRow(self.tr("Sequence"), self.sequence_edit)
        form.addRow(self.tr("Description"), self.description_edit)
        body, layout = page()
        layout.addLayout(form)
        self.add_step(
            title,
            body,
            help=self.tr(
                "The sequence runs 5'→3', a tail in front of the part that binds. Blanks and "
                "digits are dropped; degenerate bases (IUPAC) are allowed."
            ),
            next_text=self.tr("Add to Primer List") if primer is None else self.tr("Save"),
        )
        self.resize(520, 360)
        remember_size(self)

    def primer(self) -> Primer:
        """The primer entered. Raises ``ValueError`` if it is not one."""
        return Primer(
            self.name_edit.text().strip(),
            parse_bases(self.sequence_edit.toPlainText()),
            self.description_edit.text().strip(),
        )

    def finish(self) -> None:
        self._check_and_accept()

    def _check_and_accept(self) -> None:
        try:
            self.primer()
        except ValueError as exc:
            self.set_message(message_text(exc), warning=True)
            return
        self.accept()


def _structure_name(kind: StructureKind) -> str:
    return {
        StructureKind.HAIRPIN: _tr("Hairpin"),
        StructureKind.SELF_DIMER: _tr("Self-dimer"),
        StructureKind.SELF_DIMER_3_PRIME: _tr("Self-dimer at the 3' end"),
        StructureKind.HETERODIMER: _tr("Dimer of the two primers"),
        StructureKind.HETERODIMER_3_PRIME: _tr("Dimer at a 3' end"),
    }[kind]


def structure_lines(structure: Structure, name: str | None = None) -> list[str]:
    """A structure as lines of text: what, ΔG, Tm, whether it is a concern, the drawing."""
    name = name or _structure_name(structure.kind)
    if not structure.found:
        return [_tr("{0}: none").format(name)]
    verdict = (
        _tr("stable, may interfere")
        if structure.is_concern
        else _tr("melts below {0} °C").format(_number(STRUCTURE_TM_LIMIT, 0))
    )
    lines = [
        _tr("{0}: ΔG {1} kcal/mol at {2} °C, Tm {3}  ({4})").format(
            name,
            _number(structure.delta_g, 2),
            _number(structure.temperature, 0),
            tm_text(structure.tm),
            verdict,
        )
    ]
    lines.extend("    " + line for line in structure.drawing)
    return lines


def report_text(
    report: PrimerReport,
    profile: PolymeraseProfile,
    pair: tuple[Structure, ...] = (),
    annealing: AnnealingSuggestion | None = None,
    annealing_basis: str = "",
) -> str:
    """The properties of a primer, and of a pair if ``pair`` is given, as plain text.

    ``annealing`` is the suggested Ta for the pair, ``annealing_basis`` says which Tm
    values it starts from.
    """
    lines = [
        _tr("{0} nt, GC {1} %, Tm {2}").format(
            report.length, _number(report.gc_percent), tm_text(report.tm)
        ),
        _tr("Profile: {0}").format(profile.name),
        tm_model_text(profile),
    ]
    if annealing is not None:
        lines.append(suggestion_text(annealing))
        if annealing_basis:
            lines.append(annealing_basis)
    if report.tm is None:
        lines.append(
            _tr(
                "A degenerate primer has no single Tm; structures are only computed for "
                "A, C, G and T."
            )
        )
    for structure in report.structures:
        lines.append("")
        lines.extend(structure_lines(structure))
    # pair_structures gives the dimer anywhere, then with the 3' end of either primer.
    names = [
        _tr("Dimer of the two primers"),
        _tr("Dimer at the 3' end of the first primer"),
        _tr("Dimer at the 3' end of the second primer"),
    ]
    for name, structure in zip(names, pair, strict=False):
        lines.append("")
        lines.extend(structure_lines(structure, name))
    return "\n".join(lines)


class PrimerPropertiesDialog(StepDialog):
    """Tm, hairpin and dimers of a primer, and the dimers with a second one."""

    def __init__(
        self,
        sequence: str,
        profile: PolymeraseProfile,
        analyze: Callable[[str], PrimerReport],
        pair: Callable[[str, str], tuple[Structure, ...]],
        parent: QWidget | None = None,
        *,
        partner: str = "",
        annealing: Callable[[str, str], tuple[AnnealingSuggestion, str]] | None = None,
        check: Callable[[str, str], SiteCheck | PairCheck | None] | None = None,
    ) -> None:
        super().__init__(self.tr("Primer Properties"), parent, facts=profile.name)
        self._profile = profile
        self._analyze = analyze
        self._pair = pair
        self._annealing = annealing
        self._check = check
        self.sequence_edit = QLineEdit(sequence)
        self.sequence_edit.setFont(sequence_font())
        self.partner_edit = QLineEdit(partner)
        self.partner_edit.setFont(sequence_font())
        self.partner_edit.setPlaceholderText(self.tr("Optional"))
        self.result = details_pane(fit=False)  # the results fill the page
        self.result.setPlaceholderText(self.tr("Enter a primer."))

        form = form_layout()
        form.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
        form.addRow(self.tr("Primer (5'→3')"), self.sequence_edit)
        form.addRow(self.tr("Second primer"), self.partner_edit)
        body, layout = page()
        layout.addLayout(form)
        layout.addSpacing(SPACE_S)
        layout.addWidget(self.result, stretch=1)
        self.add_step(
            self.tr("Properties"),
            body,
            help=self.tr(
                "Tm by nearest neighbours (SantaLucia 1998) on the perfect complement, "
                "under the buffer of the polymerase profile; structures by primer3. "
                "The supplier's own calculator may differ by a few degrees. The profile "
                "is chosen under Edit \u2192 Settings \u2192 Primers."
            ),
            next_text=self.tr("Calculate"),
        )
        self.cancel_button.setText(self.tr("Close"))
        self.resize(760, 600)
        remember_size(self)
        if self.sequence_edit.text().strip():
            self.calculate()

    def finish(self) -> None:
        self.calculate()

    def calculate(self) -> None:
        self.result.clear()
        self.set_message("")
        try:
            sequence = parse_bases(self.sequence_edit.text())
            partner = parse_bases(self.partner_edit.text())
            if not sequence:
                self.set_message(self.tr("Enter a primer."), warning=True)
                return
            report = self._analyze(sequence)
            pair = self._pair(sequence, partner) if partner else ()
            annealing, basis = None, ""
            if partner and self._annealing is not None:
                annealing, basis = self._annealing(sequence, partner)
            check = self._check(sequence, partner) if self._check is not None else None
        except ValueError as exc:
            self.set_message(message_text(exc), warning=True)
            return
        if report.tm is not None and report.length > LONGEST_PRIMER:
            # Tm and binding sites still hold; primer3 folds no oligo this long.
            self.set_message(
                self.tr("Hairpins and dimers are computed for primers of up to {0} nt.").format(
                    LONGEST_PRIMER
                )
            )
        text = report_text(report, self._profile, pair, annealing, basis)
        if check is not None:
            text += "\n\n" + "\n".join(check_text(check, self._profile.conditions))
        self.result.setPlainText(text)


def check_text(check: SiteCheck | PairCheck, conditions: Conditions | None) -> list[str]:
    """Where a primer or a pair binds on the shown sequence, for the properties."""
    lines = [_tr("On the sequence shown:")]
    if isinstance(check, PairCheck):
        lines += pair_lines(check, conditions, (_tr("First primer"), _tr("Second primer")))
    else:
        lines += site_lines(check, conditions)
    return lines


class DesignSettingsBox(QWidget):
    """The settings primer3 aims for, as form rows: lengths and Tm; for a region also
    exact ends and the flank (``region_options``), and the number of pairs
    (``pair_count``). Put a :func:`gui.dialog_frame.section` above it."""

    def __init__(
        self,
        settings: DesignSettings | None = None,
        parent: QWidget | None = None,
        *,
        region_options: bool = True,
        pair_count: bool = True,
    ) -> None:
        super().__init__(parent)
        settings = settings or DesignSettings()
        self._defaults = settings
        self.exact_box = QCheckBox(self.tr("Primers start exactly at the ends of the region"))
        self.exact_box.setToolTip(
            self.tr(
                "For amplifying a gene from its first to its last base; otherwise the "
                "primers lie in the flanks"
            )
        )
        self.flank_box = _spin(0, 5000, settings.flank, self.tr(" bp"))
        self.flank_box.setSingleStep(50)
        self.min_length = _spin(8, 35, settings.min_length, " nt")
        self.opt_length = _spin(8, 35, settings.opt_length, " nt")
        self.max_length = _spin(8, 35, settings.max_length, " nt")
        self.min_tm = _tm_box(settings.min_tm)
        self.opt_tm = _tm_box(settings.opt_tm)
        self.max_tm = _tm_box(settings.max_tm)
        self.pairs_box = _spin(1, 20, settings.pairs, "")

        self.form = form_layout()
        self.setLayout(self.form)
        if region_options:
            self.form.addRow(self.exact_box)
            self.form.addRow(self.tr("Search each side"), self.flank_box)
        self.form.addRow(
            self.tr("Length"), range_row(self.min_length, self.max_length, self.opt_length)
        )
        self.form.addRow(self.tr("Tm"), range_row(self.min_tm, self.max_tm, self.opt_tm))
        if pair_count:
            self.form.addRow(self.tr("Pairs"), self.pairs_box)
        self.exact_box.toggled.connect(self.flank_box.setDisabled)

    def settings(self) -> DesignSettings:
        """The settings entered. Raises ``ValueError`` if they contradict each other."""
        return replace(
            self._defaults,
            min_length=self.min_length.value(),
            opt_length=self.opt_length.value(),
            max_length=self.max_length.value(),
            min_tm=self.min_tm.value(),
            opt_tm=self.opt_tm.value(),
            max_tm=self.max_tm.value(),
            flank=self.flank_box.value(),
            pairs=self.pairs_box.value(),
        )


def _spin(low: int, high: int, value: int, suffix: str) -> QSpinBox:
    box = QSpinBox()
    box.setRange(low, high)
    box.setValue(value)
    box.setSuffix(suffix)
    return box


def _tm_box(value: float) -> QDoubleSpinBox:
    box = QDoubleSpinBox()
    box.setRange(30.0, 85.0)
    box.setDecimals(1)
    box.setValue(value)
    box.setSuffix(" °C")
    return box


def result_table(headers: list[str]) -> QTableWidget:
    """A read-only table of results, one row selected at a time, in the look of the
    tables of panel C."""
    table = QTableWidget(0, len(headers))
    table.setHorizontalHeaderLabels(headers)
    style_table(table, characters=MAX_CHARACTERS_WIDE)
    return table


def details_pane(*, fit: bool = True) -> QPlainTextEdit:
    """A read-only text field in the sequence font, for the details of one row: an
    inset on the quiet stripe colour, without a frame. With ``fit`` it is as high as its
    lines, up to :data:`DETAILS_LINES`; without, the caller sizes it."""
    pane = QPlainTextEdit()
    pane.setReadOnly(True)
    pane.setFont(sequence_font())
    pane.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
    pane.setFrameShape(QFrame.Shape.NoFrame)
    pane.setBackgroundRole(QPalette.ColorRole.AlternateBase)
    pane.viewport().setBackgroundRole(QPalette.ColorRole.AlternateBase)
    pane.document().setDocumentMargin(SPACE_S)
    if fit:
        pane.textChanged.connect(lambda: _fit_lines(pane))
        _fit_lines(pane)
    return pane


#: The details pane grows with its text up to this many lines, then scrolls.
DETAILS_LINES = 12


def _fit_lines(pane: QPlainTextEdit) -> None:
    """As high as its lines (whole lines only, so none is cut in half)."""
    lines = min(max(pane.blockCount(), 3), DETAILS_LINES)
    margins = 2 * pane.document().documentMargin() + 2 * pane.frameWidth()
    pane.setFixedHeight(round(lines * pane.fontMetrics().lineSpacing() + margins) + 2)


class DesignDialog(StepDialog):
    """Asks primer3 for a pair around the selected region and shows the candidates, each
    checked on the whole sequence. Two steps: the settings, then the pairs; :meth:`run`
    designs and goes to the pairs, so the window can open with them."""

    SETTINGS, PAIRS = range(2)

    def __init__(
        self,
        region_text: str,
        design: Callable[[bool, DesignSettings], CheckedDesign | DesignResult],
        add_pair: Callable[[PrimerPair, str], None],
        parent: QWidget | None = None,
        *,
        settings: DesignSettings | None = None,
        annealing: Callable[[PrimerPair], AnnealingSuggestion] | None = None,
        conditions: Conditions | None = None,
        profile: PolymeraseProfile | None = None,
    ) -> None:
        super().__init__(self.tr("PCR Primers"), parent, facts=region_text)
        self._design = design
        self._add_pair = add_pair
        self._annealing = annealing
        self._conditions = conditions
        self._profile = profile
        self._result: CheckedDesign | DesignResult | None = None

        self.settings_box = DesignSettingsBox(settings)
        self.exact_box = self.settings_box.exact_box
        settings_page, settings_layout = page(section(self.tr("Primers")), self.settings_box)
        settings_layout.addStretch(1)
        self.add_step(
            self.tr("Settings"),
            settings_page,
            help=self.tr(
                "primer3 looks for pairs around the region; with exact ends the primers "
                "start at its first and last base. Length and Tm are what it aims for; it "
                "may go anywhere between the lowest and highest value."
            ),
            next_text=self.tr("Design"),
        )

        self.table = result_table(
            [
                self.tr("Forward (5'→3')"),
                self.tr("Tm"),
                self.tr("Reverse (5'→3')"),
                self.tr("Tm"),
                self.tr("Product"),
                self.tr("Ta"),
                self.tr("On the sequence"),
                self.tr("Notes"),
            ]
        )
        self.table.itemSelectionChanged.connect(self._selection_changed)
        self.details = details_pane()
        self.name_edit = QLineEdit()
        self.name_edit.setPlaceholderText(self.tr("e.g. tetA"))
        self.name_edit.setMinimumWidth(240)
        self.name_edit.textChanged.connect(lambda: self.set_message(""))
        name_row = form_layout()
        name_row.addRow(self.tr("Name"), self.name_edit)
        self.empty_hint = hint()
        self.empty_hint.hide()
        pairs_page, pairs_layout = page(self.table, self.empty_hint, self.details)
        pairs_layout.setStretch(0, 1)
        pairs_layout.addSpacing(SPACE_S)
        pairs_layout.addLayout(name_row)
        self.add_step(
            self.tr("Pairs"),
            pairs_page,
            help=self._pairs_help(()),
            next_text=self.tr("Add to Primer List"),
        )
        # The button that adds; it needs a chosen pair.
        self.add_button = self.next_button
        self.cancel_button.setText(self.tr("Close"))
        self.step_changed.connect(lambda _step: self._selection_changed())
        self.resize(920, 640)
        remember_size(self)

    def _pairs_help(self, explanation: tuple[str, ...] | list[str]) -> str:
        text = (
            self.tr(
                "Candidates from primer3; pairs that bind only at their place come first, "
                "then by primer3's penalty. Ta ↑ marks the start of a gradient."
            )
            + "\n\n"
            + check_note()
        )
        if explanation:
            text += "\n\n" + "\n".join(explanation)
        return text

    def leave_step(self, step: int) -> bool:
        if step == self.SETTINGS:
            self.run()
            return False  # run() goes to the pairs itself
        return True

    def settings(self) -> DesignSettings:
        """The settings entered. Raises ``ValueError`` if they contradict each other."""
        return self.settings_box.settings()

    def run(self) -> bool:
        """Design with the settings entered and show the pairs; ``False`` (with the
        reason in the footer) if the settings contradict each other."""
        try:
            result = self._design(self.exact_box.isChecked(), self.settings())
        except ValueError as exc:
            self.go_to(self.SETTINGS)
            self.set_message(message_text(exc), warning=True)
            return False
        self.show_result(result)
        if self.current_step() != self.PAIRS:
            self._show(self.PAIRS)
        return True

    def show_result(self, result: CheckedDesign | DesignResult) -> None:
        self._result = result
        checks = getattr(result, "checks", ())
        self.table.setRowCount(len(result.pairs))
        for row, pair in enumerate(result.pairs):
            problems = [*pair.forward.problems, *pair.reverse.problems]
            values = [
                pair.forward.sequence,
                tm_text(pair.forward.tm),
                pair.reverse.sequence,
                tm_text(pair.reverse.tm),
                f"{QLocale().toString(pair.product_size)} bp",
                self._ta_text(pair),
                pair_summary(checks[row]) if row < len(checks) else "",
                "; ".join(dict.fromkeys(problems)),
            ]
            for column, value in enumerate(values):
                item = QTableWidgetItem(value)
                if column in (0, 2):
                    item.setFont(sequence_font())
                self.table.setItem(row, column, item)
        self.set_help(self.PAIRS, self._pairs_help(result.explanation))
        found = bool(result.pairs)
        self.table.setVisible(found)
        self.empty_hint.setVisible(not found)
        if found:
            self.table.selectRow(0)
        else:
            self.details.clear()
            self.empty_hint.setText(
                self.tr("primer3 found no pair.") + "\n" + "\n".join(result.explanation)
            )

    def _selection_changed(self) -> None:
        pair = self.selected_pair()
        self.add_button.setEnabled(pair is not None or self.current_step() != self.PAIRS)
        check = self.selected_check()
        lines = pair_lines(check, self._conditions) if check is not None else []
        program = self._program_lines(pair)
        if lines and program:
            lines.append("")
        self.details.setPlainText("\n".join(lines + program))
        self.details.setVisible(bool(lines or program))

    def _program_lines(self, pair: PrimerPair | None) -> list[str]:
        """The PCR program of the profile for a pair, empty without one of the two."""
        if pair is None or self._profile is None or self._annealing is None:
            return []
        return program_lines(self._profile, self._annealing(pair), pair.product_size)

    def _ta_text(self, pair: PrimerPair) -> str:
        if self._annealing is None:
            return ""
        suggestion = self._annealing(pair)
        if suggestion.temperature is None:
            return "\u2013"
        text = tm_text(suggestion.temperature)
        return text + " \u2191" if suggestion.starting_point else text

    def _selected_row(self) -> int | None:
        rows = self.table.selectionModel().selectedRows() if self._result else []
        return rows[0].row() if rows else None

    def selected_pair(self) -> PrimerPair | None:
        row = self._selected_row()
        if row is None or self._result is None:
            return None
        return self._result.pairs[row]

    def selected_check(self) -> PairCheck | None:
        row = self._selected_row()
        checks = getattr(self._result, "checks", ())
        return checks[row] if row is not None and row < len(checks) else None

    def finish(self) -> None:
        if self._add_selected():
            self.accept()

    def _add_selected(self) -> bool:
        pair = self.selected_pair()
        if pair is None:
            return False
        name = self.name_edit.text().strip()
        if not name:
            self.set_message(self.tr("Give the pair a name."), warning=True)
            self.name_edit.setFocus()
            return False
        self._add_pair(pair, name)
        self.set_message(self.tr("Added {0}-F and {0}-R to the primer list.").format(name))
        return True


class PrimerSettingsPage(QWidget):
    """The page of the settings dialog: the polymerase profile and the binding rules.
    What they mean is in :meth:`help_text`, for the "?" of the dialog."""

    def __init__(
        self,
        profiles: list[PolymeraseProfile],
        current: str,
        rules: BindingRules,
        parent: QWidget | None = None,
    ) -> None:
        super().__init__(parent)
        self._profiles = {profile.name: profile for profile in profiles}
        self.profile_combo = QComboBox()
        for profile in profiles:
            self.profile_combo.addItem(profile.name, profile.name)
        self.profile_combo.setCurrentIndex(max(self.profile_combo.findData(current), 0))
        self.profile_details = hint()
        self.profile_details.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.profile_combo.currentIndexChanged.connect(self._show_profile)

        self.three_prime_box = QSpinBox()
        self.three_prime_box.setRange(1, 30)
        self.three_prime_box.setValue(rules.three_prime_matches)
        self.three_prime_box.setSuffix(self.tr(" bases"))
        self.annealed_box = QSpinBox()
        self.annealed_box.setRange(1, 60)
        self.annealed_box.setValue(rules.min_annealed)
        self.annealed_box.setSuffix(self.tr(" bases"))
        self.mismatch_box = QSpinBox()
        self.mismatch_box.setRange(0, 10)
        self.mismatch_box.setValue(rules.max_mismatches)

        form = form_layout()
        form.addRow(section(self.tr("Polymerase profile")))
        form.addRow(self.tr("Polymerase"), self.profile_combo)
        form.addRow(self.profile_details)
        form.addRow(section(self.tr("Binding sites")))
        form.addRow(self.tr("Paired 3' end, at least"), self.three_prime_box)
        form.addRow(self.tr("Annealed part, at least"), self.annealed_box)
        form.addRow(self.tr("Mismatches, at most"), self.mismatch_box)
        layout = QVBoxLayout(self)
        layout.addLayout(form)
        layout.addStretch(1)
        self._show_profile()

    def help_text(self) -> str:
        """What the page means, for the "?" of the dialog it sits in."""
        return (
            self.tr(
                "The profile gives the buffer for Tm, hairpins and dimers and the "
                "supplier's rule for the annealing temperature. Own profiles are made "
                "under Primers \u2192 Polymerase Profiles."
            )
            + "\n\n"
            + self.tr(
                "A primer binds where its 3' end pairs perfectly. Towards the 5' end "
                "mismatches are allowed; what does not pair is the primer's tail."
            )
        )

    def _show_profile(self) -> None:
        profile = self._profiles.get(self.profile_name())
        if profile is None:
            self.profile_details.clear()
            return
        self.profile_details.setText(tm_model_text(profile) + "\n" + rule_text(profile.annealing))

    def profile_name(self) -> str:
        return self.profile_combo.currentData()

    def rules(self) -> BindingRules:
        """Raises ``ValueError`` if the annealed part is shorter than the paired end."""
        return BindingRules(
            self.three_prime_box.value(), self.annealed_box.value(), self.mismatch_box.value()
        )
