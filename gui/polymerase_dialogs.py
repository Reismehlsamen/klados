"""Dialogs for polymerase profiles: the list with the details of each, and the editor for
the user's own. They change profiles only through ``PolymeraseProfiles``.
"""

from __future__ import annotations

from collections.abc import Callable
from html import escape

from PySide6.QtCore import QCoreApplication, QLocale, Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDoubleSpinBox,
    QFrame,
    QHBoxLayout,
    QLineEdit,
    QPlainTextEdit,
    QTextBrowser,
    QWidget,
)

from core.analysis.polymerase import (
    AnnealingRule,
    AnnealingSuggestion,
    PolymeraseProfile,
    ProfileError,
    ProgramStep,
    StepKind,
    copy_profile,
)
from core.analysis.primer import Conditions
from gui.dialog_frame import StepDialog, form_layout, page, range_row, section
from gui.manage_frame import ManageDialog
from gui.polymerases import PolymeraseProfiles
from gui.settings import remember_size
from gui.spacing import SPACE_M, SPACE_XL
from gui.theme import current_tokens


def _tr(text: str) -> str:
    return QCoreApplication.translate("PolymeraseDialogs", text)


def _number(value: float, decimals: int = 1) -> str:
    return QLocale().toString(value, "f", decimals)


def conditions_text(conditions: Conditions, assumed: frozenset[str] = frozenset()) -> str:
    """``50 nM primer, 50 mM Na⁺/K⁺ (assumed), 1.5 mM Mg²⁺, 0.8 mM dNTPs``."""

    def mark(name: str) -> str:
        return " " + _tr("(assumed)") if name in assumed else ""

    primer = _tr("primer")
    return ", ".join(
        [
            f"{_number(conditions.oligo_nm, 0)} nM {primer}{mark('oligo_nm')}",
            f"{_number(conditions.monovalent_mm, 0)} mM Na⁺/K⁺{mark('monovalent_mm')}",
            f"{_number(conditions.divalent_mm)} mM Mg²⁺{mark('divalent_mm')}",
            f"{_number(conditions.dntp_mm)} mM dNTPs{mark('dntp_mm')}",
        ]
    )


def tm_model_text(profile: PolymeraseProfile) -> str:
    """What a Tm under this profile is: the model and the conditions, never a brand."""
    return _tr("Tm after SantaLucia (1998) at {0}").format(
        conditions_text(profile.conditions, profile.assumed)
    )


def rule_text(rule: AnnealingRule) -> str:
    if rule.offset is None:
        text = _tr("No published rule for the annealing temperature.")
    else:
        sign = "+" if rule.offset >= 0 else "\u2212"
        text = _tr("Ta = lower Tm {0} {1} °C").format(sign, _number(abs(rule.offset)))
        if rule.starting_point:
            text += " " + _tr("(where to start a gradient)")
    limits = []
    if rule.minimum is not None:
        limits.append(_tr("at least {0} °C").format(_number(rule.minimum, 0)))
    if rule.maximum is not None:
        limits.append(_tr("at most {0} °C").format(_number(rule.maximum, 0)))
    if limits:
        text += " " + ", ".join(limits) + "."
    if rule.note:
        text += "\n" + rule.note
    return text


def suggestion_text(suggestion: AnnealingSuggestion) -> str:
    """``Ta 63.0 °C (Q5 High-Fidelity, from the lower Tm 60.0 °C)``."""
    if suggestion.temperature is None:
        return _tr("No Ta: {0} has no published rule").format(suggestion.profile)
    text = _tr("Ta {0} °C ({1}, from the lower Tm {2} °C").format(
        _number(suggestion.temperature), suggestion.profile, _number(suggestion.lower_tm)
    )
    if suggestion.corrected_by:
        text += _tr(", own correction {0} °C").format(_number(suggestion.corrected_by))
    if suggestion.clamped:
        text += _tr(", at the limit of the protocol")
    text += ")"
    if suggestion.starting_point:
        text += " " + _tr("\u2013 start of a gradient")
    return text


def _range_text(low: float, high: float, decimals: int = 0) -> str:
    """``30`` where both are the same, else ``25\u201335``."""
    if low == high:
        return _number(low, decimals)
    return f"{_number(low, decimals)}\u2013{_number(high, decimals)}"


def _step_name(kind: StepKind) -> str:
    return {
        StepKind.INITIAL_DENATURATION: _tr("Initial denaturation"),
        StepKind.DENATURATION: _tr("Denaturation"),
        StepKind.ANNEALING: _tr("Annealing"),
        StepKind.EXTENSION: _tr("Extension"),
        StepKind.FINAL_EXTENSION: _tr("Final extension"),
        StepKind.HOLD: _tr("Hold"),
    }[kind]


def _time_text(step: ProgramStep) -> str:
    """``30 s``, ``5\u201310 s``, ``2 min``, ``20\u201330 s/kb``; ``\u221e`` for a hold."""
    if step.seconds is None:
        if step.per_kb is None:
            return "∞"
        low, high = step.per_kb
        return _tr("{0} s/kb").format(_range_text(low, high))
    low, high = step.seconds
    if low == high:
        return _one_time(low)
    if high < 60:
        return _tr("{0} s").format(_range_text(low, high))
    if low % 60 == 0 and high % 60 == 0:
        return _tr("{0} min").format(_range_text(low / 60, high / 60))
    return f"{_one_time(low)}\u2013{_one_time(high)}"


def _one_time(seconds: float) -> str:
    if seconds < 60:
        return _tr("{0} s").format(_number(seconds, 0))
    minutes, rest = (float(part) for part in divmod(int(seconds), 60))
    if rest == 0:
        return _tr("{0} min").format(_number(minutes, 0))
    return _tr("{0} min {1} s").format(_number(minutes, 0), _number(rest, 0))


def _celsius_text(celsius: tuple[float, float] | None) -> str:
    if celsius is None:
        return "\u2013"
    low, high = celsius
    if low == high:
        return _tr("{0} °C").format(_number(low, 0))
    return _tr("{0}\u2013{1} °C").format(_number(low, 0), _number(high, 0))


def program_lines(
    profile: PolymeraseProfile,
    annealing: AnnealingSuggestion | None = None,
    product_bp: int | None = None,
) -> list[str]:
    """The supplier's PCR program for a product, as lines for a details pane.

    Empty for a profile without a published protocol. Steps that run more than once are
    grouped under the number of cycles.
    """
    steps = profile.pcr_program(annealing, product_bp)
    if not steps:
        return []
    header = (
        _tr("PCR program ({0}, product {1} bp)").format(
            profile.name, QLocale().toString(product_bp)
        )
        if product_bp is not None
        else _tr("PCR program ({0})").format(profile.name)
    )
    width = max(len(_step_name(step.kind)) for step in steps) + 2
    lines = [header]
    cycles: tuple[int, int] = (1, 1)
    for step in steps:
        if step.cycles != cycles:
            cycles = step.cycles
            if cycles != (1, 1):
                low, high = (float(part) for part in cycles)
                count = _range_text(low, high)
                lines.append("  " + _tr("{0} cycles").format(count))
        indent = "    " if step.cycles != (1, 1) else "  "
        name = _step_name(step.kind).ljust(width + len("  ") - len(indent))
        lines.append(f"{indent}{name} {_celsius_text(step.celsius):>9}  {_time_text(step)}")
    return lines


def profile_html(profile: PolymeraseProfile, quiet: str) -> str:
    """The buffer and the Ta rule of a profile as a short formatted block; labels, notes
    and the "assumed" marks in the colour ``quiet``."""

    def soft(text: str) -> str:
        return f'<font color="{quiet}">{escape(text)}</font>'

    def heading(text: str) -> str:
        return f"<p><b>{escape(text)}</b></p>"

    def row(label: str, value: str, note: str = "") -> str:
        note = "&nbsp;&nbsp;" + soft(note) if note else ""
        return f"<tr><td>{soft(label)}&nbsp;&nbsp;</td><td>{escape(value)}{note}</td></tr>"

    def assumed(name: str) -> str:
        return _tr("(assumed)") if name in profile.assumed else ""

    c = profile.conditions
    rows = [
        row(_tr("Primer"), f"{_number(c.oligo_nm, 0)} nM", assumed("oligo_nm")),
        row("Na⁺/K⁺", f"{_number(c.monovalent_mm, 0)} mM", assumed("monovalent_mm")),
        row("Mg²⁺", f"{_number(c.divalent_mm)} mM", assumed("divalent_mm")),
        row(_tr("Magnesium salt"), profile.magnesium_salt),
        row("dNTPs", f"{_number(c.dntp_mm)} mM", assumed("dntp_mm")),
    ]
    rows += [
        row(a.name, f"{_number(a.amount)} {a.unit}", _tr("not part of the Tm"))
        for a in profile.additives
    ]
    table = '<table cellspacing="0" cellpadding="2">' + "".join(rows) + "</table>"
    rule = escape(rule_text(profile.annealing)).replace("\n", "<br>")
    parts = []
    if profile.description:
        parts.append(f"<p>{soft(profile.description)}</p>")
    parts += [heading(_tr("Buffer")), table, heading(_tr("Annealing")), f"<p>{rule}</p>"]
    if profile.correction:
        correction = _tr("Own correction: {0} °C ({1})").format(
            _number(profile.correction), profile.correction_note or _tr("no note")
        )
        parts.append(f"<p>{escape(correction)}</p>")
    if profile.source:
        parts += [heading(_tr("Source")), f"<p>{soft(profile.source)}</p>"]
    return "".join(parts)


class ProfileEditor(StepDialog):
    """Asks for a profile of the user's own. With ``save`` the profile is saved on Save,
    and an error keeps the editor open with the reason in its footer."""

    def __init__(
        self,
        profile: PolymeraseProfile,
        parent: QWidget | None = None,
        *,
        save: Callable[[PolymeraseProfile], object] | None = None,
    ) -> None:
        super().__init__(self.tr("Polymerase Profile"), parent)
        self._profile = profile
        self._save = save
        conditions = profile.conditions
        rule = profile.annealing
        self.name_edit = QLineEdit(profile.name)
        self.supplier_edit = QLineEdit(profile.supplier)
        self.description_edit = QLineEdit(profile.description)
        for edit in (self.name_edit, self.supplier_edit, self.description_edit):
            edit.setMinimumWidth(240)
            edit.setCursorPosition(0)
        self.oligo_box = self._number(1, 100_000, conditions.oligo_nm, " nM", 0)
        self.monovalent_box = self._number(0, 2000, conditions.monovalent_mm, " mM", 1)
        self.monovalent_box.setToolTip(self.tr("K⁺, Na⁺ and NH₄⁺ together, plus half of the Tris"))
        self.divalent_box = self._number(0, 200, conditions.divalent_mm, " mM", 2)
        self.dntp_box = self._number(0, 200, conditions.dntp_mm, " mM", 2)
        self.dntp_box.setToolTip(self.tr("The total of all four"))
        self.salt_combo = QComboBox()
        self.salt_combo.addItems(["MgCl2", "MgSO4"])
        self.salt_combo.setCurrentText(profile.magnesium_salt)
        self.salt_combo.setEditable(True)
        self.rule_box = QCheckBox(self.tr("Ta from the lower Tm, plus"))
        self.rule_box.setChecked(rule.offset is not None)
        self.offset_box = self._number(-30, 30, rule.offset or 0.0, " °C", 1)
        self.start_box = QCheckBox(self.tr("Where to start a gradient"))
        self.start_box.setChecked(rule.starting_point)
        self.minimum_box = self._optional(rule.minimum)
        self.maximum_box = self._optional(rule.maximum)
        self.correction_box = self._number(-20, 20, profile.correction, " °C", 1)
        self.correction_box.setToolTip(self.tr("Added to the suggested Ta"))
        self.correction_note_edit = QLineEdit(profile.correction_note)
        self.correction_note_edit.setPlaceholderText(self.tr("e.g. gradient PCR of 10.11.2026"))
        self.correction_note_edit.setMinimumWidth(240)
        self.source_edit = QPlainTextEdit(profile.source)
        self.source_edit.setTabChangesFocus(True)
        self.source_edit.setMaximumHeight(96)

        left = form_layout()
        left.addRow(section(self.tr("Profile")))
        left.addRow(self.tr("Name"), self.name_edit)
        left.addRow(self.tr("Supplier"), self.supplier_edit)
        left.addRow(self.tr("Description"), self.description_edit)
        left.addRow(section(self.tr("Buffer")))
        left.addRow(self.tr("Primer concentration"), self.oligo_box)
        left.addRow("Na⁺/K⁺", self.monovalent_box)
        left.addRow("Mg²⁺", self.divalent_box)
        left.addRow(self.tr("Magnesium salt"), self.salt_combo)
        left.addRow("dNTPs", self.dntp_box)
        offset_row = QHBoxLayout()
        offset_row.setSpacing(SPACE_M)
        offset_row.addWidget(self.offset_box)
        offset_row.addWidget(self.start_box)
        right = form_layout()
        right.addRow(section(self.tr("Annealing")))
        right.addRow(self.rule_box, offset_row)
        right.addRow(self.tr("Ta limits"), range_row(self.minimum_box, self.maximum_box))
        right.addRow(self.tr("Own correction"), self.correction_box)
        right.addRow(self.tr("Correction from"), self.correction_note_edit)
        right.addRow(section(self.tr("Source")))
        right.addRow(self.source_edit)
        body, layout = page()
        columns = QHBoxLayout()
        columns.setSpacing(SPACE_XL * 2)
        columns.addLayout(left)
        columns.addLayout(right, stretch=1)
        columns.setAlignment(left, Qt.AlignmentFlag.AlignTop)
        columns.setAlignment(right, Qt.AlignmentFlag.AlignTop)
        layout.addLayout(columns)
        layout.addStretch(1)
        self.add_step(
            self.tr("Polymerase Profile"),
            body,
            help=self.tr(
                "Na⁺/K⁺ counts K⁺, Na⁺ and NH₄⁺ together and "
                "half of the Tris. dNTPs are the total of all four. The correction is "
                "added to the suggested Ta."
            ),
            next_text=self.tr("Save"),
        )
        self.resize(900, 460)
        remember_size(self)
        self.rule_box.toggled.connect(self.offset_box.setEnabled)
        self.rule_box.toggled.connect(self.start_box.setEnabled)
        self.offset_box.setEnabled(self.rule_box.isChecked())
        self.start_box.setEnabled(self.rule_box.isChecked())

    def _number(
        self, low: float, high: float, value: float, suffix: str, decimals: int
    ) -> QDoubleSpinBox:
        box = QDoubleSpinBox()
        box.setRange(low, high)
        box.setDecimals(decimals)
        box.setValue(value)
        box.setSuffix(suffix)
        return box

    def _optional(self, value: float | None) -> QDoubleSpinBox:
        box = self._number(0, 99, value or 0.0, " °C", 1)
        box.setSpecialValueText(self.tr("none"))
        return box

    def profile(self) -> PolymeraseProfile:
        """The profile entered. Raises ``ProfileError`` or ``ValueError`` if it is none."""
        rule = AnnealingRule(
            offset=self.offset_box.value() if self.rule_box.isChecked() else None,
            minimum=self.minimum_box.value() or None,
            maximum=self.maximum_box.value() or None,
            starting_point=self.rule_box.isChecked() and self.start_box.isChecked(),
            note=self._profile.annealing.note,
        )
        conditions = Conditions(
            self.oligo_box.value(),
            self.monovalent_box.value(),
            self.divalent_box.value(),
            self.dntp_box.value(),
        )
        # A value the user changed is the user's, no longer an assumption.
        assumed = frozenset(
            name
            for name in self._profile.assumed
            if getattr(conditions, name) == getattr(self._profile.conditions, name)
        )
        return PolymeraseProfile(
            name=self.name_edit.text(),
            conditions=conditions,
            annealing=rule,
            supplier=self.supplier_edit.text().strip(),
            description=self.description_edit.text().strip(),
            magnesium_salt=self.salt_combo.currentText().strip() or "MgCl2",
            additives=self._profile.additives,
            cycling=self._profile.cycling,
            assumed=assumed,
            source=self.source_edit.toPlainText().strip(),
            correction=self.correction_box.value(),
            correction_note=self.correction_note_edit.text().strip(),
        )

    def finish(self) -> None:
        try:
            profile = self.profile()
            if self._save is not None:
                self._save(profile)
        except (ProfileError, ValueError) as exc:
            self.set_message(str(exc), warning=True)
            return
        self.accept()


class ProfilesDialog(ManageDialog):
    """The profiles on offer; the user's own can be added, changed and deleted."""

    def __init__(self, profiles: PolymeraseProfiles, parent: QWidget | None = None) -> None:
        super().__init__(
            self.tr("Polymerase Profiles"),
            parent,
            help=self.tr(
                "A profile gives the buffer for the Tm (after SantaLucia 1998) and the "
                "supplier's rule for the annealing temperature. Values marked as assumed are "
                "not published by the supplier; the Tm may differ by a few degrees from the "
                "supplier's own calculator. Built-in profiles cannot be changed: make your "
                "own from one of them."
            ),
            folder=profiles.path.parent,
            size=(860, 540),
        )
        self._profiles = profiles
        self.new_button = self.tool("add", self.tr("New from Selected"), self._new)
        self.edit_button = self.tool("edit", self.tr("Edit"), self._edit)
        self.delete_button = self.tool("delete", self.tr("Delete"), self._delete)
        self.details = QTextBrowser()
        self.details.setFrameShape(QFrame.Shape.NoFrame)
        self.details.setOpenExternalLinks(True)
        self.details.document().setDocumentMargin(0)
        self.details_layout.addWidget(self.details, stretch=1)
        self.list.itemDoubleClicked.connect(lambda _: self._edit())
        profiles.changed.connect(self._fill)
        self._fill()

    def current_name(self) -> str | None:
        return self.current_data()

    def select(self, name: str) -> None:
        self.select_data(name)

    def _fill(self) -> None:
        self.fill_list((profile.name, profile.name) for profile in self._profiles.all())

    def show_current(self) -> None:
        name = self.current_name()
        profile = self._profiles.get(name)
        own = name is not None and self._profiles.is_own(name)
        self.edit_button.setEnabled(own)
        self.delete_button.setEnabled(own)
        self.new_button.setEnabled(profile is not None)
        if profile is None:
            self.show_heading("")
            self.details.clear()
            return
        self.show_heading(profile.name, [profile.supplier, "" if own else self.tr("Built in")])
        quiet = current_tokens(self.palette()).text_3
        self.details.setHtml(profile_html(profile, quiet))

    def _new(self) -> None:
        profile = self._profiles.get(self.current_name())
        if profile is None:
            return
        start = copy_profile(profile, self.tr("{0} (own)").format(profile.name))
        self._run_editor(start, None)

    def _edit(self) -> None:
        name = self.current_name()
        if name is not None and self._profiles.is_own(name):
            self._run_editor(self._profiles.get(name), name)

    def _run_editor(self, profile: PolymeraseProfile, replacing: str | None) -> None:
        editor = ProfileEditor(
            profile,
            self,
            save=lambda edited: self._profiles.save_profile(edited, replacing=replacing),
        )
        if editor.exec() == QDialog.DialogCode.Accepted:
            self.select(editor.profile().name)
        editor.deleteLater()

    def _delete(self) -> None:
        name = self.current_name()
        if name is None or not self._profiles.is_own(name):
            return
        if not self.confirm(self.windowTitle(), self.tr("Delete the profile {0}?").format(name)):
            return
        try:
            self._profiles.delete_profile(name)
        except ProfileError as exc:
            self.set_message(str(exc), warning=True)
