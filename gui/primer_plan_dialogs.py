"""Dialogs for planning primers: pairs for several regions at once, and sequencing primers
along a construct. They collect input and show results; the work is done by the
:class:`~gui.primer_planning.PrimerPlanner` they are given.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import replace
from typing import TYPE_CHECKING

from PySide6.QtCore import QCoreApplication, QLocale, Qt
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QDoubleSpinBox,
    QHBoxLayout,
    QLineEdit,
    QMessageBox,
    QProgressDialog,
    QPushButton,
    QRadioButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QWidget,
)

from core.analysis.primer_plan import BatchEntry, DesignTarget
from core.analysis.sequencing_primers import SequencingPlan, SequencingPrimer, WalkSettings
from core.io import SequenceFileError
from core.model import Primer, Strand
from gui.dialog_frame import StepDialog, form_layout, hint, page, range_row, section
from gui.i18n import message_text
from gui.primer_check_text import check_note, pair_lines, pair_summary, site_lines, site_summary
from gui.primer_dialogs import DesignSettingsBox, details_pane, result_table
from gui.primer_style import tm_text
from gui.sequence_view import sequence_font
from gui.settings import DEFAULT_WALK_SETTINGS, remember_size

if TYPE_CHECKING:
    from gui.primer_planning import PrimerPlanner


def _tr(text: str) -> str:
    return QCoreApplication.translate("PrimerPlanDialogs", text)


def _count(value: int) -> str:
    return QLocale().toString(value)


def primer_table_text(primers: list[Primer]) -> str:
    """Name and sequence per line, separated by a tab, as order forms take them."""
    return "".join(f"{primer.name}\t{primer.sequence}\n" for primer in primers)


def base_number(position: int, strand: Strand, length: int, circular: bool) -> int:
    """The 1-based number of the base at a 3' end given as a position between bases: the
    base before it on the forward strand, the one after it on the reverse strand."""
    number = position if strand is Strand.FORWARD else position + 1
    if circular and length:
        number = (number - 1) % length + 1
    return number


def _progress(parent: QWidget, text: str) -> tuple[QProgressDialog, Callable[[int, int], bool]]:
    """A progress dialog that shows after half a second, and the callback for core."""
    dialog = QProgressDialog(text, _tr("Cancel"), 0, 0, parent)
    dialog.setWindowModality(Qt.WindowModality.WindowModal)
    dialog.setMinimumDuration(500)

    def report(done: int, total: int) -> bool:
        dialog.setMaximum(max(total, 1))
        dialog.setValue(min(done, max(total, 1)))
        return not dialog.wasCanceled()

    return dialog, report


def target_table(
    headers: list[str], targets: list[tuple[DesignTarget, str]], planner: PrimerPlanner
) -> QTableWidget:
    """A table of regions to tick: name (with the box), type, location and length."""
    record = planner.record()
    size = len(record) if record is not None else 0
    table = result_table(headers)
    table.setSelectionMode(QTableWidget.SelectionMode.NoSelection)
    table.setRowCount(len(targets))
    for row, (target, kind) in enumerate(targets):
        name = QTableWidgetItem(target.name)
        name.setFlags(name.flags() | Qt.ItemFlag.ItemIsUserCheckable)
        name.setCheckState(Qt.CheckState.Unchecked)
        length = (target.end - target.start) % size if size else target.end - target.start
        table.setItem(row, 0, name)
        table.setItem(row, 1, QTableWidgetItem(kind))
        table.setItem(row, 2, QTableWidgetItem(f"{target.start + 1}..{target.end}"))
        table.setItem(row, 3, QTableWidgetItem(f"{_count(length)} bp"))
    return table


def set_all_ticked(table: QTableWidget, checked: bool) -> None:
    state = Qt.CheckState.Checked if checked else Qt.CheckState.Unchecked
    for row in range(table.rowCount()):
        table.item(row, 0).setCheckState(state)


def set_ticked(
    table: QTableWidget, targets: list[tuple[DesignTarget, str]], names: list[str]
) -> None:
    """Tick the regions with these names, untick the others."""
    for row, (target, _) in enumerate(targets):
        state = Qt.CheckState.Checked if target.name in names else Qt.CheckState.Unchecked
        table.item(row, 0).setCheckState(state)


def ticked(table: QTableWidget, targets: list[tuple[DesignTarget, str]]) -> list[DesignTarget]:
    return [
        target
        for row, (target, _) in enumerate(targets)
        if table.item(row, 0).checkState() == Qt.CheckState.Checked
    ]


class _PlanDialog(StepDialog):
    """What both dialogs share: three steps (what to plan for, the settings, the
    primers), the planner, a summary over the primers and the buttons that put them on
    the list or copy them. :meth:`run` designs and goes to the primers."""

    CHOOSE, SETTINGS, RESULTS = range(3)

    def __init__(self, planner: PrimerPlanner, title: str, parent: QWidget | None) -> None:
        record = planner.record()
        super().__init__(title, parent, facts=record.name if record is not None else "")
        self.planner = planner
        self.summary_label = hint()
        self.summary_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.copy_button = QPushButton(self.tr("Copy"))
        self.copy_button.setToolTip(self.tr("Copy name and sequence of each primer, one per line"))
        self.copy_button.clicked.connect(self.copy)
        self.copy_button.setEnabled(False)
        self.add_footer_button(self.copy_button, {self.RESULTS})
        # Adding is what finishes the dialog; it needs primers.
        self.add_button = self.next_button
        self.cancel_button.setText(self.tr("Close"))

    def primers(self) -> list[Primer]:
        raise NotImplementedError

    def run(self) -> bool:
        raise NotImplementedError

    def _choice_problem(self) -> str:
        """Why nothing can be planned with what is chosen; empty if something can."""
        raise NotImplementedError

    def _go(self, step: int) -> None:
        if self.current_step() != step:
            self._show(step)

    def _refuse(self, step: int, problem: str) -> bool:
        """Go to ``step`` and say what keeps the dialog from going on."""
        self._go(step)
        self.set_message(problem, warning=True)
        return False

    def leave_step(self, step: int) -> bool:
        if step == self.CHOOSE:
            problem = self._choice_problem()
            return self._refuse(step, problem) if problem else True
        if step == self.SETTINGS:
            self.run()
            return False  # run() goes to the primers itself
        return True

    def enter_step(self, step: int) -> None:
        self._update_buttons()

    def _update_buttons(self) -> None:
        ready = bool(self.primers())
        self.copy_button.setEnabled(ready)
        self.add_button.setEnabled(ready or self.current_step() != self.RESULTS)

    def finish(self) -> None:
        if self.add_to_list():
            self.accept()

    def add_to_list(self) -> bool:
        """Put the primers on the primer list; ``False`` if there are none or the list
        cannot be written."""
        primers = self.primers()
        if not primers:
            return False
        try:
            self.planner.add_to_primer_list(primers)
        except SequenceFileError as exc:
            QMessageBox.critical(self, self.windowTitle(), message_text(exc))
            return False
        self.set_message(self.tr("Added {0} primers to the primer list.").format(len(primers)))
        return True

    def copy(self) -> None:
        QApplication.clipboard().setText(primer_table_text(self.primers()))


class BatchDesignDialog(_PlanDialog):
    """Primer pairs for several regions at once: features of the record or the
    selection. Each row gets the best pair primer3 finds, checked on the whole sequence."""

    def __init__(self, planner: PrimerPlanner, parent: QWidget | None = None) -> None:
        super().__init__(planner, _tr("Design Primers for Several Regions"), parent)
        self._targets = planner.batch_targets()
        self._entries: list[BatchEntry] = []

        self.target_table = target_table(
            [self.tr("Region"), self.tr("Type"), self.tr("Location"), self.tr("Length")],
            self._targets,
            planner,
        )
        self.target_table.setVisible(bool(self._targets))
        if self._targets and planner.sequencing_region() is not None:  # selection first
            self.target_table.item(0, 0).setCheckState(Qt.CheckState.Checked)
        self.ticked_hint = hint()
        self.target_table.itemChanged.connect(self._count_ticked)
        all_button = QPushButton(self.tr("All"))
        all_button.clicked.connect(lambda: self.set_all_checked(True))
        none_button = QPushButton(self.tr("None"))
        none_button.clicked.connect(lambda: self.set_all_checked(False))
        pick_row = QHBoxLayout()
        pick_row.addWidget(self.ticked_hint, stretch=1)
        for button in (all_button, none_button):
            button.setAutoDefault(False)
            button.setEnabled(bool(self._targets))
            pick_row.addWidget(button)
        regions_page, regions_layout = page()
        regions_layout.addLayout(pick_row)
        regions_layout.addWidget(self.target_table, stretch=1)
        self.add_step(
            self.tr("Regions"),
            regions_page,
            help=self.tr(
                "The selection and the features of the record. Each ticked region gets the "
                "best pair primer3 finds; pairs are named after their region."
            ),
        )

        self.settings_box = DesignSettingsBox(planner.batch_settings, pair_count=False)
        self.settings_box.exact_box.setChecked(planner.batch_exact_ends)
        settings_page, settings_layout = page(section(self.tr("Primers")), self.settings_box)
        settings_layout.addStretch(1)
        self.add_step(
            self.tr("Settings"),
            settings_page,
            help=self.tr(
                "primer3 looks for pairs around each region; with exact ends the primers "
                "start at its first and last base. Length and Tm are what it aims for; it "
                "may go anywhere between the lowest and highest value."
            ),
            next_text=self.tr("Design"),
        )

        self.table = result_table(
            [
                self.tr("Region"),
                self.tr("Forward (5'→3')"),
                self.tr("Tm"),
                self.tr("Reverse (5'→3')"),
                self.tr("Tm"),
                self.tr("Product"),
                self.tr("Ta"),
                self.tr("On the sequence"),
            ]
        )
        self.table.itemSelectionChanged.connect(self._show_details)
        self.details = details_pane()
        pairs_page, pairs_layout = page(self.summary_label, self.table, self.details)
        pairs_layout.setStretch(1, 1)
        self.add_step(
            self.tr("Pairs"),
            pairs_page,
            help=self.tr(
                "Pairs that bind only at their place are preferred. Ta \u2191 marks the "
                "start of a gradient."
            )
            + "\n\n"
            + check_note(),
            next_text=self.tr("Add to Primer List"),
        )
        self.resize(920, 640)
        remember_size(self)
        self._count_ticked()

    def _count_ticked(self) -> None:
        if not self._targets:
            self.ticked_hint.setText(self.tr("Select a region or annotate features first."))
            return
        self.ticked_hint.setText(
            self.tr("{0} of {1} ticked").format(len(self.chosen_targets()), len(self._targets))
        )

    def set_all_checked(self, checked: bool) -> None:
        set_all_ticked(self.target_table, checked)

    def set_checked(self, names: list[str]) -> None:
        """Tick the regions with these names, untick the others."""
        set_ticked(self.target_table, self._targets, names)

    def chosen_targets(self) -> list[DesignTarget]:
        return ticked(self.target_table, self._targets)

    def _choice_problem(self) -> str:
        return "" if self.chosen_targets() else self.tr("Tick the regions to design pairs for.")

    def run(self) -> bool:
        """Design a pair for each ticked region and show them; ``False`` (with the reason
        in the footer) if none is ticked or the settings contradict each other."""
        problem = self._choice_problem()
        if problem:
            return self._refuse(self.CHOOSE, problem)
        progress, report = _progress(self, self.tr("Designing primers..."))
        try:
            entries = self.planner.design_batch(
                self.chosen_targets(),
                exact_ends=self.settings_box.exact_box.isChecked(),
                settings=self.settings_box.settings(),
                progress=report,
            )
        except ValueError as exc:
            return self._refuse(self.SETTINGS, message_text(exc))
        finally:
            progress.reset()
            progress.deleteLater()
        self._go(self.RESULTS)
        self.show_entries(entries)
        return True

    def show_entries(self, entries: list[BatchEntry]) -> None:
        self._entries = entries
        self.table.setRowCount(len(entries))
        for row, entry in enumerate(entries):
            best = entry.best
            if best is None:
                reason = entry.error or self.tr("primer3 found no pair")
                values = [entry.target.name, reason, "", "", "", "", "", ""]
            else:
                pair, check = best
                suggestion = self.planner.annealing(entry)
                ta = ""
                if suggestion is not None and suggestion.temperature is not None:
                    ta = tm_text(suggestion.temperature)
                    if suggestion.starting_point:
                        ta += " ↑"
                values = [
                    entry.target.name,
                    pair.forward.sequence,
                    tm_text(pair.forward.tm),
                    pair.reverse.sequence,
                    tm_text(pair.reverse.tm),
                    f"{_count(pair.product_size)} bp",
                    ta,
                    pair_summary(check),
                ]
            for column, value in enumerate(values):
                item = QTableWidgetItem(value)
                if column in (1, 3) and best is not None:
                    item.setFont(sequence_font())
                self.table.setItem(row, column, item)
        designed = sum(entry.best is not None for entry in entries)
        specific = sum(entry.best is not None and entry.best[1].is_specific for entry in entries)
        self.summary_label.setText(
            self.tr("Pairs for {0} of {1} regions; {2} bind only at their place.").format(
                designed, len(entries), specific
            )
        )
        self._update_buttons()
        if entries:
            self.table.selectRow(0)

    def _show_details(self) -> None:
        rows = self.table.selectionModel().selectedRows()
        if not rows or rows[0].row() >= len(self._entries):
            self.details.clear()
            return
        entry = self._entries[rows[0].row()]
        best = entry.best
        if best is None:
            self.details.setPlainText(entry.error)
            return
        pair, check = best
        names = (f"{entry.target.name}-F", f"{entry.target.name}-R")
        self.details.setPlainText("\n".join(pair_lines(check, self.planner.conditions, names)))
        self.planner.select(pair.product)

    def primers(self) -> list[Primer]:
        return self.planner.batch_primers(self._entries)


class SequencingPrimersDialog(_PlanDialog):
    """Sequencing primers along the selection, the whole record or features, so that
    reads cover it without gaps. Each feature gets primers of its own, named after it."""

    def __init__(self, planner: PrimerPlanner, parent: QWidget | None = None) -> None:
        super().__init__(planner, _tr("Design Sequencing Primers"), parent)
        self._plans: list[tuple[str, SequencingPlan]] = []
        self._rows: list[tuple[str, SequencingPrimer]] = []
        settings = planner.walk_settings
        record = planner.record()
        self._region = planner.sequencing_region()
        self._features = planner.feature_targets()

        self.whole_button = QRadioButton(self.tr("Whole sequence"))
        self.selection_button = QRadioButton(
            self.tr("Selection {0}..{1}").format(self._region[0] + 1, self._region[1])
            if self._region is not None
            else self.tr("Selection")
        )
        self.selection_button.setEnabled(self._region is not None)
        (self.selection_button if self._region is not None else self.whole_button).setChecked(True)
        self.features_button = QRadioButton(self.tr("Features"))
        self.features_button.setEnabled(bool(self._features))
        self.feature_table = target_table(
            [self.tr("Feature"), self.tr("Type"), self.tr("Location"), self.tr("Length")],
            self._features,
            planner,
        )
        self.min_spacing = self._spin(settings.min_spacing)
        self.max_spacing = self._spin(settings.max_spacing)
        self.skip_box = self._spin(settings.skip, 0)
        self.read_box = self._spin(settings.read_length)
        self.overlap_box = self._spin(
            DEFAULT_WALK_SETTINGS.overlap if settings.overlap is None else settings.overlap, 0
        )
        self.overlap_box.setToolTip(
            self.tr(
                "Regions longer than a read are read forward from the start and reverse "
                "from the end; the reads meet in the middle and overlap by at least this much"
            )
        )
        self.use_list_box = QCheckBox(self.tr("Use primers from the primer list first"))
        self.use_list_box.setToolTip(
            self.tr(
                "Primers of your list that bind once, without mismatches, with a Tm of at least "
                "44 °C and no strong hairpin or dimer, where a primer is needed are taken; "
                "only the gaps get new primers"
            )
        )
        self.use_list_box.setChecked(planner.walk_uses_primer_list)
        self.copy_button.setToolTip(
            self.tr("Copy name and sequence of each primer to order, one per line")
        )

        region_page, region_layout = page(
            self.whole_button, self.selection_button, self.features_button, self.feature_table
        )
        region_layout.setStretch(3, 1)
        self.feature_table.setVisible(bool(self._features))
        if not self._features:
            region_layout.addStretch(1)
        self.add_step(
            self.tr("Region"),
            region_page,
            help=self.tr(
                "The whole sequence, the selection or ticked features. Each feature gets "
                "primers of its own, named after it."
            ),
        )

        self.settings_box = DesignSettingsBox(
            settings.design, region_options=False, pair_count=False
        )
        form = self.settings_box.form  # the walk above primer3's targets, in one form
        form.insertRow(0, section(self.tr("Walk")))
        form.insertRow(1, self.tr("Primers apart"), range_row(self.min_spacing, self.max_spacing))
        form.insertRow(2, self.tr("Unreadable first"), self.skip_box)
        form.insertRow(3, self.tr("Read good for"), self.read_box)
        form.insertRow(4, self.tr("Reads overlap"), self.overlap_box)
        form.insertRow(5, "", self.use_list_box)
        form.insertRow(6, section(self.tr("Primers")))
        settings_page, settings_layout = page(self.settings_box)
        settings_layout.addStretch(1)
        self.add_step(
            self.tr("Settings"),
            settings_page,
            help=self.tr(
                "A read is taken to start the given number of bases after the primer and "
                "to be good for the given length; neighbouring primers lie no further "
                "apart than that, so the reads overlap."
            )
            + "\n\n"
            + self.tr(
                "Up to a read long, the region gets forward primers only; a longer one gets "
                "forward primers from the start and reverse primers from the end, whose "
                "reads meet in the middle. Length and Tm are what primer3 aims for."
            ),
            next_text=self.tr("Design"),
        )

        self.table = result_table(
            [
                self.tr("Name"),
                self.tr("Sequence (5'→3')"),
                self.tr("Primer"),
                self.tr("3' end"),
                self.tr("Tm"),
                self.tr("GC"),
                self.tr("Read"),
                self.tr("On the sequence"),
            ]
        )
        self.table.itemSelectionChanged.connect(self._show_details)
        self.details = details_pane()
        self.name_edit = QLineEdit(self._default_prefix(record.name if record else ""))
        self.name_edit.setMinimumWidth(240)
        self.name_edit.textChanged.connect(self._rename)
        self._name_row = QWidget()
        name_form = form_layout()
        name_form.addRow(self.tr("Names"), self.name_edit)
        self._name_row.setLayout(name_form)
        primers_page, primers_layout = page(
            self.summary_label, self.table, self.details, self._name_row
        )
        primers_layout.setStretch(1, 1)
        self.add_step(
            self.tr("Primers"),
            primers_page,
            help=self.tr(
                "Primers that bind only once are preferred. Copy and Add to Primer List take "
                "only the primers to order; those from your list keep their names."
            )
            + "\n\n"
            + check_note(),
            next_text=self.tr("Add to Primer List"),
        )
        self.resize(920, 640)
        remember_size(self)
        self.features_button.toggled.connect(self._features_chosen)
        self._features_chosen(False)

    def _features_chosen(self, chosen: bool) -> None:
        # Primers for features are named after them.
        self.feature_table.setEnabled(chosen)
        self.name_edit.setEnabled(not chosen)
        self._name_row.setVisible(not chosen)

    def _rename(self) -> None:
        """Give the primers shown the names entered, without designing again."""
        if not self._plans or self.features_button.isChecked():
            return
        self._plans = [(self._prefix(), plan) for _, plan in self._plans]
        self._rows = self._named_rows()
        for row, (name, _) in enumerate(self._rows):
            self.table.item(row, 0).setText(name)

    def _named_rows(self) -> list[tuple[str, SequencingPrimer]]:
        return [
            row
            for prefix, plan in self._plans
            for row in zip(self.planner.sequencing_names(plan, prefix), plan.primers, strict=True)
        ]

    def _choice_problem(self) -> str:
        return "" if self._jobs() else self.tr("Tick the features to sequence.")

    def set_features_ticked(self, names: list[str]) -> None:
        """Choose features and tick those with these names."""
        self.features_button.setChecked(True)
        set_ticked(self.feature_table, self._features, names)

    @staticmethod
    def _default_prefix(name: str) -> str:
        return (name[:12] + "-seq") if name else "seq"

    def _spin(self, value: int, low: int = 1) -> QSpinBox:
        box = QSpinBox()
        box.setRange(low, 5000)
        box.setSingleStep(50)
        box.setValue(value)
        box.setSuffix(self.tr(" bp"))
        return box

    def settings(self) -> WalkSettings:
        """The settings entered. Raises ``ValueError`` if they contradict each other."""
        return WalkSettings(
            min_spacing=self.min_spacing.value(),
            max_spacing=self.max_spacing.value(),
            skip=self.skip_box.value(),
            read_length=self.read_box.value(),
            overlap=self.overlap_box.value(),
            design=self.settings_box.settings(),
        )

    def _fields(self) -> list[tuple[str, str, QWidget]]:
        """The settings the dialog can put right: field of ``WalkSettings`` or of its
        design, label, box."""
        box = self.settings_box
        return [
            ("min_spacing", self.tr("Primers apart, min"), self.min_spacing),
            ("max_spacing", self.tr("Primers apart, max"), self.max_spacing),
            ("skip", self.tr("Unreadable first"), self.skip_box),
            ("read_length", self.tr("Read good for"), self.read_box),
            ("overlap", self.tr("Reads overlap"), self.overlap_box),
            ("min_length", self.tr("Length, min"), box.min_length),
            ("opt_length", self.tr("Length, opt"), box.opt_length),
            ("max_length", self.tr("Length, max"), box.max_length),
            ("min_tm", self.tr("Tm, min"), box.min_tm),
            ("opt_tm", self.tr("Tm, opt"), box.opt_tm),
            ("max_tm", self.tr("Tm, max"), box.max_tm),
        ]

    def _recommended_changes(self, *, keep_what_works: bool) -> dict[str, object]:
        """Fields to set to the recommended values (the defaults) and their new values.

        With ``keep_what_works`` only the walk or only the design part is reset if that
        is enough for settings that work; otherwise everything that differs."""
        fields = self._fields()
        current = {name: box.value() for name, _, box in fields}
        default = DEFAULT_WALK_SETTINGS
        recommended = {
            name: getattr(default, name)
            if hasattr(default, name)
            else getattr(default.design, name)
            for name, _, _ in fields
        }
        walk = {name for name, _, _ in fields[:5]}
        parts = [walk, set(current) - walk] if keep_what_works else []
        for part in [*parts, set(current)]:
            values = {**current, **{name: recommended[name] for name in part}}
            try:
                WalkSettings(
                    **{name: values[name] for name in walk},
                    design=replace(
                        self.planner.walk_settings.design,
                        **{name: v for name, v in values.items() if name not in walk},
                    ),
                )
            except ValueError:
                continue
            return {name: v for name, v in values.items() if v != current[name]}
        return {}

    def _confirm(self, text: str) -> bool:
        answer = QMessageBox.question(self, self.windowTitle(), text)
        return answer == QMessageBox.StandardButton.Yes

    def _offer_recommended(self, problem: str, *, keep_what_works: bool) -> bool:
        """Ask whether to put in the recommended values instead of the ones causing
        ``problem``; True if they were put in."""
        changes = self._recommended_changes(keep_what_works=keep_what_works)
        if not changes:
            return False
        locale = QLocale()

        def shown(box: QWidget, value: object) -> str:
            if isinstance(box, QDoubleSpinBox):
                return locale.toString(float(value), "f", box.decimals()) + box.suffix()
            return locale.toString(int(value)) + box.suffix()

        lines = [
            f"{label}: {shown(box, box.value())} → {shown(box, changes[name])}"
            for name, label, box in self._fields()
            if name in changes
        ]
        question = self.tr("{0}\n\nUse the recommended values and design again?\n\n{1}").format(
            problem, "\n".join(lines)
        )
        if not self._confirm(question):
            return False
        for name, _, box in self._fields():
            if name in changes:
                box.setValue(changes[name])
        return True

    def _jobs(self) -> list[tuple[str, tuple[int, int] | None]]:
        """What to walk: name prefix and region (None: the whole record)."""
        if self.features_button.isChecked():
            return [(t.name, (t.start, t.end)) for t in ticked(self.feature_table, self._features)]
        region = self._region if self.selection_button.isChecked() else None
        return [(self._prefix(), region)]

    def run(self) -> bool:
        """Place primers along what is chosen and show them; ``False`` (with the reason
        in the footer) if nothing is chosen or the settings do not work."""
        problem = self._choice_problem()
        if problem:
            return self._refuse(self.CHOOSE, problem)
        try:
            settings = self.settings()
        except ValueError as exc:
            if self._offer_recommended(message_text(exc), keep_what_works=True):
                return self.run()
            return self._refuse(self.SETTINGS, message_text(exc))
        progress, report = _progress(self, self.tr("Placing sequencing primers..."))
        plans = []
        try:
            for prefix, region in self._jobs():
                plan = self.planner.design_sequencing(
                    region, settings, report, use_primer_list=self.use_list_box.isChecked()
                )
                plans.append((prefix, plan))
        except ValueError as exc:
            self._refuse(self.SETTINGS, message_text(exc))
            return self._offer_recommended(message_text(exc), keep_what_works=False) and self.run()
        finally:
            progress.reset()
            progress.deleteLater()
        self._go(self.RESULTS)
        self.show_plans(plans)
        if any(plan.missing for _, plan in plans) and self._offer_recommended(
            self.tr("With these settings no primer fits some stretches; the reads leave gaps."),
            keep_what_works=False,
        ):
            return self.run()
        return True

    def show_plans(self, plans: list[tuple[str, SequencingPlan]]) -> None:
        """Show the plans of a run, each with the name prefix of its primers."""
        self._plans = plans
        self._rows = self._named_rows()
        self.table.setRowCount(len(self._rows))
        for row, (name, primer) in enumerate(self._rows):
            values = [
                name,
                primer.primer.sequence,
                self.tr("in your list") if primer.existing is not None else self.tr("to order"),
                _count(self._base(primer.three_prime_end, primer.strand)),
                tm_text(primer.primer.tm),
                f"{QLocale().toString(primer.primer.gc_percent, 'f', 0)} %",
                primer.read.to_insdc(),
                site_summary(primer.check),
            ]
            for column, value in enumerate(values):
                item = QTableWidgetItem(value)
                if column == 1:
                    item.setFont(sequence_font())
                self.table.setItem(row, column, item)
        if len(plans) == 1:
            self.summary_label.setText(self.summary(plans[0][1]))
        else:
            self.summary_label.setText(
                "\n".join(
                    f"{prefix}: " + self.summary(plan).replace("\n", " ") for prefix, plan in plans
                )
            )
        self._update_buttons()
        if self._rows:
            self.table.selectRow(0)

    def summary(self, plan: SequencingPlan) -> str:
        forward = sum(p.strand is Strand.FORWARD for p in plan.primers)
        lines = [
            self.tr("{0} primers ({1} forward, {2} reverse).").format(
                len(plan.primers), forward, len(plan.primers) - forward
            )
        ]
        if plan.from_list or (self.use_list_box.isChecked() and self.planner.has_primer_list()):
            lines.append(
                self.tr("{0} are in your primer list, {1} have to be ordered.").format(
                    len(plan.from_list), len(plan.to_order)
                )
            )
        if plan.is_complete:
            lines.append(self.tr("The reads cover the region without gaps."))
        else:
            lines.append(
                self.tr("Not covered: {0}").format(", ".join(g.to_insdc() for g in plan.gaps))
            )
        if plan.single_strand:
            lines.append(
                self.tr("Only one strand: {0}").format(
                    ", ".join(g.to_insdc() for g in plan.single_strand)
                )
            )
        if plan.missing:
            lines.append(
                self.tr("No primer fits the rules with its 3' end in: {0}").format(
                    ", ".join(
                        f"{self._base(m.earliest, m.strand)}..{self._base(m.latest, m.strand)}"
                        for m in plan.missing
                    )
                )
            )
        if plan.nonspecific:
            lines.append(
                self.tr("{0} primers also bind elsewhere; their reads may be mixed.").format(
                    len(plan.nonspecific)
                )
            )
        return "\n".join(lines)

    def _base(self, position: int, strand: Strand) -> int:
        record = self.planner.record()
        if record is None:
            return position
        return base_number(position, strand, len(record), record.is_circular)

    def _show_details(self) -> None:
        rows = self.table.selectionModel().selectedRows()
        if not rows or rows[0].row() >= len(self._rows):
            self.details.clear()
            return
        name, primer = self._rows[rows[0].row()]
        self.details.setPlainText(
            "\n".join(site_lines(primer.check, self.planner.conditions, name))
        )
        self.planner.select(primer.primer.location)

    def _prefix(self) -> str:
        return self.name_edit.text().strip() or "seq"

    def primers(self) -> list[Primer]:
        """The primers to order; those of the primer list are left out (see
        :meth:`~gui.primer_planning.PrimerPlanner.sequencing_primers`)."""
        return [
            primer
            for prefix, plan in self._plans
            for primer in self.planner.sequencing_primers(plan, prefix)
        ]

    def _left_out(self) -> int:
        return sum(len(plan.from_list) for _, plan in self._plans)

    def add_to_list(self) -> bool:
        if not super().add_to_list():
            return False
        if self._left_out():
            self.set_message(
                self.message.text()
                + " "
                + self.tr("{0} primers already in the list were not added again.").format(
                    self._left_out()
                )
            )
        return True

    def copy(self) -> None:
        super().copy()
        note = self.tr("Copied {0} primers to order.").format(len(self.primers()))
        if self._left_out():
            note += " " + self.tr("{0} primers from your list are not included.").format(
                self._left_out()
            )
        self.set_message(note)
