"""The primer list, binding sites, primer design, polymerase profiles and the

A part of the main window (``MainWindow`` inherits it); its methods use the window's
state as ``self``.
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

from PySide6.QtCore import QLocale, Qt
from PySide6.QtGui import QAction
from PySide6.QtWidgets import QComboBox, QDialog, QFileDialog, QMessageBox, QTableView

from core.analysis import RecordKind
from core.analysis.classify import PRIMER_MAX_LENGTH
from core.analysis.polymerase import AnnealingSuggestion, PolymeraseProfile
from core.analysis.primer import (
    BindingRules,
    Conditions,
    DesignSettings,
    PrimerPair,
    PrimerReport,
    Structure,
    analyze_primer,
    binding_feature,
    find_all_binding_sites,
    is_degenerate,
    melting_temperature,
    pair_structures,
)
from core.analysis.primer_check import PairCheck, SiteCheck
from core.analysis.primer_plan import CheckedDesign, design_checked_pcr_primers
from core.io import SequenceFileError, read_file
from core.io.primers import read_primer_csv, write_primer_csv
from core.model import Primer, SequenceRecord, Strand, parse_bases
from gui.icons import icon
from gui.panel import EmptyHint, Panel, tool_button
from gui.polymerases import PolymeraseProfiles, default_profile_path
from gui.primer_dialogs import (
    LONGEST_PRIMER,
    DesignDialog,
    PrimerDialog,
    PrimerPropertiesDialog,
)
from gui.primer_planning import PrimerPlanner
from gui.primer_style import PrimerSite
from gui.primer_table import PrimerTableModel
from gui.primers import PrimerLibrary, default_primer_list_path
from gui.settings import (
    DEFAULT_POLYMERASE,
    binding_rules,
    polymerase_profile_name,
    primer_sites_shown,
    save_binding_rules,
    save_polymerase_profile_name,
    save_primer_sites_shown,
)
from gui.table_style import MAX_CHARACTERS_WIDE, style_table


class PrimerCommands:
    """The primer list, binding sites, primer design, polymerase profiles and the
    cloning primers."""

    @property
    def polymerase_profile(self) -> PolymeraseProfile:
        """The polymerase whose buffer and annealing rule apply."""
        found = self.polymerases.get(self._polymerase_name)
        return found or self.polymerases.get_or_standard(DEFAULT_POLYMERASE)

    @property
    def primer_conditions(self) -> Conditions:
        """Reaction conditions for Tm, hairpins and dimers: those of the profile."""
        return self.polymerase_profile.conditions

    def set_polymerase_profile(self, name: str) -> None:
        """Use another polymerase profile; Tm values follow. Kept for the next session."""
        self._polymerase_name = name
        save_polymerase_profile_name(name)
        self._find_primer_sites()
        self._update_legends()

    def annealing_suggestion(self, first: str, second: str) -> tuple[AnnealingSuggestion, str]:
        """The Ta for two primers under the current profile, and which Tm it starts from.

        A primer that binds the current record counts with the part that anneals there
        (its first site), the one that matters in the first cycles; otherwise as a whole.

        Raises:
            ValueError: if a primer is degenerate or not DNA.
        """
        tms, parts = [], []
        for sequence in (first, second):
            sequence = parse_bases(sequence)
            mark = self._first_site_of(sequence)
            if mark is not None and mark.site.tail:
                tm = melting_temperature(mark.site.annealed, self.primer_conditions)
                parts.append(
                    self.tr("{0}: annealed part, {1} nt").format(mark.name, len(mark.site.annealed))
                )
            else:
                tm = melting_temperature(sequence, self.primer_conditions)
                parts.append(self.tr("{0} nt, whole primer").format(len(sequence)))
            tms.append(tm)
        suggestion = self.polymerase_profile.suggest_annealing(*tms)
        return suggestion, self.tr("Tm from: {0}").format("; ".join(parts))

    def pair_annealing(self, pair: PrimerPair) -> AnnealingSuggestion:
        """The Ta for a designed pair, whose primers anneal over their whole length."""
        return self.polymerase_profile.suggest_annealing(pair.forward.tm, pair.reverse.tm)

    def _first_site_of(self, sequence: str) -> PrimerSite | None:
        return next((m for m in self._primer_sites if m.site.primer == sequence), None)

    @property
    def binding_rules(self) -> BindingRules:
        return self._binding_rules

    def set_binding_rules(self, rules: BindingRules) -> None:
        """Change when a primer counts as binding. Kept for the next session."""
        self._binding_rules = rules
        save_binding_rules(rules)
        self._find_primer_sites()

    def primer_sites(self) -> list[PrimerSite]:
        """Where the primers of the list bind on the current record, shown or not."""
        return list(self._primer_sites)

    def set_primer_sites_shown(self, shown: bool) -> None:
        """Show or hide primer sites in the map and the sequence. Kept for the next session."""
        self.show_primers_action.setChecked(shown)
        save_primer_sites_shown(shown)
        self._show_primer_sites_in_views()

    def set_primer_filter(self, binding_only: bool) -> None:
        """List only the primers that bind the current record, or all of them."""
        self._primers_binding_only = binding_only
        self.primer_filter_combo.setCurrentIndex(int(not binding_only))
        self._fill_primer_table()

    def primer_list(self) -> list[Primer]:
        """The primers of the lab's list, in the order of the list."""
        return self.primer_library.primers()

    def add_primers(self, primers: list[Primer]) -> None:
        """Add primers to the list. Raises ``SequenceFileError`` if it cannot be written."""
        self.primer_library.add(primers)

    def replace_primer(self, index: int, primer: Primer) -> None:
        self.primer_library.replace(index, primer)

    def remove_primers(self, indices: list[int]) -> None:
        self.primer_library.remove(indices)

    def import_primers(self, path: Path) -> int:
        """Add every record of a sequence file that can be a primer; returns how many.

        Raises:
            SequenceFileError: if the file cannot be read or the list cannot be written.
        """
        result = read_file(path)
        primers, skipped = self._primers_from_records(result.records)
        self.add_primers(primers)
        messages = list(result.warnings)
        if skipped:
            messages.append(
                self.tr("Not taken as primers, too long or not DNA: {0}").format(", ".join(skipped))
            )
        self._show_messages(tuple(messages))
        return len(primers)

    def import_primers_csv(self, path: Path) -> int:
        """Add the primers of a CSV file to the list; returns how many. What could not be
        read is shown as a message.

        Raises:
            SequenceFileError: if the file cannot be read or the list cannot be written.
        """
        result = read_primer_csv(path)
        if result.primers:
            self.add_primers(list(result.primers))
        self._show_messages(result.warnings)
        return len(result.primers)

    def export_primers_csv(self, path: Path) -> None:
        """Write the whole primer list as CSV. Raises ``SequenceFileError``."""
        write_primer_csv(path, self.primer_list())

    def add_open_primers_to_list(self) -> int:
        """Add the records of the open file that are primers; returns how many."""
        if self.document is None:
            return 0
        records = [
            record
            for index, record in enumerate(self.document.records)
            if self.record_kind(index).kind is RecordKind.PRIMER
        ]
        primers, _ = self._primers_from_records(records)
        self.add_primers(primers)
        return len(primers)

    def select_primer_site(self, row: int) -> PrimerSite | None:
        """Select where the primer in this row of the table binds, the next site each time."""
        if not 0 <= row < self.primer_model.rowCount():
            return None
        sites = self.primer_model.sites(row)
        if not sites:
            return None
        current = self.selection.location
        locations = [mark.location for mark in sites]
        following = (locations.index(current) + 1) % len(sites) if current in locations else 0
        mark = sites[following]
        self.selection.select_location(mark.location)
        return mark

    def selected_primer_site(self) -> PrimerSite | None:
        location = self.selection.location
        if location is None or self.selection.feature_index is not None:
            return None
        return next((m for m in self._primer_sites if m.location == location), None)

    def add_primer_site_as_feature(self) -> None:
        """Annotate the selected primer site as a ``primer_bind`` feature, as one undo step."""
        mark = self.selected_primer_site()
        if mark is not None:
            self.add_feature(binding_feature(mark.name, mark.site))

    def primer_report(self, sequence: str) -> PrimerReport:
        """Tm, GC content, hairpin and self-dimers under the current conditions."""
        return analyze_primer(sequence, self.primer_conditions)

    def primer_pair_structures(self, first: str, second: str) -> tuple[Structure, ...]:
        return pair_structures(first, second, self.primer_conditions)

    def design_region(self) -> tuple[int, int] | None:
        """The region primers are designed for: the selection, as start and end on the top
        strand (end before start for one across the origin), or None."""
        record = self.current_record
        location = self.selection.location
        if record is None or location is None or location.length == 0:
            return None
        segments = location.on_top_strand().segments
        if record.is_circular and location.is_compound and segments[-1].end <= segments[0].start:
            return segments[0].start, segments[-1].end
        return location.start, location.end

    def design_primers(
        self, exact_ends: bool = False, settings_: DesignSettings | None = None
    ) -> CheckedDesign:
        """Primer pairs for the selected region of the current record, each checked on
        the whole record; pairs that bind only at their place come first.

        Raises:
            ValueError: if nothing is selected or primer3 cannot work with the input.
        """
        record = self.current_record
        region = self.design_region()
        if record is None or region is None:
            raise ValueError(self.tr("Select the region to amplify first."))
        return design_checked_pcr_primers(
            record.sequence,
            *region,
            circular=record.is_circular,
            exact_ends=exact_ends,
            settings=settings_,
            conditions=self.primer_conditions,
            rules=self.binding_rules,
        )

    def primer_check(self, first: str, second: str = "") -> SiteCheck | PairCheck | None:
        """Where a primer, or a pair, binds on the current record; see PrimerPlanner."""
        return self.primer_planner.check(first, second)

    def add_designed_pair(self, pair: PrimerPair, name: str) -> None:
        """Put a designed pair on the primer list as ``name-F`` and ``name-R``."""
        source = self.current_record.name if self.current_record else ""
        description = self.tr("designed for {0}, product {1} bp").format(
            source, QLocale().toString(pair.product_size)
        )
        self.add_primers(
            [
                Primer(f"{name}-F", pair.forward.sequence, description),
                Primer(f"{name}-R", pair.reverse.sequence, description),
            ]
        )

    def _primers_from_records(
        self, records: tuple[SequenceRecord, ...] | list[SequenceRecord]
    ) -> tuple[list[Primer], list[str]]:
        primers: list[Primer] = []
        skipped: list[str] = []
        for record in records:
            if len(record) > PRIMER_MAX_LENGTH or record.is_rna:
                skipped.append(record.name)
                continue
            try:
                primers.append(Primer(record.name, record.sequence, record.description))
            except ValueError:
                skipped.append(record.name)
        return primers, skipped

    def _find_primer_sites(self) -> None:
        """Find where the primers of the list bind on the current record: both strands of
        double-stranded DNA, the strand they pair with on single-stranded molecules;
        nowhere on primers and reads."""
        record = self.current_record
        primers = self.primer_library.primers()
        marks: list[PrimerSite] = []
        by_primer: list[list[PrimerSite]] = [[] for _ in primers]
        if record is not None and primers and self.record_kind().kind is RecordKind.SEQUENCE:
            found = find_all_binding_sites(
                record.sequence,
                [primer.sequence for primer in primers],
                circular=record.is_circular,
                rules=self._binding_rules,
            )
            for index, (primer, sites) in enumerate(zip(primers, found, strict=True)):
                for site in sites:
                    if record.is_single_stranded and site.strand is Strand.FORWARD:
                        continue  # it would pair with the strand that is not there
                    tm = site.annealed_tm(self.primer_conditions)
                    mark = PrimerSite(primer.name, site, tm, index)
                    marks.append(mark)
                    by_primer[index].append(mark)
        self._primer_sites = marks
        self._primer_sites_by_primer = by_primer
        self._fill_primer_table()
        self._show_primer_sites_in_views()

    def _fill_primer_table(self) -> None:
        primers = self.primer_library.primers()
        by_primer = self._primer_sites_by_primer
        if len(by_primer) != len(primers):
            by_primer = [[] for _ in primers]
        rows = []
        for index, primer in enumerate(primers):
            if self._primers_binding_only and not by_primer[index]:
                continue
            tm = None
            if not is_degenerate(primer.sequence):
                tm = melting_temperature(primer.sequence, self.primer_conditions)
            rows.append((index, primer, tm, by_primer[index]))
        self.primer_model.set_primers(rows)
        self.primers_binding = sum(1 for sites in by_primer if sites)
        self.primers_panel.set_info(QLocale().toString(len(primers)))
        self._update_legends()  # it says how many bind
        self._update_primer_actions()

    def _shown_primer_sites(self) -> list[PrimerSite]:
        """The primer sites the map and the sequence show, as the action says."""
        return list(self._primer_sites) if self.show_primers_action.isChecked() else []

    def _show_primer_sites_in_views(self) -> None:
        # While a record is being put on screen, the views still show the one before;
        # its primer sites then go to them with it (_show_record_in_views).
        if self.sequence_view.record is self.current_record:
            marks = self._shown_primer_sites()
            self.map_view.set_primer_sites(marks)
            self.sequence_view.set_primer_sites(marks)
        self._update_primer_actions()

    def _update_primer_actions(self) -> None:
        row = self._selected_primer_row()
        self.edit_primer_action.setEnabled(row is not None)
        self.delete_primer_action.setEnabled(row is not None)
        self.add_primer_site_action.setEnabled(
            self.show_primers_action.isChecked() and self.selected_primer_site() is not None
        )
        self.design_primers_action.setEnabled(self.design_region() is not None)
        for action in (self.design_batch_action, self.sequencing_primers_action):
            action.setEnabled(self.primer_planner.can_plan())
        self.primer_planner.update_actions()
        document = self.document
        self.add_open_primers_action.setEnabled(
            document is not None
            and any(
                self.record_kind(i).kind is RecordKind.PRIMER for i in range(len(document.records))
            )
        )

    def _selected_primer_row(self) -> int | None:
        rows = self.primer_view.selectionModel().selectedRows()
        return rows[0].row() if rows else None

    def _build_primer_actions(self) -> None:
        """State, actions and panel of the primer tools."""
        self.primer_library = PrimerLibrary(default_primer_list_path(), self)
        self.polymerases = PolymeraseProfiles(default_profile_path(), self)
        self._polymerase_name = polymerase_profile_name()
        self._binding_rules = binding_rules()
        self.primer_planner = PrimerPlanner(self)
        # The window lists the cloning actions in its own menu; the planner keeps them.
        self._cloning_actions = self.primer_planner.cloning_menu(self).actions()
        self._primer_sites: list[PrimerSite] = []
        self._primer_sites_by_primer: list[list[PrimerSite]] = []
        self.primers_binding = 0
        self._primers_binding_only = True

        self.show_primers_action = self._action(
            self.tr("Show &Primer Sites"),
            lambda: self.set_primer_sites_shown(self.show_primers_action.isChecked()),
        )
        self.show_primers_action.setCheckable(True)
        self.show_primers_action.setChecked(primer_sites_shown())
        self.show_primers_action.setIconText(self.tr("Sites"))
        self.show_primers_action.setToolTip(
            self.tr("Show where the primers of the list bind, in the map and the sequence")
        )
        self.primer_list_action = self._action(self.tr("Primer Li&st..."), self._manage_primers)
        self.primer_list_action.setToolTip(
            self.tr("The whole primer list: add, change, import and export")
        )
        self.new_primer_action = self._action(self.tr("&New Primer..."), self.new_primer)
        self.new_primer_action.setToolTip(self.tr("Add a primer to the primer list"))
        self.edit_primer_action = self._action(self.tr("&Edit Primer..."), self._edit_primer)
        self.edit_primer_action.setToolTip(self.tr("Edit the selected primer"))
        self.delete_primer_action = self._action(self.tr("&Delete Primer"), self._delete_primer)
        self.delete_primer_action.setToolTip(self.tr("Remove the selected primer from the list"))
        self.import_primers_action = self._action(
            self.tr("&Import Primers..."), self._choose_and_import_primers
        )
        self.import_primers_action.setToolTip(
            self.tr("Add the primers of a FASTA or other sequence file to the list")
        )
        self.add_open_primers_action = self._action(
            self.tr("Add Open Primers to &List"), self._add_open_primers
        )
        self.primer_properties_action = self._action(
            self.tr("Primer P&roperties..."), self._show_primer_properties
        )
        self.primer_properties_action.setToolTip(
            self.tr("Tm, hairpins and dimers of a primer or a pair")
        )
        self.design_primers_action = self._action(
            self.tr("&Design PCR Primers..."), self._design_primers
        )
        self.design_primers_action.setToolTip(
            self.tr("Design a primer pair for the selected region with primer3")
        )
        self.design_batch_action = self._action(
            self.tr("Design Primers for Se&veral Regions..."),
            self.primer_planner.show_batch_dialog,
        )
        self.design_batch_action.setToolTip(
            self.tr("Design a checked primer pair for each of several features or the selection")
        )
        self.sequencing_primers_action = self._action(
            self.tr("Design Se&quencing Primers..."), self.primer_planner.show_sequencing_dialog
        )
        self.sequencing_primers_action.setToolTip(
            self.tr("Place sequencing primers so that reads cover the selection or the sequence")
        )
        self.polymerase_profiles_action = self._action(
            self.tr("Polymerase &Profiles..."), self._manage_polymerase_profiles
        )
        self.polymerase_profiles_action.setToolTip(
            self.tr("Buffers and annealing rules of the polymerases; add your own")
        )
        self.add_primer_site_action = self._action(
            self.tr("Add Primer Site as &Feature"), self.add_primer_site_as_feature
        )
        self.add_primer_site_action.setToolTip(
            self.tr("Annotate the selected primer site as a primer_bind feature")
        )
        for action, name in (
            (self.primer_list_action, "primer"),
            (self.new_primer_action, "add"),
            (self.edit_primer_action, "edit"),
            (self.delete_primer_action, "delete"),
            (self.import_primers_action, "open"),
            (self.primer_properties_action, "settings"),
        ):
            action.setIcon(icon(name))

        self.primer_model = PrimerTableModel(self)
        self.primer_view = QTableView()
        self.primer_view.setModel(self.primer_model)
        style_table(self.primer_view, characters=MAX_CHARACTERS_WIDE)
        self.primer_view.clicked.connect(lambda index: self.select_primer_site(index.row()))
        self.primer_view.doubleClicked.connect(lambda _index: self._show_primer_properties())
        self.primer_view.selectionModel().selectionChanged.connect(self._update_primer_actions)
        self.primer_view.addActions(
            [self.edit_primer_action, self.delete_primer_action, self.primer_properties_action]
        )
        self.primer_view.setContextMenuPolicy(Qt.ContextMenuPolicy.ActionsContextMenu)
        self.primer_filter_combo = QComboBox()
        self.primer_filter_combo.addItem(self.tr("Binding"), True)
        self.primer_filter_combo.addItem(self.tr("All primers"), False)
        self.primer_filter_combo.setToolTip(self.tr("Which primers of the list to show"))
        self.primer_filter_combo.activated.connect(
            lambda row: self.set_primer_filter(self.primer_filter_combo.itemData(row))
        )
        self.primers_panel = Panel(self.tr("Primers"), self.primer_view)
        EmptyHint(
            self.primer_view,
            self.tr("No primer to show. Primers come from the primer list, or design new ones."),
            (self.new_primer_action, self.design_primers_action),
        )
        self.primers_panel.add_tool(self.primer_filter_combo)
        self.primers_panel.add_tool_separator()
        self.primers_panel.add_tool(tool_button(self.show_primers_action, text=True))
        self.primers_panel.add_tool(tool_button(self.new_primer_action))
        self.primers_panel.add_tool(tool_button(self.primer_properties_action))
        self.primer_library.changed.connect(self._find_primer_sites)
        # A profile may have been edited or deleted: Tm values follow.
        self.polymerases.changed.connect(self._find_primer_sites)
        self.selection.changed.connect(self._update_primer_actions)

    def _primer_menu_items(self) -> list[tuple[str, QAction | None]]:
        primers = [
            self.show_primers_action,
            None,
            self.primer_list_action,
            self.new_primer_action,
            self.edit_primer_action,
            self.delete_primer_action,
            self.import_primers_action,
            self.add_open_primers_action,
            None,
            self.primer_properties_action,
            self.design_primers_action,
            self.design_batch_action,
            self.sequencing_primers_action,
            self.polymerase_profiles_action,
            None,
            self.add_primer_site_action,
        ]
        return [("primers", a) for a in primers] + [("cloning", a) for a in self._cloning_actions]

    def new_primer(self) -> None:
        """Ask for a primer and put it at the end of the primer list."""
        dialog = PrimerDialog(self.tr("New Primer"), None, self)
        dialog.sequence_edit.setPlainText(self.selected_sequence())
        if dialog.exec() == QDialog.DialogCode.Accepted:
            primer = dialog.primer()
            self._try_primer_change(lambda: self.add_primers([primer]))
        dialog.deleteLater()

    def edit_primer(self, index: int) -> None:
        """Ask for the primer at this place of the list and save what was changed. A
        place the list no longer has is ignored."""
        primers = self.primer_list()
        if not 0 <= index < len(primers):
            return
        dialog = PrimerDialog(self.tr("Edit Primer"), primers[index], self)
        if dialog.exec() == QDialog.DialogCode.Accepted:
            primer = dialog.primer()
            self._try_primer_change(lambda: self.replace_primer(index, primer))
        dialog.deleteLater()

    def delete_primer(self, index: int) -> None:
        """Remove the primer at this place of the list, after asking. A place the list no
        longer has is ignored."""
        primers = self.primer_list()
        if not 0 <= index < len(primers):
            return
        answer = QMessageBox.question(
            self,
            self.tr("Delete Primer"),
            self.tr("Remove {0} from the primer list?").format(primers[index].name),
        )
        if answer == QMessageBox.StandardButton.Yes:
            self._try_primer_change(lambda: self.remove_primers([index]))

    def _edit_primer(self) -> None:
        row = self._selected_primer_row()
        if row is not None:
            self.edit_primer(self.primer_model.primer_index(row))

    def _delete_primer(self) -> None:
        row = self._selected_primer_row()
        if row is not None:
            self.delete_primer(self.primer_model.primer_index(row))

    def _manage_primers(self) -> None:
        self.primer_library.reload()
        self.show_manage("primers")
        problems = self.primer_library.problems()
        if problems:
            self._show_messages(tuple(problems))

    def _choose_and_import_primers(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self, self.tr("Import Primers"), str(self._last_directory)
        )
        if path:
            self._try_primer_change(lambda: self.import_primers(Path(path)))

    def _add_open_primers(self) -> None:
        self._try_primer_change(self.add_open_primers_to_list)

    def _try_primer_change(self, change: Callable[[], object]) -> None:
        try:
            change()
        except SequenceFileError as exc:
            QMessageBox.critical(self, self.tr("Primer List"), str(exc))

    def _show_primer_properties(self) -> None:
        row = self._selected_primer_row()
        sequence = self.primer_model.primer(row).sequence if row is not None else ""
        selected = self.selected_sequence()
        if not sequence and len(selected) <= LONGEST_PRIMER:  # a longer selection is no primer
            sequence = selected
        dialog = PrimerPropertiesDialog(
            sequence,
            self.polymerase_profile,
            self.primer_report,
            self.primer_pair_structures,
            self,
            annealing=self.annealing_suggestion,
            check=self.primer_check,
        )
        dialog.exec()
        dialog.deleteLater()

    def _manage_polymerase_profiles(self) -> None:
        self.show_manage("profiles").select(self.polymerase_profile.name)

    def _design_primers(self) -> None:
        region = self.design_region()
        if region is None:
            return
        start, end = region
        dialog = DesignDialog(
            f"{start + 1}..{end}",
            self.design_primers,
            lambda pair, name: self._try_primer_change(lambda: self.add_designed_pair(pair, name)),
            self,
            annealing=self.pair_annealing,
            conditions=self.primer_conditions,
            profile=self.polymerase_profile,
        )
        dialog.run()
        dialog.exec()
        dialog.deleteLater()
