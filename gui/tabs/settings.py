"""The settings tab: the settings dialog as a page, applied with its Save button.

Settings apply on Save, not at each click: methylation and the ORF search recompute every
open file and the gel, and the primer page's values only make sense together. Until then
the tab holds unsaved input, so closing it asks. Save applies only what was changed in
the tab, so a setting changed elsewhere meanwhile (methylation in the enzyme table) is not
set back. While nothing is changed, the page is built anew when settings, ladders or
profiles change elsewhere; while something is, the title carries a "*". It works on no
file and is open at most once.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6.QtCore import QCoreApplication
from PySide6.QtWidgets import QCheckBox, QComboBox, QMessageBox, QSpinBox

from gui.appinfo import APP_NAME
from gui.manage_frame import embed
from gui.primer_dialogs import PrimerSettingsPage
from gui.settings import language, save_update_settings, set_language, update_settings
from gui.settings_dialog import SettingsDialog
from gui.tabs.base import TaskTab

if TYPE_CHECKING:
    from gui.main_window import MainWindow
    from gui.open_files import OpenFile


def title() -> str:
    return QCoreApplication.translate("SettingsTab", "Settings")


class SettingsTab(TaskTab):
    def __init__(self, window: MainWindow, source: OpenFile | None) -> None:
        super().__init__(window, source, title)
        self.dialog: SettingsDialog | None = None
        self._build()
        window.ladders.changed.connect(self._lists_changed)
        window.polymerases.changed.connect(self._lists_changed)

    def _build(self) -> None:
        """The page from the current settings, at the category shown before."""
        w = self.main_window
        row = self.dialog.categories.currentRow() if self.dialog else 0
        dialog = SettingsDialog(
            w.ladder_defaults(),
            w.ladders.all(),
            self,
            orf_settings=w.orf_settings,
            methylation=w.methylation,
            language=language(),
            updates=update_settings(),
        )
        self.primer_page = PrimerSettingsPage(
            w.polymerases.all(), w.polymerase_profile.name, w.binding_rules
        )
        dialog.add_page(self.tr("Primers"), self.primer_page, check=self.primer_page.rules)
        dialog.categories.setCurrentRow(row)
        dialog.accepted.connect(self._apply)
        if self.dialog is not None:
            self.content_layout.replaceWidget(self.dialog, dialog)
            self.dialog.deleteLater()
        else:
            self.content_layout.addWidget(dialog)
        self.dialog = embed(dialog)
        dialog.show()
        self._loaded = self._values()
        for box in dialog.findChildren(QComboBox):
            box.currentIndexChanged.connect(self._edited)
        for box in dialog.findChildren(QSpinBox):
            box.valueChanged.connect(self._edited)
        for box in dialog.findChildren(QCheckBox):
            box.toggled.connect(self._edited)
        self.title_changed.emit()

    def _edited(self, *_) -> None:
        self.title_changed.emit()

    def title(self) -> str:
        """With a ``*`` while the page holds input that is not saved."""
        return super().title() + ("" if self.may_close() else "*")

    def _values(self) -> tuple:
        """What the page shows; the binding rules as ``None`` while they contradict."""
        dialog, page = self.dialog, self.primer_page
        try:
            rules = page.rules()
        except ValueError:
            rules = None
        return (
            page.profile_name(),
            rules,
            dialog.ladder_defaults(),
            dialog.methylation(),
            dialog.orf_settings(),
            dialog.language(),
            dialog.updates(),
        )

    def _apply(self) -> None:
        """Set what was changed in the tab; the dialog has checked the pages."""
        w = self.main_window
        values = self._values()
        profile, rules, ladders, methylation, orfs, chosen_language, updates = values
        old = self._loaded
        self._loaded = values
        if profile != old[0]:
            w.set_polymerase_profile(profile)
        if rules != old[1]:
            w.set_binding_rules(rules)
        if ladders != old[2]:
            w.set_ladder_defaults(ladders)
        if methylation != old[3]:
            w.set_methylation(methylation)
        if orfs != old[4]:
            w.set_orf_settings(orfs)
        if chosen_language != old[5]:
            set_language(chosen_language)
        if updates != old[6]:
            save_update_settings(*updates)
        self.dialog.set_message(self.tr("Saved."))
        self.title_changed.emit()

    def may_close(self) -> bool:
        return self._values() == self._loaded

    def ask_to_close(self) -> bool:
        if self.may_close():
            return True
        self.main_window.show_task(self)
        buttons = QMessageBox.StandardButton
        answer = QMessageBox.question(
            self,
            APP_NAME,
            self.tr("Some settings were changed but not saved. Save them?"),
            buttons.Save | buttons.Discard | buttons.Cancel,
            buttons.Save,
        )
        if answer == buttons.Save:
            if not self.dialog.check_pages():
                return False
            self._apply()
        return answer != buttons.Cancel

    def refresh(self) -> None:
        """Methylation or ORF settings changed; after Save the page shows them already."""
        if self.may_close() and self._window_values() != self._loaded:
            self._build()

    def _lists_changed(self) -> None:
        """Ladders or profiles were added, changed or deleted."""
        if self.may_close():
            self._build()

    def _window_values(self) -> tuple:
        """The settings in force, in the order of :meth:`_values`."""
        w = self.main_window
        return (
            w.polymerase_profile.name,
            w.binding_rules,
            w.ladder_defaults(),
            w.methylation,
            w.orf_settings,
            language(),
            update_settings(),
        )
