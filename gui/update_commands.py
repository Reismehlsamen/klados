"""Updates: the check at start, what is new after an update, "Help > Check for Updates"
and the setup run when Klados closes (``gui/updates.py``).

A part of the main window (``MainWindow`` inherits it); its methods use the window's
state as ``self``.
"""

from __future__ import annotations

from datetime import date
from pathlib import Path

from PySide6.QtCore import QLocale, QUrl
from PySide6.QtGui import QAction, QDesktopServices
from PySide6.QtWidgets import QLabel, QMessageBox

from core import __version__
from gui.appinfo import APP_NAME
from gui.dialog_frame import StepDialog, page
from gui.i18n import resolve_language
from gui.settings import (
    language,
    last_started_version,
    last_update_check,
    save_last_started_version,
    save_last_update_check,
    update_settings,
)
from gui.updates import Update, Updater, is_packaged, run_setup

WHATS_NEW = {"en": "https://klados.eu/releases", "de": "https://klados.eu/versionen"}


class UpdateCommands:
    """Looking for a newer Klados and installing it."""

    def _build_update_actions(self) -> None:
        self.updater = Updater(self)
        self.updater.ready.connect(self._update_ready)
        self.updater.available.connect(self._update_available)
        self.updater.downloading.connect(self._update_downloading)
        self.updater.current.connect(self._update_current)
        self.updater.failed.connect(self._update_failed)
        # The user asked: then even "no update" and failures are worth a word.
        self._update_asked = False
        # The setup to run when the window closes, and whether Klados starts again after it.
        self._pending_setup: tuple[Path, bool] | None = None
        self.check_updates_action = self._action(
            self.tr("Check for &Updates..."), self.check_for_updates
        )

    def _update_menu_items(self) -> list[tuple[str, QAction | None]]:
        return [("help", self.check_updates_action), ("help", None)]

    def offer_whats_new_at_start(self) -> None:
        """Once, at the first start after an update; not when run from source."""
        if not is_packaged():
            return
        previous = last_started_version()
        save_last_started_version(__version__)
        # Versions before this one saved no version, but the day of their last check.
        updated = previous != __version__ if previous else bool(last_update_check())
        if not updated:
            return
        dialog = StepDialog(
            self.tr("{0} Was Updated to Version {1}").format(APP_NAME, __version__), self
        )
        body, _layout = page(QLabel(self.tr("Would you like to see what is new?")))
        dialog.add_step("", body, next_text=self.tr("See What's New"))
        dialog.cancel_button.setText(self.tr("Close"))
        if dialog.exec():
            QDesktopServices.openUrl(
                QUrl(WHATS_NEW[resolve_language(language(), QLocale.system())])
            )

    def check_for_updates_at_start(self) -> None:
        """At most once a day, if the settings allow it; not when run from source."""
        today = date.today().isoformat()
        if is_packaged() and update_settings()[0] and last_update_check() != today:
            save_last_update_check(today)
            self.updater.check()

    def check_for_updates(self) -> None:
        self._update_asked = True
        self.statusBar().showMessage(self.tr("Checking for updates..."))
        self.updater.check()

    def _answer_asked(self) -> bool:
        """Whether the user asked for this check; the next one starts unasked."""
        asked, self._update_asked = self._update_asked, False
        self.statusBar().clearMessage()
        return asked

    def _update_current(self) -> None:
        if self._answer_asked():
            QMessageBox.information(
                self,
                APP_NAME,
                self.tr("{0} {1} is the latest version.").format(APP_NAME, __version__),
            )

    def _update_failed(self, why: str) -> None:
        if self._answer_asked():
            QMessageBox.warning(
                self, APP_NAME, self.tr("Could not check for updates: {0}").format(why)
            )

    def _update_downloading(self, update: Update) -> None:
        if self._update_asked:
            self.statusBar().showMessage(
                self.tr("Downloading {0} {1}...").format(APP_NAME, update.version)
            )

    def _update_available(self, update: Update) -> None:
        """On a Mac or run from source: only say where the new version is."""
        self._answer_asked()
        buttons = QMessageBox.StandardButton
        answer = QMessageBox.question(
            self,
            APP_NAME,
            self.tr("{0} {1} is available. Open its page?").format(APP_NAME, update.version),
            buttons.Open | buttons.Close,
            buttons.Open,
        )
        if answer == buttons.Open:
            QDesktopServices.openUrl(QUrl(update.page))

    def _update_ready(self, update: Update, path: Path) -> None:
        if not self._answer_asked() and update_settings()[1] == "on_exit":
            self._pending_setup = (path, False)
            self.statusBar().showMessage(
                self.tr("{0} {1} will be installed when you close {0}.").format(
                    APP_NAME, update.version
                )
            )
            return
        box = QMessageBox(
            QMessageBox.Icon.Question,
            APP_NAME,
            self.tr("{0} {1} is ready to install.").format(APP_NAME, update.version),
            parent=self,
        )
        box.setInformativeText(
            self.tr("Install Now closes {0} and starts it again afterwards.").format(APP_NAME)
        )
        now = box.addButton(self.tr("Install Now"), QMessageBox.ButtonRole.AcceptRole)
        on_exit = box.addButton(
            self.tr("When {0} Closes").format(APP_NAME), QMessageBox.ButtonRole.AcceptRole
        )
        later = box.addButton(self.tr("Later"), QMessageBox.ButtonRole.RejectRole)
        box.setDefaultButton(later)  # the box comes unasked: a stray Enter must not close Klados
        box.exec()
        if box.clickedButton() is now:
            self._pending_setup = (path, True)
            if not self.close():  # a file was not to be closed: the user goes on working
                self._pending_setup = None
        elif box.clickedButton() is on_exit:
            self._pending_setup = (path, False)

    def _run_pending_setup(self) -> None:
        """Called once the window may close."""
        if self._pending_setup is None:
            return
        (path, start_again), self._pending_setup = self._pending_setup, None
        if not run_setup(path, start_again=start_again):
            QMessageBox.warning(
                self,
                APP_NAME,
                self.tr("The setup could not be started. You can run it yourself:\n{0}").format(
                    str(path)
                ),
            )
