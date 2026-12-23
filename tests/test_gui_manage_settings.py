"""The management and settings tabs: each open at most once, the pages they used to be as
dialogs, and settings that are not lost on closing."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QMessageBox

from core.analysis import Ladder
from gui.main_window import MainWindow
from gui.tabs.manage import ManageTab
from gui.tabs.settings import SettingsTab


def _tabs(window: MainWindow, kind: type) -> list:
    return [tab for tab in window.task_tabs if isinstance(tab, kind)]


def _tab_text(window: MainWindow, tab) -> str:
    return window.file_tabs.tabText(window.file_tabs.tab_of(tab))


def _answer(monkeypatch, answer: QMessageBox.StandardButton) -> list[str]:
    asked: list[str] = []

    def question(*args, **kwargs):
        asked.append(args[2])
        return answer

    monkeypatch.setattr(QMessageBox, "question", question)
    return asked


def test_manage_commands_open_one_tab_at_their_category(window: MainWindow) -> None:
    window.enzyme_sets_action.trigger()
    (tab,) = _tabs(window, ManageTab)
    assert window._shown_task is tab
    assert tab.title() == "Manage"
    assert tab.stack.currentWidget() is tab.pages["enzyme_sets"]

    window.show_start_page()
    window.ladders_action.trigger()
    window.manage_libraries_action.trigger()
    window.polymerase_profiles_action.trigger()
    assert _tabs(window, ManageTab) == [tab]
    assert window._shown_task is tab
    profiles = tab.pages["profiles"]
    assert tab.stack.currentWidget() is profiles
    assert profiles.current_name() == window.polymerase_profile.name


def test_manage_pages_stay_in_the_tab(window: MainWindow) -> None:
    window.ladders_action.trigger()
    (tab,) = _tabs(window, ManageTab)
    page = tab.pages["ladders"]
    assert not page.isWindow()
    assert page.isVisible()
    assert not page.cancel_button.isVisible()
    QTest.keyClick(page.list, Qt.Key.Key_Escape)
    assert page.isVisible()
    # One list of categories, on the sheet of the page in front.
    assert page.isAncestorOf(tab.categories)
    profiles = tab.show_category("profiles")
    assert profiles.isAncestorOf(tab.categories)
    assert tab.categories.isVisible()
    # Every change is saved at once: nothing to ask about.
    assert tab.may_close()
    assert window.close_task(tab)
    assert _tabs(window, ManageTab) == []


def test_choosing_a_category_keeps_the_focus(window: MainWindow, qapp) -> None:
    window.activateWindow()
    window.enzyme_sets_action.trigger()
    (tab,) = _tabs(window, ManageTab)
    categories = tab.categories
    categories.setFocus()
    for _ in range(2):
        QTest.keyClick(categories, Qt.Key.Key_Down)
        qapp.processEvents()
    assert categories.currentRow() == 2
    assert qapp.focusWidget() is categories
    QTest.mouseClick(
        categories.viewport(),
        Qt.MouseButton.LeftButton,
        pos=categories.visualRect(categories.model().index(3, 0)).center(),
    )
    qapp.processEvents()
    assert tab.stack.currentWidget() is tab.pages["primers"]  # the fourth category
    assert qapp.focusWidget() is categories


def test_settings_open_once_and_save_in_the_tab(window: MainWindow) -> None:
    window.settings_action.trigger()
    window.show_start_page()
    window.settings_action.trigger()
    (tab,) = _tabs(window, SettingsTab)
    assert window._shown_task is tab
    assert tab.may_close()

    dialog = tab.dialog
    assert _tab_text(window, tab) == "Settings"
    dialog.methylation_combo.setCurrentIndex(dialog.methylation_combo.findData(""))
    assert not tab.may_close()
    assert _tab_text(window, tab) == "Settings*"
    assert window.methylation == frozenset({"Dam", "Dcm"})
    dialog.next_button.click()
    assert window.methylation == frozenset()
    assert tab.may_close()
    assert _tab_text(window, tab) == "Settings"
    # Saving does not build the page anew (the focus stays where it was).
    assert tab.dialog is dialog
    assert dialog.isVisible()


def test_closing_settings_asks_about_unsaved_input(window: MainWindow, monkeypatch) -> None:
    tab = window.show_settings()
    dialog = tab.dialog
    dialog.orf_length_box.setValue(dialog.orf_length_box.value() + 25)
    wanted = dialog.orf_settings()

    asked = _answer(monkeypatch, QMessageBox.StandardButton.Cancel)
    assert not window.close_task(tab)
    assert len(asked) == 1
    assert tab in window.task_tabs

    _answer(monkeypatch, QMessageBox.StandardButton.Save)
    assert window.close_task(tab)
    assert window.orf_settings == wanted

    tab = window.show_settings()
    tab.dialog.orf_length_box.setValue(tab.dialog.orf_length_box.value() + 25)
    _answer(monkeypatch, QMessageBox.StandardButton.Discard)
    assert window.close_task(tab)
    assert window.orf_settings == wanted


def test_settings_save_only_what_was_changed_in_the_tab(window: MainWindow) -> None:
    tab = window.show_settings()
    # Changed elsewhere while the tab holds nothing: the page follows.
    window.set_methylation(frozenset({"Dam"}))
    assert tab.dialog.methylation() == frozenset({"Dam"})
    # Changed elsewhere while the tab holds input: saving does not set it back.
    tab.dialog.orf_open_ends_box.toggle()
    window.set_methylation(frozenset({"Dcm"}))
    tab.dialog.next_button.click()
    assert window.methylation == frozenset({"Dcm"})
    assert window.orf_settings.include_open_ends == tab.dialog.orf_settings().include_open_ends


def test_settings_check_the_primer_page_before_saving(window: MainWindow) -> None:
    tab = window.show_settings()
    page = tab.primer_page
    page.three_prime_box.setValue(page.annealed_box.value() + 5)
    rules = window.binding_rules
    tab.dialog.next_button.click()
    assert window.binding_rules == rules
    assert tab.dialog.category_pages.currentWidget() is page
    assert not tab.may_close()


def test_clean_settings_follow_new_ladders_and_profiles(window: MainWindow, tmp_path: Path) -> None:
    window.ladders.set_path(tmp_path / "Ladders.json")
    window.polymerases.set_path(tmp_path / "Polymerase Profiles.json")
    tab = window.show_settings()
    window.ladders.save_ladder(Ladder("Our ladder", (150, 100, 50)))
    assert tab.dialog.small_combo.findData("Our ladder") >= 0
    q5 = window.polymerases.get("Q5 High-Fidelity")
    window.polymerases.save_profile(replace(q5, name="Q5 in our cycler"))
    assert tab.primer_page.profile_combo.findData("Q5 in our cycler") >= 0
