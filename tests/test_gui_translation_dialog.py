"""What the translation dialog does with the protein besides showing and copying it."""

from __future__ import annotations

import pytest
from PySide6.QtCore import QLocale, QObject, Qt, Signal
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import QWidget

from core.analysis.translation import FeatureTranslation
from core.io.alphafold_db import AlphaFoldEntry, protein_checksum
from gui.translation_dialog import TranslationDialog


@pytest.fixture
def holder(qapp):
    """A parent for dialogs: without one they crash Qt at exit on macOS."""
    widget = QWidget()
    yield widget


def _translation(protein: str) -> FeatureTranslation:
    return FeatureTranslation(protein=protein, table=1, codon_start=1)


def test_save_button_says_where_it_saved(holder, tmp_path):
    dialog = TranslationDialog(
        "GFP", _translation("MKL*"), holder, save=lambda: tmp_path / "gfp.fasta"
    )
    dialog.save_button.click()
    assert dialog.message.text() == "Saved as gfp.fasta."


def test_save_warns_about_an_inner_stop(holder, tmp_path):
    dialog = TranslationDialog(
        "x", _translation("MK*L*"), holder, save=lambda: tmp_path / "x.fasta"
    )
    dialog.save_button.click()
    assert dialog.message.text().startswith("Saved as x.fasta.")
    assert "stop inside" in dialog.message.text()


@pytest.mark.parametrize("protein", ["", "*"])
def test_nothing_to_save_without_a_protein(holder, protein):
    dialog = TranslationDialog("x", _translation(protein), holder, save=lambda: None)
    assert not dialog.save_button.isEnabled()


def test_cancelled_save_says_nothing(holder):
    dialog = TranslationDialog("x", _translation("MKL*"), holder, save=lambda: None)
    dialog.save_button.click()
    assert dialog.message.text() == ""


HIT = (
    AlphaFoldEntry(
        "AF-P42212-F1",
        "Green fluorescent protein",
        "https://alphafold.ebi.ac.uk/entry/AF-P42212-F1",
        96.62,
    ),
    AlphaFoldEntry(
        "AF-Q71RY9-F1",
        "Green fluorescence protein",
        "https://alphafold.ebi.ac.uk/entry/AF-Q71RY9-F1",
        96.56,
    ),
)


class FakeLookup(QObject):
    """Stands in for the network: remembers what was asked, answers when the test says so."""

    found = Signal(object)
    failed = Signal(str)

    def __init__(self):
        super().__init__()
        self.started = []
        self.aborted = False

    def start(self, checksum):
        self.started.append(checksum)

    def abort(self):
        self.aborted = True


@pytest.fixture
def lookup():
    return FakeLookup()


@pytest.fixture
def dialog(holder, lookup):
    return TranslationDialog("x", _translation("MKL*"), holder, save=lambda: None, lookup=lookup)


def test_search_sends_the_checksum_and_opens_the_hit(dialog, lookup, monkeypatch):
    assert lookup.started == []
    dialog.search_button.click()
    assert lookup.started == [protein_checksum("MKL")]
    assert not dialog.search_button.isEnabled()
    assert "checksum" in dialog.search_button.toolTip()
    lookup.found.emit(HIT)
    # Opening the page in the browser tells EMBL-EBI more than a checksum.
    assert "checksum" not in dialog.search_button.toolTip()
    text = dialog.message.text()
    assert "AF-P42212-F1" in text and "Green fluorescent protein" in text
    assert QLocale().toString(96.62, "f", 1) in text and "+1" in text
    assert dialog.search_button.isEnabled()
    assert dialog.search_button.text() == "Open in AlphaFold DB"
    opened = []
    monkeypatch.setattr(QDesktopServices, "openUrl", lambda url: opened.append(url.toString()))
    dialog.search_button.click()
    assert opened == [HIT[0].page_url]
    assert len(lookup.started) == 1


def test_hit_without_name_and_confidence_shows_what_there_is(dialog, lookup):
    dialog.search_button.click()
    lookup.found.emit((AlphaFoldEntry("AF-X-F1", "", "https://alphafold.ebi.ac.uk/", None),))
    assert dialog.message.text() == "AF-X-F1"


def test_names_from_the_network_are_shown_as_they_are(dialog):
    assert dialog.message.textFormat() is Qt.TextFormat.PlainText


def test_no_hit_explains_and_stops_searching(dialog, lookup):
    dialog.search_button.click()
    lookup.found.emit(())
    assert dialog.message.text() == "No prediction for exactly this protein."
    assert not dialog.search_button.isEnabled()
    assert "mutations" in dialog.help_button.help_text()


def test_failure_warns_and_search_can_run_again(dialog, lookup):
    dialog.search_button.click()
    lookup.failed.emit("Host not found")
    assert dialog.message.text() == "Search in AlphaFold DB failed: Host not found"
    assert dialog.search_button.isEnabled()
    dialog.search_button.click()
    assert len(lookup.started) == 2


@pytest.mark.parametrize("protein", ["MK*LV*", "", "*"])
def test_no_search_for_a_protein_that_is_none(holder, lookup, protein):
    dialog = TranslationDialog("x", _translation(protein), holder, save=lambda: None, lookup=lookup)
    assert not dialog.search_button.isEnabled()
    assert ("stop inside" in dialog.search_button.toolTip()) == (protein == "MK*LV*")


def test_closing_aborts_the_search(dialog, lookup):
    dialog.search_button.click()
    dialog.reject()
    assert lookup.aborted


@pytest.mark.parametrize("entries", [(), HIT])
def test_the_footer_has_room_for_the_answer(dialog, lookup, qapp, entries):
    dialog.show()
    dialog.search_button.click()
    lookup.found.emit(entries)
    qapp.processEvents()
    message = dialog.message
    assert message.heightForWidth(message.width()) <= message.height()
