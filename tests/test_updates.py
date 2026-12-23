"""Updates: which release counts as newer, its setup, the settings and the check at start."""

import hashlib

import pytest

from core import __version__
from gui import update_commands, updates
from gui.dialog_frame import StepDialog
from gui.settings import save_update_settings, set_language, settings, update_settings
from gui.updates import Update, matches, remove_old_setups, update_from_release, version_numbers

SETUP = b"setup"
DIGEST = hashlib.sha256(SETUP).hexdigest()


def release(tag: str, *assets: dict) -> dict:
    return {"tag_name": tag, "html_url": f"https://example.org/{tag}", "assets": list(assets)}


@pytest.fixture(autouse=True)
def windows(monkeypatch):
    monkeypatch.setattr(updates, "ASSET_SUFFIX", "-setup.exe")


def setup_asset(digest: str | None = f"sha256:{DIGEST}") -> dict:
    return {
        "name": "Klados-0.3.0-setup.exe",
        "browser_download_url": "https://x/s.exe",
        "digest": digest,
    }


def test_versions_compare_as_numbers():
    assert version_numbers("v0.10.0") > version_numbers("0.9.1")
    with pytest.raises(ValueError):
        version_numbers("v1.0-beta")


def test_a_newer_release_gives_its_setup_and_digest():
    update = update_from_release(release("v0.3.0", {"name": "notes.txt"}, setup_asset()), "0.2.0")
    assert update == Update("0.3.0", "https://x/s.exe", DIGEST, "https://example.org/v0.3.0")


@pytest.mark.parametrize(
    "answer",
    [
        release("v0.2.0", setup_asset()),
        release("v0.1.9", setup_asset()),
        release("v0.3.0", setup_asset(None)),
    ],
)
def test_no_update_without_a_newer_setup_that_has_a_digest(answer):
    assert update_from_release(answer, "0.2.0") is None


def test_a_mac_takes_the_disk_image_only(monkeypatch):
    monkeypatch.setattr(updates, "ASSET_SUFFIX", "-macos-arm64.dmg")
    image = setup_asset() | {"name": "Klados-0.3.0-macos-arm64.dmg"}
    assert update_from_release(release("v0.3.0", setup_asset(), image), "0.2.0") is not None
    assert update_from_release(release("v0.3.0", setup_asset()), "0.2.0") is None


@pytest.mark.parametrize("answer", [{"message": "Not Found"}, [], {"tag_name": 3}])
def test_an_answer_that_is_no_release_is_an_error(answer):
    with pytest.raises(ValueError):
        update_from_release(answer, "0.2.0")


def test_the_setup_must_match_its_digest():
    assert matches(SETUP, DIGEST.upper())
    assert not matches(SETUP + b"!", DIGEST)


def test_update_settings_default_to_checking_and_asking():
    assert update_settings() == (True, "ask")
    save_update_settings(False, "on_exit")
    assert update_settings() == (False, "on_exit")
    settings().setValue("updates/install", "now")
    assert update_settings() == (False, "ask")


def test_the_check_at_start_runs_once_a_day(window, monkeypatch):
    checks = []
    monkeypatch.setattr(update_commands, "is_packaged", lambda: True)
    monkeypatch.setattr(window.updater, "check", lambda: checks.append(1))
    window.check_for_updates_at_start()
    window.check_for_updates_at_start()
    assert checks == [1]
    save_update_settings(False, "ask")
    settings().setValue("updates/last_check", "")
    window.check_for_updates_at_start()
    assert checks == [1]


@pytest.mark.parametrize(
    ("language", "page"),
    [("en", "https://klados.eu/releases"), ("de", "https://klados.eu/versionen")],
)
@pytest.mark.parametrize(
    ("last_version", "last_check", "offered"),
    [
        ("", "", False),  # a fresh installation
        ("", "2026-12-01", True),  # updated from a version that saved none
        ("0.0.1", "", True),
        (__version__, "2026-12-01", False),
    ],
)
def test_whats_new_is_offered_once_after_an_update(
    window, monkeypatch, last_version, last_check, offered, language, page
):
    boxes, pages = [], []

    def show_news(dialog):
        boxes.append(dialog)
        dialog.next_button.click()
        return dialog.result()

    monkeypatch.setattr(update_commands, "is_packaged", lambda: True)
    monkeypatch.setattr(StepDialog, "exec", show_news)
    monkeypatch.setattr(
        update_commands.QDesktopServices, "openUrl", lambda url: pages.append(url.toString())
    )
    set_language(language)
    settings().setValue("updates/last_version", last_version)
    settings().setValue("updates/last_check", last_check)
    window.offer_whats_new_at_start()
    window.offer_whats_new_at_start()
    assert len(boxes) == offered
    assert pages == [page] * offered


def test_help_menu_offers_the_check(window):
    assert window.check_updates_action in window.menuBar().actions()[-1].menu().actions()


def test_old_setups_are_removed_and_nothing_else(tmp_path, monkeypatch):
    monkeypatch.setattr(updates.tempfile, "gettempdir", lambda: str(tmp_path))
    for name in ("Klados-0.2.0-setup.exe", "Klados-0.3.0-setup.exe", "Other-1.0-setup.exe"):
        (tmp_path / name).write_bytes(SETUP)
    remove_old_setups()
    assert [path.name for path in tmp_path.iterdir()] == ["Other-1.0-setup.exe"]


def test_the_setup_runs_only_once_the_window_closes(window, monkeypatch, tmp_path):
    runs = []
    monkeypatch.setattr(
        update_commands, "run_setup", lambda path, start_again: runs.append(path) or True
    )
    window._pending_setup = (tmp_path / "setup.exe", False)
    window.may_discard_all_changes = lambda: False  # a file stays open: no setup
    assert not window.close()
    assert runs == []
    window.may_discard_all_changes = lambda: True
    assert window.close()
    assert runs == [tmp_path / "setup.exe"]
    assert window._pending_setup is None  # once, even if the window closes again
