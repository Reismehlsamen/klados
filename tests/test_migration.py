"""Taking over the folders of the former name (Virga) on the first start."""

from __future__ import annotations

from pathlib import Path

import pytest

from gui import migration
from gui.migration import MARKER, Migration, failure_text, migrate


def _old_data(root: Path) -> tuple[Path, Path]:
    """A data folder of the old name that also holds its INI file, as on Windows."""
    folder = root / "Virga"
    (folder / "Feature Libraries").mkdir(parents=True)
    (folder / "Feature Libraries" / "mine.json").write_text("library", encoding="utf-8")
    (folder / "Enzyme Sets.json").write_text("sets", encoding="utf-8")
    ini = folder / "Virga.ini"
    ini.write_text("[General]\nlanguage=de\n", encoding="utf-8")
    return folder, ini


def test_the_data_and_the_ini_file_are_copied_under_the_new_name(tmp_path: Path) -> None:
    old, old_ini = _old_data(tmp_path)
    new = tmp_path / "Klados"
    result = migrate(old, new, old_ini=old_ini, new_ini=new / "Klados.ini")
    assert not result.failed
    assert (new / "Feature Libraries" / "mine.json").read_text(encoding="utf-8") == "library"
    assert (new / "Enzyme Sets.json").read_text(encoding="utf-8") == "sets"
    assert "language=de" in (new / "Klados.ini").read_text(encoding="utf-8")
    assert not (new / "Virga.ini").exists()
    assert (new / MARKER).is_file()
    assert {"Feature Libraries", "Enzyme Sets.json", "Klados.ini"} <= set(result.copied)


def test_the_old_folder_is_left_as_it_was(tmp_path: Path) -> None:
    old, old_ini = _old_data(tmp_path)
    migrate(old, tmp_path / "Klados", old_ini=old_ini, new_ini=tmp_path / "Klados" / "Klados.ini")
    assert old_ini.is_file() and (old / "Enzyme Sets.json").is_file()


def test_an_ini_file_outside_the_data_folder_is_taken_too(tmp_path: Path) -> None:
    """On systems where configuration and data lie apart."""
    old, _ = _old_data(tmp_path)
    (old / "Virga.ini").unlink()
    config_old = tmp_path / "config" / "Virga" / "Virga.ini"
    config_old.parent.mkdir(parents=True)
    config_old.write_text("[General]\nx=1\n", encoding="utf-8")
    config_new = tmp_path / "config" / "Klados" / "Klados.ini"
    migrate(old, tmp_path / "Klados", old_ini=config_old, new_ini=config_new)
    assert config_new.read_text(encoding="utf-8") == "[General]\nx=1\n"


def test_nothing_is_overwritten(tmp_path: Path) -> None:
    old, old_ini = _old_data(tmp_path)
    new = tmp_path / "Klados"
    (new / "Feature Libraries").mkdir(parents=True)
    (new / "Feature Libraries" / "mine.json").write_text("new library", encoding="utf-8")
    (new / "Klados.ini").write_text("[General]\nlanguage=en\n", encoding="utf-8")
    migrate(old, new, old_ini=old_ini, new_ini=new / "Klados.ini")
    assert (new / "Feature Libraries" / "mine.json").read_text(encoding="utf-8") == "new library"
    assert "language=en" in (new / "Klados.ini").read_text(encoding="utf-8")
    assert (new / "Enzyme Sets.json").is_file()  # what was missing still came over


def test_it_happens_once(tmp_path: Path) -> None:
    """What the user deletes afterwards does not come back at the next start."""
    old, old_ini = _old_data(tmp_path)
    new = tmp_path / "Klados"
    migrate(old, new, old_ini=old_ini, new_ini=new / "Klados.ini")
    (new / "Enzyme Sets.json").unlink()
    again = migrate(old, new, old_ini=old_ini, new_ini=new / "Klados.ini")
    assert again == Migration()
    assert not (new / "Enzyme Sets.json").exists()


def test_without_an_old_folder_nothing_is_made(tmp_path: Path) -> None:
    result = migrate(
        tmp_path / "Virga",
        tmp_path / "Klados",
        old_ini=tmp_path / "Virga" / "Virga.ini",
        new_ini=tmp_path / "Klados" / "Klados.ini",
    )
    assert result == Migration()
    assert not (tmp_path / "Klados").exists()


def test_a_file_that_cannot_be_copied_is_reported_and_the_rest_comes_over(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    old, old_ini = _old_data(tmp_path)
    new = tmp_path / "Klados"
    real_copy = migration.shutil.copy2

    def refuse(source, target, *args, **kwargs):
        if Path(source).name == "Enzyme Sets.json":
            raise PermissionError("access denied")
        return real_copy(source, target, *args, **kwargs)

    monkeypatch.setattr(migration.shutil, "copy2", refuse)
    result = migrate(old, new, old_ini=old_ini, new_ini=new / "Klados.ini")
    assert [name for name, _ in result.failed] == ["Enzyme Sets.json"]
    assert "access denied" in failure_text(result)
    assert (new / "Feature Libraries" / "mine.json").is_file()
    assert (new / "Klados.ini").is_file()
    assert (new / MARKER).is_file()  # reported once, not at every start


def test_the_folders_of_this_system_are_those_of_the_old_name(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, qapp
) -> None:
    """take_over_old_data() derives the old folders from the new ones by the name alone."""
    from PySide6.QtCore import QCoreApplication, QSettings, QStandardPaths

    from gui.appinfo import APP_NAME

    monkeypatch.setattr(QCoreApplication, "applicationName", staticmethod(lambda: APP_NAME))
    data = tmp_path / APP_NAME
    monkeypatch.setattr(
        QStandardPaths,
        "writableLocation",
        staticmethod(lambda _location: str(data)),
    )
    QSettings.setPath(QSettings.Format.IniFormat, QSettings.Scope.UserScope, str(tmp_path / "cfg"))
    legacy_ini = tmp_path / "cfg" / "Virga" / "Virga.ini"
    legacy_ini.parent.mkdir(parents=True)
    legacy_ini.write_text("[General]\nlanguage=de\n", encoding="utf-8")
    (tmp_path / "Virga").mkdir()
    (tmp_path / "Virga" / "Primers.fasta").write_text(">p\nACGT\n", encoding="utf-8")

    result = migration.take_over_old_data()
    assert not result.failed
    assert (data / "Primers.fasta").is_file()
    assert (tmp_path / "cfg" / APP_NAME / f"{APP_NAME}.ini").is_file()
