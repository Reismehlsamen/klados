"""The setup brings the licence text of every package it bundles."""

from __future__ import annotations

import pytest

pytest.importorskip("PyInstaller")  # only the build environment has it
pytest.importorskip("pyopal")

from installer import build


def test_every_bundled_package_brings_its_licence() -> None:
    found = {name.lower().replace("_", "-"): files for name, files in build.licence_files().items()}

    expected = {"biopython", "numpy", "primer3-py", "pyopal", "pyside6-essentials", "shiboken6"}
    assert expected | {"pyinstaller", "python"} <= found.keys()
    assert "setuptools" not in found  # PyInstaller's own dependencies stay behind
    for files in found.values():
        assert files and all(source.is_file() for source, _ in files)
    qt = {name.name for _, name in found["pyside6-essentials"]}
    assert qt == {"LGPL-3.0.txt", "QT-THIRD-PARTY.txt"}
    parts = build.QT_PARTS.read_text(encoding="utf-8")
    assert all(name in parts for name in ("Freetype 2", "HarfBuzz", "PCRE2", "LibPNG", "libtiff"))
    parts = build.VIENNARNA_PARTS.read_text(encoding="utf-8")
    assert "by permission of Robert E. Bruccoleri" in parts and "LIBSVM" in parts
    lgpl = build.QT_LICENCE.read_text(encoding="utf-8")
    assert "GNU LESSER GENERAL PUBLIC LICENSE" in lgpl and "Version 3, 29 June 2007" in lgpl
