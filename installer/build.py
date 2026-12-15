"""Build the distributable application.

    python installer/build.py                build dist/<name>/ and check that it starts
    python installer/build.py --installer    additionally build the Windows setup program

The application folder is built with PyInstaller. In it lie two more programs, which Klados
starts as separate processes: MAFFT (Windows only) and the fold program with ViennaRNA. The
setup program is built from ``setup.iss`` with Inno Setup and therefore only on Windows; it
installs per user, without administrator rights.

Name and version are taken from ``gui/appinfo.py`` and ``core/__init__.py``, so they are
defined in one place only.
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
from importlib import metadata
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from core import __version__  # noqa: E402
from gui.appinfo import APP_NAME, EXECUTABLE_NAME, FOLD_PROGRAM  # noqa: E402

INSTALLER_DIR = PROJECT_ROOT / "installer"
DIST_DIR = PROJECT_ROOT / "dist"
BUILD_DIR = PROJECT_ROOT / "build"
APP_DIR = DIST_DIR / EXECUTABLE_NAME
DEFAULT_ISCC = Path(r"C:\Program Files (x86)\Inno Setup 6\ISCC.exe")

# MAFFT for the multiple alignment: the official Windows package, pinned by its hash. It
# goes next to the program as mafft-win/, where gui/multiple.py looks for it.
MAFFT_URL = "https://mafft.cbrc.jp/alignment/software/mafft-7.526-win64-signed.zip"
MAFFT_SHA256 = "7c3a508c8512af04007d68019c6fbd4ff00d891244b58f87ec9aa0e53fbae8a7"
MAFFT_FOLDER = "mafft-win"
QM_FILE = PROJECT_ROOT / "gui" / "translations" / "klados_de.qm"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--installer", action="store_true", help="also build the Windows setup program"
    )
    arguments = parser.parse_args()

    release_translations()
    build_application()
    build_fold_program()
    for name in ("LICENSE", "THIRD_PARTY_NOTICES.md"):
        shutil.copy(PROJECT_ROOT / name, APP_DIR)
    if sys.platform == "win32":
        bundle_mafft()
    check_application()
    if arguments.installer:
        build_installer()
    return 0


def release_translations() -> None:
    """Build the German file, which is not kept in git: without it the program would
    quietly start in English only."""
    subprocess.run(
        [sys.executable, str(PROJECT_ROOT / "tools" / "update_translations.py"), "--release"],
        check=True,
    )
    if not QM_FILE.is_file():
        raise SystemExit(f"{QM_FILE} is missing: the German translation was not built")


def build_application() -> None:
    import PyInstaller.__main__

    PyInstaller.__main__.run(
        [
            str(INSTALLER_DIR / "entry_point.py"),
            "--name",
            EXECUTABLE_NAME,
            # One folder rather than one file: starts faster, and virus scanners are less
            # suspicious of it than of an executable that unpacks itself on every start.
            "--onedir",
            "--windowed",
            # The program file shows the Klados mark in Explorer and the taskbar.
            "--icon",
            str(PROJECT_ROOT / "installer" / "klados.ico"),
            "--noconfirm",
            "--clean",
            "--paths",
            str(PROJECT_ROOT),
            # Data files are not found by following imports; the standard feature
            # library, the enzyme data, the fonts and the translation have to be named.
            "--add-data",
            f"{PROJECT_ROOT / 'core' / 'annotation' / 'data'}{os.pathsep}core/annotation/data",
            "--add-data",
            f"{PROJECT_ROOT / 'core' / 'analysis' / 'data'}{os.pathsep}core/analysis/data",
            "--add-data",
            f"{PROJECT_ROOT / 'gui' / 'fonts'}{os.pathsep}gui/fonts",
            "--add-data",
            f"{QM_FILE}{os.pathsep}gui/translations",
            # primer3 reads its thermodynamic parameters from files next to its modules, and
            # its compiled modules import each other where PyInstaller cannot see it (primer3
            # then silently lacks its functions).
            "--collect-data",
            "primer3",
            "--collect-submodules",
            "primer3",
            # The pairwise alignment loads its scores (BLOSUM62, EDNAFULL, ...) from
            # Biopython's matrix files, which no import leads to.
            "--collect-data",
            "Bio.Align.substitution_matrices",
            # ViennaRNA's licence does not fit the GPL: see build_fold_program().
            "--exclude-module",
            "RNA",
            "--distpath",
            str(DIST_DIR),
            "--workpath",
            str(BUILD_DIR / "pyinstaller"),
            "--specpath",
            str(BUILD_DIR),
        ]
    )


def build_fold_program() -> None:
    """Build the program that folds secondary structures, next to the application.

    It is ``core/analysis/structure.py`` alone with ViennaRNA, whose licence does not fit the
    GPL of primer3: neither program contains the other's library.
    """
    import PyInstaller.__main__

    PyInstaller.__main__.run(
        [
            str(PROJECT_ROOT / "core" / "analysis" / "structure.py"),
            "--name",
            FOLD_PROGRAM,
            "--onedir",
            # Not --windowed: Klados starts it without a window anyway and reads its errors.
            "--console",
            "--noconfirm",
            "--clean",
            "--collect-binaries",
            "RNA",
            "--distpath",
            str(APP_DIR),
            "--workpath",
            str(BUILD_DIR / "pyinstaller"),
            "--specpath",
            str(BUILD_DIR),
        ]
    )
    licence = next(file for file in metadata.files("ViennaRNA") if file.name == "COPYING")
    shutil.copyfile(licence.locate(), APP_DIR / FOLD_PROGRAM / "LICENSE-ViennaRNA.txt")


def bundle_mafft() -> None:
    """Put the Windows package of MAFFT next to the program, with its licence notice.

    The download is kept in build/downloads and checked against its SHA-256; a different
    file stops the build, as for the REBASE files.
    """
    import hashlib
    import urllib.request
    import zipfile

    downloads = BUILD_DIR / "downloads"
    downloads.mkdir(parents=True, exist_ok=True)
    archive = downloads / MAFFT_URL.rsplit("/", 1)[-1]
    if not archive.exists():
        print(f"Downloading {MAFFT_URL}")
        with urllib.request.urlopen(MAFFT_URL, timeout=120) as response:
            archive.write_bytes(response.read())
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    if digest != MAFFT_SHA256:
        archive.unlink()
        raise SystemExit(f"{archive.name} has SHA-256 {digest}, expected {MAFFT_SHA256}.")
    target = APP_DIR / MAFFT_FOLDER
    shutil.rmtree(target, ignore_errors=True)
    with zipfile.ZipFile(archive) as package:
        for member in package.infolist():
            parts = Path(member.filename).parts
            if not parts or parts[0] != MAFFT_FOLDER or ".." in parts:
                raise SystemExit(f"Unexpected entry in {archive.name}: {member.filename}")
        package.extractall(APP_DIR)
    shutil.copyfile(INSTALLER_DIR / "MAFFT-LICENSE.txt", target / "LICENSE-MAFFT.txt")
    print(f"MAFFT bundled: {target}")


def check_application() -> None:
    """Start the packaged program once; catches modules missing from the bundle."""
    suffix = ".exe" if sys.platform == "win32" else ""
    executable = APP_DIR / f"{EXECUTABLE_NAME}{suffix}"
    # Use the platform plugin users get, not the one the test suite selects.
    environment = {k: v for k, v in os.environ.items() if k != "QT_QPA_PLATFORM"}
    completed = subprocess.run(
        [str(executable), "--smoke-test"], env=environment, timeout=300, check=False
    )
    if completed.returncode != 0:
        raise SystemExit(f"{executable} failed its smoke test (exit {completed.returncode}).")
    print(f"Packaged application works: {executable}")


def build_installer() -> None:
    if sys.platform != "win32":
        raise SystemExit("The setup program can only be built on Windows (Inno Setup).")
    compiler = shutil.which("iscc") or (str(DEFAULT_ISCC) if DEFAULT_ISCC.exists() else None)
    if compiler is None:
        raise SystemExit("Inno Setup not found. Install it from https://jrsoftware.org/isinfo.php")
    subprocess.run(
        [
            compiler,
            f"/DAppName={APP_NAME}",
            f"/DAppVersion={__version__}",
            f"/DAppExeName={EXECUTABLE_NAME}",
            f"/DSourceDir={APP_DIR}",
            str(INSTALLER_DIR / "setup.iss"),
        ],
        check=True,
    )


if __name__ == "__main__":
    sys.exit(main())
