"""Build the distributable application.

    python installer/build.py                build dist/<name>/ and check that it starts
    python installer/build.py --installer    additionally build what users install

The application is built with PyInstaller: a folder on Windows, ``Klados.app`` on macOS. In
it lie two more programs, which Klados starts as separate processes: MAFFT (Windows only)
and the fold program with ViennaRNA. What users install is made on the system it is for: on
Windows a setup program from ``setup.iss`` with Inno Setup, per user and without
administrator rights; on macOS a disk image, from which Klados is dragged to the programs.
It runs on the processor architecture of the Mac that built it.

Name and version are taken from ``gui/appinfo.py`` and ``core/__init__.py``, so they are
defined in one place only.
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import plistlib
import shutil
import subprocess
import sys
import sysconfig
import tempfile
import tomllib
from importlib import metadata
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from core import __version__  # noqa: E402
from gui.appinfo import APP_NAME, EXECUTABLE_NAME, FOLD_PROGRAM  # noqa: E402

INSTALLER_DIR = PROJECT_ROOT / "installer"
DIST_DIR = PROJECT_ROOT / "dist"
BUILD_DIR = PROJECT_ROOT / "build"
MAC_APP = DIST_DIR / f"{EXECUTABLE_NAME}.app"
# Where what comes with the program goes. Next to a Mac's executable only programs may lie:
# anything else there makes the signature invalid.
if sys.platform == "darwin":
    APP_DIR = MAC_APP / "Contents" / "Resources"
else:
    APP_DIR = DIST_DIR / EXECUTABLE_NAME
OUTPUT_DIR = INSTALLER_DIR / "Output"
DEFAULT_ISCC = Path(r"C:\Program Files (x86)\Inno Setup 6\ISCC.exe")

# MAFFT for the multiple alignment: the official Windows package, pinned by its hash. It
# goes next to the program as mafft-win/, where gui/multiple.py looks for it.
MAFFT_URL = "https://mafft.cbrc.jp/alignment/software/mafft-7.526-win64-signed.zip"
MAFFT_SHA256 = "7c3a508c8512af04007d68019c6fbd4ff00d891244b58f87ec9aa0e53fbae8a7"
MAFFT_FOLDER = "mafft-win"
QM_FILE = PROJECT_ROOT / "gui" / "translations" / "klados_de.qm"

# Licence texts of the bundled packages go to licences/<package>/. PySide6 and shiboken6 ship
# none; they are used under the LGPL-3.0, whose unchanged text lies here (the GPL-3.0 it builds
# on is LICENSE).
LICENCE_FOLDER = "licences"
LICENCE_NAMES = ("LICENSE", "LICENCE", "COPYING", "NOTICE")
QT_LICENCE = INSTALLER_DIR / "LGPL-3.0.txt"
# The licences of the code compiled into Qt and ViennaRNA (tools/build_licence_texts.py).
QT_PARTS = INSTALLER_DIR / "QT-THIRD-PARTY.txt"
VIENNARNA_PARTS = INSTALLER_DIR / "VIENNARNA-THIRD-PARTY.txt"
QT_DISTRIBUTIONS = {"pyside6-essentials", "shiboken6"}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--installer", action="store_true", help="also build the setup program or disk image"
    )
    arguments = parser.parse_args()

    release_translations()
    build_application()
    build_fold_program()
    for name in ("LICENSE", "THIRD_PARTY_NOTICES.md"):
        shutil.copy(PROJECT_ROOT / name, APP_DIR)
    bundle_licences()
    if sys.platform == "win32":
        bundle_mafft()
    if sys.platform == "darwin":
        finish_mac_app()
    check_application()
    if arguments.installer:
        if sys.platform == "darwin":
            build_disk_image()
        else:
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
            # The program file shows the Klados mark in Explorer and the taskbar, or the Dock.
            "--icon",
            str(INSTALLER_DIR / ("klados.icns" if sys.platform == "darwin" else "klados.ico")),
            "--osx-bundle-identifier",
            "eu.klados.klados",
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
            # For consoles only; on a Mac they would bring GNU Readline and ncurses along.
            "--exclude-module",
            "readline",
            "--exclude-module",
            "curses",
            "--exclude-module",
            "_curses",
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
    shutil.copy(VIENNARNA_PARTS, APP_DIR / FOLD_PROGRAM)


def bundle_licences() -> None:
    """Put the licence texts of the bundled packages and of Python into licences/.

    BSD, MIT and the LGPL allow passing a package on as a program only together with its
    licence text; THIRD_PARTY_NOTICES.md only names them.
    """
    target = APP_DIR / LICENCE_FOLDER
    shutil.rmtree(target, ignore_errors=True)
    packages = licence_files()
    if sys.platform == "darwin":
        packages |= mac_library_licences()
    for name, files in packages.items():
        for source, relative in files:
            path = target / name / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, path)


def licence_files() -> dict[str, list[tuple[Path, Path]]]:
    """Per bundled package: each licence file, and where it goes below the package's folder."""
    found: dict[str, list[tuple[Path, Path]]] = {}
    for dist in bundled_distributions():
        name = dist.metadata["Name"]
        if name.lower().replace("_", "-") in QT_DISTRIBUTIONS:
            found[name] = [(file, Path(file.name)) for file in (QT_LICENCE, QT_PARTS)]
            continue
        files = []
        for file in dist.files or []:
            parts = file.parts
            folder = next((i for i, part in enumerate(parts) if part.endswith(".dist-info")), None)
            if folder is not None and file.name.upper().startswith(LICENCE_NAMES):
                files.append((Path(file.locate()), Path(*parts[folder + 1 :])))
        if not files:
            raise SystemExit(f"{name} ships no licence file: put its text in installer/ by hand")
        found[name] = files
    for folder in (Path(sys.base_prefix), Path(sysconfig.get_path("stdlib"))):
        if (folder / "LICENSE.txt").is_file():
            found["Python"] = [(folder / "LICENSE.txt", Path("LICENSE.txt"))]
            return found
    raise SystemExit("Python's LICENSE.txt was not found next to the interpreter")


def mac_library_licences() -> dict[str, list[tuple[Path, Path]]]:
    """The same for the C libraries that Python on a Mac brings into the app (OpenSSL, SQLite,
    ...); on Windows they are named in Python's own LICENSE.txt.

    shortcut: only for a Python from conda, which says which package a library is from; for
    another one the build stops here until its libraries are looked up, too.
    """
    folders = (MAC_APP / "Contents" / "Frameworks", APP_DIR / FOLD_PROGRAM / "_internal")
    libraries = {file.name for folder in folders for file in folder.glob("lib*.dylib")}
    records = [
        json.loads(file.read_text(encoding="utf-8"))
        for file in Path(sys.base_prefix, "conda-meta").glob("*.json")
    ]
    found = {}
    for library in sorted(libraries):
        if library.startswith(("libpython", "libpyside6", "libshiboken6")):
            continue  # licence_files() has them
        owner = next((r for r in records if f"lib/{library}" in r["files"]), None)
        folder = Path(owner["extracted_package_dir"], "info", "licenses") if owner else None
        files = [f for f in folder.rglob("*") if f.is_file()] if folder else []
        if not files:
            raise SystemExit(f"No licence text found for {library}")
        found[owner["name"]] = [(file, file.relative_to(folder)) for file in files]
    return found


def bundled_distributions() -> list[metadata.Distribution]:
    """Klados's dependencies with theirs, and PyInstaller for its bootloader (its own
    dependencies only run the build and stay behind)."""
    from packaging.requirements import Requirement  # comes with PyInstaller

    project = tomllib.loads((PROJECT_ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    wanted = [Requirement(text) for text in project["project"]["dependencies"]]
    found = {"pyinstaller": metadata.distribution("pyinstaller")}
    while wanted:
        requirement = wanted.pop()
        if requirement.marker and not requirement.marker.evaluate({"extra": ""}):
            continue
        try:
            dist = metadata.distribution(requirement.name)
        except metadata.PackageNotFoundError:
            raise SystemExit(f"{requirement.name} is not installed") from None
        if dist.metadata["Name"].lower() not in found:
            found[dist.metadata["Name"].lower()] = dist
            wanted += [Requirement(text) for text in dist.requires or []]
    return list(found.values())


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


def finish_mac_app() -> None:
    """Write the version into the app, then sign it again: both this and the files added
    since PyInstaller signed it would otherwise make its signature invalid."""
    info = MAC_APP / "Contents" / "Info.plist"
    content = plistlib.loads(info.read_bytes())
    content |= {"CFBundleShortVersionString": __version__, "CFBundleVersion": __version__}
    content["LSMinimumSystemVersion"] = "14.4"  # what Qt 6.12 is built for
    info.write_bytes(plistlib.dumps(content))
    # shortcut: "-" signs without an identity, so Gatekeeper warns on other Macs; put a
    # Developer ID here and have the disk image notarised once Klados is handed out widely.
    subprocess.run(["codesign", "--force", "--sign", "-", str(MAC_APP)], check=True)
    subprocess.run(["codesign", "--verify", "--deep", "--strict", str(MAC_APP)], check=True)


def check_application() -> None:
    """Start the packaged program once; catches modules missing from the bundle."""
    if sys.platform == "darwin":
        executable = MAC_APP / "Contents" / "MacOS" / EXECUTABLE_NAME
    else:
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


def build_disk_image() -> None:
    """The app next to a link to the programs folder, in a compressed disk image."""
    OUTPUT_DIR.mkdir(exist_ok=True)
    image = OUTPUT_DIR / f"{EXECUTABLE_NAME}-{__version__}-macos-{platform.machine()}.dmg"
    with tempfile.TemporaryDirectory() as directory:
        # symlinks: the copy keeps the links inside the app, on which its signature rests.
        shutil.copytree(MAC_APP, Path(directory) / MAC_APP.name, symlinks=True)
        (Path(directory) / "Applications").symlink_to("/Applications")
        subprocess.run(
            [
                *("hdiutil", "create", "-volname", APP_NAME, "-srcfolder", directory),
                *("-format", "UDZO", "-ov", str(image)),
            ],
            check=True,
        )
    print(f"Disk image: {image}")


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
