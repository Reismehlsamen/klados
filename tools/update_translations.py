"""Collect the texts of the window for translation and build the German file.

    python tools/update_translations.py           update klados_de.ts, then build klados_de.qm
    python tools/update_translations.py --release build klados_de.qm only (used by the installer)

``pyside6-lupdate`` reads every ``tr()`` and ``_tr()`` in ``gui/`` and the message templates of
``core/messages.py`` into ``gui/translations/klados_de.ts`` and keeps the translations
already there; translate that file with Qt Linguist
(``pyside6-linguist``) or by hand. ``pyside6-lrelease`` compiles it into ``klados_de.qm``,
which the program loads and which is not kept in git.
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
TRANSLATIONS_DIR = PROJECT_ROOT / "gui" / "translations"
TS_FILE = TRANSLATIONS_DIR / "klados_de.ts"
QM_FILE = TRANSLATIONS_DIR / "klados_de.qm"


def qt_tool(name: str) -> str:
    """``pyside6-<name>``: beside the interpreter, as in a virtual environment that is not
    activated, else on the PATH."""
    path = f"{Path(sys.executable).parent}{os.pathsep}{os.environ.get('PATH', '')}"
    found = shutil.which(f"pyside6-{name}", path=path)
    if found is None:
        raise SystemExit(f"pyside6-{name} not found; install PySide6-Essentials")
    return found


def written_out(source: str) -> str:
    """The source with each ``_tr("…")`` as the ``translate("Context", "…")`` its module makes
    of it: lupdate reads only Qt's own names and passes over the rest without a word."""
    helper = re.search(r'def _tr\(text: str\).*\n    return (.+\.translate\("\w+", )text\)', source)
    if helper is None:
        return source
    return re.sub(r'\b_tr\((?=\s*")', lambda _: helper.group(1), source)


def update() -> None:
    sources = sorted((PROJECT_ROOT / "gui").rglob("*.py"))
    sources.append(PROJECT_ROOT / "core" / "messages.py")
    with tempfile.TemporaryDirectory() as folder:
        # The same layout as in the project, so that the locations in the file stay right.
        copies = [Path(folder) / path.relative_to(PROJECT_ROOT) for path in sources]
        for path, copy in zip(sources, copies, strict=True):
            copy.parent.mkdir(parents=True, exist_ok=True)
            copy.write_text(written_out(path.read_text(encoding="utf-8")), encoding="utf-8")
        ts_copy = Path(folder) / TS_FILE.relative_to(PROJECT_ROOT)
        ts_copy.parent.mkdir(exist_ok=True)
        shutil.copy(TS_FILE, ts_copy)
        command = [qt_tool("lupdate"), "-locations", "relative", *copies, "-ts", ts_copy]
        subprocess.run(command, check=True)
        shutil.copy(ts_copy, TS_FILE)


def release() -> None:
    subprocess.run([qt_tool("lrelease"), str(TS_FILE), "-qm", str(QM_FILE)], check=True)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--release", action="store_true", help="only build klados_de.qm")
    if not parser.parse_args().release:
        update()
    release()
    return 0


if __name__ == "__main__":
    sys.exit(main())
