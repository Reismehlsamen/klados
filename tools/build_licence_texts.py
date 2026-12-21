"""Collect the licence texts of the code compiled into Qt and ViennaRNA.

    python tools/build_licence_texts.py

Neither package brings these texts, though the setup and the Mac app contain the code. Written
are ``installer/QT-THIRD-PARTY.txt``, from the attribution files in Qt's sources, and
``installer/VIENNARNA-THIRD-PARTY.txt``; ``installer/build.py`` puts them next to the licences
of the two. Raise the versions below with the packages.
"""

from __future__ import annotations

import functools
import json
import posixpath
import re
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

INSTALLER = Path(__file__).resolve().parent.parent / "installer"
RAW = "https://raw.githubusercontent.com"
TREE = "https://api.github.com/repos/{0}/git/trees/{1}?recursive=1"

QT_VERSION = "v6.12.0"
QT_REPOSITORIES = ("qt/qtbase", "qt/qtimageformats")
# The parts of Qt in the packaged Klados; QtWidgets and QtPrintSupport have no entries.
QT_MODULES = {"qtcore", "qtdbus", "qtgui", "qtnetwork", "qtsvg", "qtimageformats"}

VIENNARNA = "ViennaRNA/ViennaRNA/v2.8.0"
# Name, file and, where the licence is the head of a source file, the end of that head.
VIENNARNA_PARTS = (
    ("NAVIEW", f"{VIENNARNA}/src/ViennaRNA/plotting/naview/naview.c", "PS_rna_plot() etc."),
    ("Cephes Math Library (kn, expn)", f"{VIENNARNA}/src/cephes/kn.c", "Stephen L. Moshier"),
    ("C Thread Pool", f"{VIENNARNA}/src/cthreadpool/LICENSE", None),
    ("JSON library", f"{VIENNARNA}/src/json/json.c", "THE SOFTWARE."),
    ("Python file wrapper", f"{VIENNARNA}/interfaces/Python/file_py3.i", "SUCH DAMAGE."),
    ("LIBSVM 3.37", "cjlin1/libsvm/v337/COPYRIGHT", None),
    ("dlib 20.0.1", "davisking/dlib/v20.0.1/LICENSE.txt", None),
)
RULE = "=" * 78


@functools.cache
def fetch(url: str) -> str:
    with urllib.request.urlopen(url, timeout=60) as response:
        return response.read().decode("utf-8", "replace").replace("\r\n", "\n").strip()


def as_list(value: str | list[str] | None) -> list[str]:
    return [value] if isinstance(value, str) else list(value or ())


def qt_text() -> str:
    parts, texts = [], []
    for repository in QT_REPOSITORIES:
        base = f"{RAW}/{repository}/{QT_VERSION}"
        tree = json.loads(fetch(TREE.format(repository, QT_VERSION)))
        if tree["truncated"]:
            raise SystemExit(f"GitHub lists only a part of {repository}")
        paths = [e["path"] for e in tree["tree"] if e["path"].endswith("qt_attribution.json")]
        with ThreadPoolExecutor(8) as pool:  # fills the cache of fetch()
            list(pool.map(fetch, [f"{base}/{path}" for path in paths]))
        for path in paths:
            found = json.loads(fetch(f"{base}/{path}"), strict=False)
            for entry in found if isinstance(found, list) else [found]:
                if entry.get("QDocModule") not in QT_MODULES or "tools" in entry.get("QtParts", ()):
                    continue
                folder = posixpath.dirname(path)
                files = as_list(entry.get("LicenseFile")) + as_list(entry.get("LicenseFiles"))
                files = [posixpath.normpath(f"{folder}/{file}") for file in files]
                names = entry["LicenseId"].replace("(", " ").replace(")", " ").split()
                if not files:
                    files = [f"LICENSES/{n}.txt" for n in names if n not in ("AND", "OR", "WITH")]
                elif "FTL" in names:  # its file only names the two licences to choose from
                    files.append("LICENSES/FTL.txt")
                numbers = []
                for file in files:
                    text = fetch(f"{base}/{file}")
                    if text not in texts:
                        texts.append(text)
                    numbers.append(f"[{texts.index(text) + 1}]")
                copyrights = as_list(entry.get("Copyright"))
                if "CopyrightFile" in entry:
                    copyrights.append(fetch(f"{base}/{folder}/{entry['CopyrightFile']}"))
                lines = [
                    f"{entry['Name']} {entry.get('Version', '')}".strip(),
                    entry.get("Homepage", ""),
                    f"{entry['LicenseId']}, text {' '.join(numbers)}",
                    *copyrights,
                ]
                parts.append("\n".join(line for line in lines if line))
    head = (
        f"Code of others in Qt {QT_VERSION[1:]}, as Qt's sources list it. Some of it is only in\n"
        "the libraries for other systems. The numbers lead to the licence texts below.\n\n"
        # The licences of libjpeg and FreeType ask for this sentence.
        "This software is based in part on the work of the Independent JPEG Group and of the\n"
        "FreeType Team."
    )
    listed = [f"{RULE}\n[{number}]\n{RULE}\n\n{text}" for number, text in enumerate(texts, 1)]
    return "\n\n".join([head, *sorted(parts, key=str.lower), *listed]) + "\n"


def viennarna_text() -> str:
    sections = [
        "Code of others in ViennaRNA 2.8.0, with its licences.\n\n"
        # NAVIEW's licence asks for this sentence.
        "NAVIEW is copied by permission of Robert E. Bruccoleri; copies must not be made for\n"
        "commercial purposes."
    ]
    for name, path, end in VIENNARNA_PARTS:
        text = fetch(f"{RAW}/{path}")
        if end is not None:
            text = text[: text.index(end) + len(end)]
        dated = re.search(r"copyright (\(c\) )?(19|20)\d\d", text, re.IGNORECASE)
        if not dated and "Boost Software License" not in text:  # that one names nobody
            raise SystemExit(f"{path} holds no copyright notice")
        sections.append(f"{RULE}\n{name}\n{RULE}\n\n{text}")
    return "\n\n".join(sections) + "\n"


if __name__ == "__main__":
    for file, text in (
        ("QT-THIRD-PARTY.txt", qt_text()),
        ("VIENNARNA-THIRD-PARTY.txt", viennarna_text()),
    ):
        (INSTALLER / file).write_text(text, encoding="utf-8", newline="\n")
        print(file, len(text))
