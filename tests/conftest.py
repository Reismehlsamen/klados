from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

# Qt must not need a display in tests; has to be set before PySide6 is imported.
# Not on Windows: there the offscreen platform has no fonts and draws boxes instead of
# text, so the tests use the real Windows platform, which is what users get.
if sys.platform != "win32":
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

REFERENCE_DIR = Path(__file__).parent / "reference"

# The sequence of the synthetic reference construct, written out independently of the
# reference files: twelve blocks of ten bases.
REFERENCE_SEQUENCE = (
    "ATGACCATGA"  # 1-10
    "TTACGCCAAG"  # 11-20
    "CTTGCATGCC"  # 21-30
    "TGCAGGTCGA"  # 31-40
    "CTCTAGAGGA"  # 41-50
    "TCCCCGGGTA"  # 51-60
    "CCGAGCTCGA"  # 61-70
    "ATTCACTGGC"  # 71-80
    "CGTCGTTTTA"  # 81-90
    "CAACGTCGTG"  # 91-100
    "ACTGGGAAAA"  # 101-110
    "CCCTGGCGTT"  # 111-120
)


def wait_for(condition, timeout_ms: int = 5000) -> bool:
    """Let the event loop run until ``condition()`` holds. One ``processEvents`` is not
    always enough: a file model reads folders in a thread, and on Windows a page shown
    for the first time takes more than one pass of the loop to lay out."""
    from PySide6.QtTest import QTest

    for _ in range(timeout_ms // 10):
        if condition():
            return True
        QTest.qWait(10)
    return condition()


def keys_taken_twice(window, tab) -> set[str]:
    """Keys that both the window and the task tab in front would take: shortcuts of
    enabled actions and the Alt+letter of buttons and menu titles. Qt fires neither of two
    shortcuts on one key."""
    import re

    from PySide6.QtWidgets import QAbstractButton

    def keys(actions) -> set[str]:
        return {k.toString() for a in actions if a.isEnabled() for k in a.shortcuts()}

    def mnemonics(texts) -> set[str]:
        # By hand: QKeySequence.mnemonic gives nothing on macOS, where Qt has none.
        found = (re.search(r"&([^&])", text.replace("&&", "")) for text in texts)
        return {f"Alt+{match.group(1).upper()}" for match in found if match}

    buttons = [b for b in tab.findChildren(QAbstractButton) if b.isVisible() and b.isEnabled()]
    in_tab = keys(tab.actions()) | mnemonics(b.text() for b in buttons)
    in_window = keys(window.actions()) | mnemonics(a.text() for a in window.menuBar().actions())
    return in_tab & in_window


@pytest.fixture(autouse=True)
def _isolated_settings(tmp_path_factory) -> None:
    """Every test starts from default settings and never touches the user's own."""
    from PySide6.QtCore import QSettings

    folder = tmp_path_factory.mktemp("settings")
    QSettings.setPath(QSettings.Format.IniFormat, QSettings.Scope.UserScope, str(folder))


@pytest.fixture(autouse=True)
def _no_alignment_files(request, monkeypatch) -> None:
    """The main window keeps alignments beside the files opened; tests open files in
    tests/reference, which must stay as they are. A test asks for ``companions`` to write."""
    if "companions" not in request.fixturenames:
        monkeypatch.setattr("gui.alignment_history.write_companion", lambda *_args: None)


@pytest.fixture
def companions() -> None:
    """Let the main window write alignments beside its files (open copies in tmp_path)."""


@pytest.fixture(scope="session")
def reference_dir() -> Path:
    return REFERENCE_DIR


@pytest.fixture(scope="session")
def reference_sequence() -> str:
    return REFERENCE_SEQUENCE


@pytest.fixture(scope="session")
def sample_tools():
    """``tools/make_sample_files.py`` as a module: it simulates Sanger reads and writes
    them as ABIF files without importing ``core/``, so its reads are an independent
    source of expected values."""
    import importlib.util

    path = Path(__file__).parent.parent / "tools" / "make_sample_files.py"
    spec = importlib.util.spec_from_file_location("make_sample_files", path)
    module = importlib.util.module_from_spec(spec)
    # Its dataclasses look themselves up in sys.modules while being made.
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="session")
def methylation_tool():
    """``tools/build_methylation_data.py`` as a module."""
    import importlib.util

    path = Path(__file__).parent.parent / "tools" / "build_methylation_data.py"
    spec = importlib.util.spec_from_file_location("build_methylation_data", path)
    module = importlib.util.module_from_spec(spec)
    # Its dataclasses look themselves up in sys.modules while being made.
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="session")
def qapp():
    from PySide6.QtCore import QStandardPaths
    from PySide6.QtWidgets import QApplication

    # Settings, enzyme sets and ladders of whoever runs the tests must not leak into
    # them: in test mode Qt's per-user folders point somewhere else.
    QStandardPaths.setTestModeEnabled(True)
    from gui.fonts import load_fonts
    from gui.theme import apply_theme

    app = QApplication.instance() or QApplication([])
    # As gui/app.py starts the program, so that tests see the look users get.
    apply_theme(app, dark=False)
    load_fonts()
    return app


@pytest.fixture
def window(qapp):
    """A main window that is laid out, wide enough for map, sequence and tools side by
    side (``gui/shell_layout.py``); nothing appears with the offscreen platform."""
    from gui.main_window import MainWindow

    window = MainWindow()
    window.resize(1600, 1000)
    window.show()
    qapp.processEvents()
    yield window
    # Tests leave edits behind; closing must not ask whether to save them.
    window.may_discard_changes = lambda: True
    window._may_drop_task = lambda _tab: True
    window.close()


@pytest.fixture
def loaded(window, qapp):
    """The main window showing the synthetic reference construct."""
    window.load_file(REFERENCE_DIR / "synthetic_circular.gb")
    qapp.processEvents()
    return window
