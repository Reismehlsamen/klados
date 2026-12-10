"""German and English: which language, and the translators that bring it."""

from __future__ import annotations

import ast
import os
import re
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path
from string import Formatter
from xml.etree import ElementTree

import pytest
from PySide6.QtCore import QCoreApplication, QLocale

from core.analysis import LadderDefaults
from core.messages import TEMPLATES, Message
from gui.i18n import install_translators, message_text, remove_translators, resolve_language
from gui.settings import language, set_language

# Beside the interpreter in a virtual environment that is not activated, else on the PATH.
LRELEASE = shutil.which(
    "pyside6-lrelease", path=f"{Path(sys.executable).parent}{os.pathsep}{os.environ['PATH']}"
)

MINIMAL_TS = """<?xml version="1.0" encoding="utf-8"?>
<!DOCTYPE TS>
<TS version="2.1" language="de_DE">
<context>
    <name>MainWindow</name>
    <message>
        <source>&amp;File</source>
        <translation>&amp;Datei</translation>
    </message>
</context>
</TS>
"""


def test_resolve_language():
    german, french = QLocale(QLocale.Language.German), QLocale(QLocale.Language.French)
    assert resolve_language("system", german) == "de"
    assert resolve_language("system", french) == "en"
    assert resolve_language("en", german) == "en"
    assert resolve_language("de", french) == "de"


class _System:
    """A system locale whose display language differs from its regional format."""

    def __init__(self, ui_languages: list[str], language: QLocale.Language) -> None:
        self._ui_languages, self._language = ui_languages, language

    def uiLanguages(self) -> list[str]:
        return self._ui_languages

    def language(self) -> QLocale.Language:
        return self._language


def test_resolve_language_follows_the_display_language():
    """Windows in English with German number formats speaks English, and the reverse."""
    assert resolve_language("system", _System(["en-US"], QLocale.Language.German)) == "en"
    assert resolve_language("system", _System(["de-DE", "en-US"], QLocale.Language.English)) == "de"
    assert resolve_language("system", _System([], QLocale.Language.German)) == "de"


@pytest.fixture
def translated(qapp):
    yield qapp
    remove_translators(qapp)


@pytest.mark.skipif(LRELEASE is None, reason="needs pyside6-lrelease")
def test_german_translation_is_installed(translated, tmp_path):
    ts = tmp_path / "klados_de.ts"
    ts.write_text(MINIMAL_TS, encoding="utf-8")
    subprocess.run(
        [LRELEASE, str(ts), "-qm", str(tmp_path / "klados_de.qm")],
        check=True,
        capture_output=True,
    )
    assert install_translators(translated, "de", tmp_path)
    assert QCoreApplication.translate("MainWindow", "&File") == "&Datei"
    remove_translators(translated)
    assert QCoreApplication.translate("MainWindow", "&File") == "&File"


def test_missing_translation_falls_back(translated, tmp_path):
    assert install_translators(translated, "de", tmp_path) is False
    assert QCoreApplication.translate("MainWindow", "&File") == "&File"
    # Nor Qt's own German, so that the dialogs do not speak two languages.
    assert QCoreApplication.translate("QPlatformTheme", "Cancel") == "Cancel"


def test_english_needs_no_translation(translated, tmp_path):
    assert install_translators(translated, "en", tmp_path) is False


def test_language_setting_round_trips():
    assert language() == "system"
    set_language("de")
    assert language() == "de"


def test_settings_dialog_offers_the_language(qapp):
    from gui.settings_dialog import SettingsDialog

    dialog = SettingsDialog(LadderDefaults("a", "b", 1000), [], language="de")
    assert dialog.language() == "de"
    choices = [dialog.language_combo.itemData(i) for i in range(dialog.language_combo.count())]
    assert choices == ["system", "de", "en"]
    dialog.deleteLater()


MESSAGES_TS = """<?xml version="1.0" encoding="utf-8"?>
<!DOCTYPE TS>
<TS version="2.1" language="de_DE">
<context>
    <name>Message</name>
    <message>
        <source>{file}: {message}</source>
        <translation>{file}: {message}</translation>
    </message>
    <message>
        <source>the tag {tag} could not be read and is left out.</source>
        <translation>Das Tag {tag} ist nicht lesbar und fehlt.</translation>
    </message>
    <message>
        <source>the region is empty</source>
        <translation>Der Bereich ist leer</translation>
    </message>
</context>
</TS>
"""


def test_messages_from_core_are_english_without_a_translation(translated):
    assert message_text(Message("primer.region_empty")) == "the region is empty"
    assert message_text(ValueError(Message("primer.region_empty"))) == "the region is empty"
    assert message_text("plain text") == "plain text"
    assert message_text(OSError(2, "No such file")) == str(OSError(2, "No such file"))


@pytest.mark.skipif(LRELEASE is None, reason="needs pyside6-lrelease")
def test_messages_from_core_are_translated_with_their_parameters(translated, tmp_path):
    ts = tmp_path / "klados_de.ts"
    ts.write_text(MESSAGES_TS, encoding="utf-8")
    subprocess.run(
        [LRELEASE, str(ts), "-qm", str(tmp_path / "klados_de.qm")],
        check=True,
        capture_output=True,
    )
    assert install_translators(translated, "de", tmp_path)
    inner = Message("abif.tag_unreadable", tag="PCON2")
    outer = Message("io.in_file", file="read.ab1", message=inner)
    assert outer == "read.ab1: the tag PCON2 could not be read and is left out."
    assert message_text(outer) == "read.ab1: Das Tag PCON2 ist nicht lesbar und fehlt."
    assert message_text(ValueError(Message("primer.region_empty"))) == "Der Bereich ist leer"
    # Untranslated: the English text.
    assert message_text(Message("primer.window_empty")) == "the window is empty"


GUI_DIR = Path(__file__).resolve().parent.parent / "gui"
TS_FILE = GUI_DIR / "translations" / "klados_de.ts"


def _placeholders(text: str) -> Counter:
    """Format fields with conversion and spec, Qt's %n and %1, and how many &-mnemonics."""
    found = Counter(re.findall(r"%L?\d+|%n", text))
    try:
        fields = [
            f"{{{name}{'!' + conversion if conversion else ''}{':' + spec if spec else ''}}}"
            for _, name, spec, conversion in Formatter().parse(text)
            if name is not None
        ]
    except ValueError:  # braces that are no format string
        fields = re.findall(r"\{[^{}]*\}", text)
    found.update(fields)
    found["&"] = len(re.findall(r"&[^&\s]", text.replace("&&", "")))
    return found


def placeholder_problems(ts_text: str) -> list[str]:
    """Finished translations, each plural form too, whose placeholders differ from the source."""
    problems = []
    for context in ElementTree.fromstring(ts_text).iter("context"):
        for message in context.iter("message"):
            source, translation = message.findtext("source"), message.find("translation")
            if translation.get("type"):  # unfinished, vanished or obsolete
                continue
            forms = [f.text or "" for f in translation.iter("numerusform")] or [translation.text]
            problems += [
                f"{context.findtext('name')}: {source!r} -> {form!r}"
                for form in forms
                if _placeholders(form or "") != _placeholders(source)
            ]
    return problems


def test_translations_keep_their_placeholders():
    assert placeholder_problems(TS_FILE.read_text(encoding="utf-8")) == []


PLACEHOLDERS_TS = """<?xml version="1.0" encoding="utf-8"?>
<!DOCTYPE TS>
<TS version="2.1" language="de_DE">
<context>
    <name>Test</name>
    <message>
        <source>{a} cut {b!r} at {x:.1f}</source>
        <translation>{x:.1f}: {a} schneidet {b!r}</translation>
    </message>
    <message>
        <source>{name} is missing</source>
        <translation>{nam} fehlt</translation>
    </message>
    <message>
        <source>{value!r} is wrong</source>
        <translation>{value} ist falsch</translation>
    </message>
    <message>
        <source>&amp;Open</source>
        <translation>Öffnen</translation>
    </message>
    <message>
        <source>&amp;Save</source>
        <translation>&amp;Spei&amp;chern</translation>
    </message>
    <message>
        <source>Gibson &amp; HiFi</source>
        <translation>Gibson &amp; HiFi</translation>
    </message>
    <message numerus="yes">
        <source>%n site(s) in %1</source>
        <translation>
            <numerusform>eine Schnittstelle in %1</numerusform>
            <numerusform>%n Schnittstellen in %1</numerusform>
        </translation>
    </message>
    <message>
        <source>{lost}</source>
        <translation type="unfinished"></translation>
    </message>
</context>
</TS>
"""


def test_a_lost_placeholder_is_found():
    problems = placeholder_problems(PLACEHOLDERS_TS)
    assert [problem.split(" -> ")[0] for problem in problems] == [
        "Test: '{name} is missing'",
        "Test: '{value!r} is wrong'",
        "Test: '&Open'",
        "Test: '&Save'",
        "Test: '%n site(s) in %1'",
    ]


def _text_to_translate(node: ast.AST) -> str | None:
    """The text a call of ``tr``, ``_tr`` or ``translate`` hands over."""
    if not isinstance(node, ast.Call):
        return None
    name = getattr(node.func, "attr", None) or getattr(node.func, "id", None)
    place = {"tr": 0, "_tr": 0, "translate": 1}.get(name)
    if place is None or len(node.args) <= place:
        return None
    text = node.args[place]
    return text.value if isinstance(text, ast.Constant) and isinstance(text.value, str) else None


def test_no_text_to_translate_stands_in_an_f_string():
    """lupdate does not look into f-strings."""
    found = [
        f"{path.name}:{call.lineno}"
        for path in GUI_DIR.rglob("*.py")
        for string in ast.walk(ast.parse(path.read_text(encoding="utf-8")))
        if isinstance(string, ast.JoinedStr)
        for call in ast.walk(string)
        if _text_to_translate(call) is not None
    ]
    assert found == []


def test_every_text_of_the_window_is_in_the_translation_file():
    """lupdate passes over a text it cannot read without a word."""
    messages = ElementTree.parse(TS_FILE).iter("message")
    known = {
        message.findtext("source")
        for message in messages
        if message.find("translation").get("type") != "vanished"
    }
    texts = {
        _text_to_translate(node)
        for path in GUI_DIR.rglob("*.py")
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8")))
    }
    assert sorted(texts - known - {None}) == []
    assert sorted(set(TEMPLATES.values()) - known) == []


@pytest.fixture
def german(translated, tmp_path):
    """The German translation of the repository, installed."""
    if LRELEASE is None:
        pytest.skip("needs pyside6-lrelease")
    subprocess.run(
        [LRELEASE, str(TS_FILE), "-qm", str(tmp_path / "klados_de.qm")],
        check=True,
        capture_output=True,
    )
    assert install_translators(translated, "de", tmp_path)
    return translated


def test_no_german_menu_takes_a_letter_twice(german):
    from gui.main_window import MainWindow

    window = MainWindow()

    def twice(actions, menu: str) -> list[str]:
        found = [re.search(r"&([^&])", a.text().replace("&&", "")) for a in actions]
        letters = Counter(match.group(1).upper() for match in found if match)
        clashes = [f"{menu}: {letter}" for letter, count in letters.items() if count > 1]
        for action in actions:
            if action.menu() is not None:
                clashes += twice(action.menu().actions(), action.text())
        return clashes

    assert window.menuBar().actions()[0].text() == "&Datei"
    assert twice(window.menuBar().actions(), "") == []
    window.deleteLater()
