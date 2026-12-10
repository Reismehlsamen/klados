"""German or English: which language the window speaks, and the translators for it.

English is the source language of every text (``tr()``); German comes from
``translations/klados_de.qm``, built by ``tools/update_translations.py`` and not kept in
git. Without that file the program starts in English.
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QCoreApplication, QLibraryInfo, QLocale, QTranslator

from core.messages import TEMPLATES, Message

TRANSLATIONS_DIR = Path(__file__).with_name("translations")

# Kept here: a translator that is garbage-collected stops translating.
_installed: list[QTranslator] = []


def resolve_language(choice: str, system: QLocale) -> str:
    """``"de"`` or ``"en"`` for a setting of ``"system"``, ``"de"`` or ``"en"``."""
    if choice in ("de", "en"):
        return choice
    # The display language, not the regional format: Windows may show English with German
    # dates and numbers, and language() follows the format.
    shown = system.uiLanguages()
    spoken = QLocale(shown[0]).language() if shown else system.language()
    return "de" if spoken == QLocale.Language.German else "en"


def install_translators(
    app: QCoreApplication, language: str, folder: Path = TRANSLATIONS_DIR
) -> bool:
    """Install Klados's and Qt's German translations; whether German is now in place.

    English needs none. Without ``klados_de.qm`` nothing is installed, not even Qt's
    German, so that the window does not speak two languages."""
    remove_translators(app)
    if language != "de":
        return False
    own = QTranslator()
    if not own.load(str(folder / "klados_de.qm")):
        return False
    _installed.append(own)
    qt = QTranslator()
    if qt.load("qtbase_de", QLibraryInfo.path(QLibraryInfo.LibraryPath.TranslationsPath)):
        _installed.append(qt)
    for translator in _installed:
        app.installTranslator(translator)
    return True


def remove_translators(app: QCoreApplication) -> None:
    for translator in _installed:
        app.removeTranslator(translator)
    _installed.clear()


def message_text(message: object) -> str:
    """A message from ``core/`` in the language of the window.

    A ``Message`` is built from its code and parameters (``core/messages.py``), a parameter
    that is a ``Message`` too; an exception gives the ``Message`` it carries. Anything else
    is shown as it is."""
    if isinstance(message, BaseException) and len(message.args) == 1:
        message = message.args[0] if isinstance(message.args[0], Message) else message
    if not isinstance(message, Message):
        return str(message)
    params = {
        name: message_text(value) if isinstance(value, Message) else value
        for name, value in message.params.items()
    }
    try:
        return QCoreApplication.translate("Message", TEMPLATES[message.code]).format(**params)
    except (KeyError, IndexError, ValueError):  # a translation with a broken field
        return str(message)
