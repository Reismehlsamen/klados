"""A line of text of which parts can be italic, bold, raised or lowered: gene names, for
example, whose first letters are italic, or the T7 of a promoter."""

from __future__ import annotations

from PySide6.QtCore import QMimeData, QSize, Qt, Signal
from PySide6.QtGui import QFocusEvent, QFont, QKeyEvent, QTextCharFormat, QTextCursor
from PySide6.QtWidgets import QTextEdit, QWidget

from gui.map_editor_edits import Run, Runs, Script

_ALIGNMENTS = {
    Script.NORMAL: QTextCharFormat.VerticalAlignment.AlignNormal,
    Script.SUPER: QTextCharFormat.VerticalAlignment.AlignSuperScript,
    Script.SUB: QTextCharFormat.VerticalAlignment.AlignSubScript,
}
_LINE_BREAK = chr(0x2028)  # how Qt writes one inside a paragraph
_SCRIPTS = {alignment: script for script, alignment in _ALIGNMENTS.items()}

#: What a keyboard lacks and labels of maps need.
SYMBOLS = "αβγδεκλμσφψωΔΩ′″°±×→←↔–•†™®"  # noqa: RUF001


class RunEdit(QTextEdit):
    """Edits the runs of a text in one line."""

    edited = Signal()
    finished = Signal(bool)  # whether to keep what was typed

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setAcceptRichText(False)
        self.setTabChangesFocus(True)
        self.setLineWrapMode(QTextEdit.LineWrapMode.NoWrap)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.document().setDocumentMargin(3)
        self.setUndoRedoEnabled(True)
        self._setting = False
        self.fit_height()
        self.textChanged.connect(self._on_text_changed)

    def fit_height(self) -> None:
        """Take the height of one line, after the font was set."""
        # Room for raised and lowered pieces besides the line itself.
        self.setFixedHeight(round(self.fontMetrics().height() * 1.25) + 2 * self.frameWidth() + 8)

    def sizeHint(self) -> QSize:
        return QSize(120, self.height())

    def set_runs(self, runs: Runs) -> None:
        self._setting = True
        self.clear()
        cursor = self.textCursor()
        for run in runs:
            text_format = QTextCharFormat()
            text_format.setFontWeight(QFont.Weight.Bold if run.bold else QFont.Weight.Normal)
            text_format.setFontItalic(run.italic)
            text_format.setVerticalAlignment(_ALIGNMENTS[run.script])
            cursor.insertText(run.text, text_format)
        self._setting = False

    def runs(self) -> Runs:
        result: list[Run] = []
        block = self.document().begin()
        while block.isValid():
            iterator = block.begin()
            while not iterator.atEnd():
                fragment = iterator.fragment()
                text_format = fragment.charFormat()
                run = Run(
                    fragment.text().replace(_LINE_BREAK, " "),
                    text_format.fontWeight() >= QFont.Weight.Bold.value,
                    text_format.fontItalic(),
                    _SCRIPTS.get(text_format.verticalAlignment(), Script.NORMAL),
                )
                if result and _alike(result[-1], run):
                    last = result.pop()
                    run = Run(last.text + run.text, run.bold, run.italic, run.script)
                result.append(run)
                iterator += 1
            block = block.next()
        return tuple(result)

    @property
    def has_selected_text(self) -> bool:
        return self.textCursor().hasSelection()

    def toggle_bold(self) -> None:
        bold = self.textCursor().charFormat().fontWeight() >= QFont.Weight.Bold.value
        text_format = QTextCharFormat()
        text_format.setFontWeight(QFont.Weight.Normal if bold else QFont.Weight.Bold)
        self._merge(text_format)

    def toggle_italic(self) -> None:
        text_format = QTextCharFormat()
        text_format.setFontItalic(not self.textCursor().charFormat().fontItalic())
        self._merge(text_format)

    def toggle_script(self, script: Script) -> None:
        now = _SCRIPTS.get(self.textCursor().charFormat().verticalAlignment(), Script.NORMAL)
        text_format = QTextCharFormat()
        text_format.setVerticalAlignment(_ALIGNMENTS[Script.NORMAL if now is script else script])
        self._merge(text_format)

    def insert_symbol(self, symbol: str) -> None:
        self.insertPlainText(symbol)

    def _merge(self, text_format: QTextCharFormat) -> None:
        cursor: QTextCursor = self.textCursor()
        cursor.mergeCharFormat(text_format)
        self.mergeCurrentCharFormat(text_format)

    def _on_text_changed(self) -> None:
        if not self._setting:
            self.edited.emit()

    # -- one line

    def insertFromMimeData(self, source: QMimeData) -> None:
        self.insertPlainText(" ".join(source.text().split("\n")))

    def keyPressEvent(self, event: QKeyEvent) -> None:
        key = event.key()
        if key in (Qt.Key.Key_Return, Qt.Key.Key_Enter):
            self.finished.emit(True)
        elif key == Qt.Key.Key_Escape:
            self.finished.emit(False)
        elif event.modifiers() == Qt.KeyboardModifier.ControlModifier and key == Qt.Key.Key_B:
            self.toggle_bold()
        elif event.modifiers() == Qt.KeyboardModifier.ControlModifier and key == Qt.Key.Key_I:
            self.toggle_italic()
        else:
            super().keyPressEvent(event)

    def focusOutEvent(self, event: QFocusEvent) -> None:
        super().focusOutEvent(event)
        if event.reason() not in (
            Qt.FocusReason.PopupFocusReason,
            Qt.FocusReason.ActiveWindowFocusReason,
        ):
            self.finished.emit(True)


def _alike(one: Run, other: Run) -> bool:
    return (one.bold, one.italic, one.script) == (other.bold, other.italic, other.script)
