"""A small field at the caret of the sequence view that takes the bases one types.

Typing never changes a sequence by itself: the first letter opens this field, Enter
takes what it holds (one undo step), Esc or leaving the field throws it away. Only the
nucleotide codes of the record's alphabet get in, as capitals; blanks and digits of a
pasted listing fall away.
"""

from __future__ import annotations

from collections.abc import Set

from PySide6.QtCore import QEvent, Qt, Signal
from PySide6.QtGui import QFocusEvent, QFontMetricsF, QKeyEvent, QValidator
from PySide6.QtWidgets import QLineEdit, QWidget

from gui.sequence_paint import sequence_font


class _BasesValidator(QValidator):
    def __init__(self, alphabet: Set[str], parent: QWidget) -> None:
        super().__init__(parent)
        self._alphabet = alphabet

    def validate(self, text: str, position: int) -> tuple[QValidator.State, str, int]:
        kept = []
        for index, char in enumerate(text):
            if char.isspace() or char.isdigit():
                if index < position:
                    position -= 1
                continue
            if char.upper() not in self._alphabet:
                return QValidator.State.Invalid, text, position
            kept.append(char.upper())
        return QValidator.State.Acceptable, "".join(kept), position


class InsertField(QLineEdit):
    """Emits :attr:`committed` with the bases on Enter, :attr:`discarded` on Esc or when
    the focus goes elsewhere; either way only once."""

    committed = Signal(str)
    discarded = Signal()

    def __init__(self, alphabet: Set[str], parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setFont(sequence_font())
        self.setValidator(_BasesValidator(alphabet, self))
        self.setPlaceholderText(self.tr("Bases"))
        self.setToolTip(self.tr("Enter inserts the bases, Esc discards them"))
        self._done = False
        self.textChanged.connect(self._fit_width)
        self._fit_width()

    def _fit_width(self) -> None:
        """As wide as the bases need, at least room for a dozen, at most the parent."""
        metrics = QFontMetricsF(self.font())
        text = self.text() or self.placeholderText()
        wanted = max(metrics.horizontalAdvance("M" * 12), metrics.horizontalAdvance(text))
        width = round(wanted) + 2 * metrics.averageCharWidth() + 8
        parent = self.parentWidget()
        if parent is not None:
            width = min(width, max(parent.width() - self.x() - 4, 60))
        self.resize(width, self.sizeHint().height())

    def event(self, event: QEvent) -> bool:
        # Enter and Esc belong to the field while it is open, not to window shortcuts.
        if (
            event.type() == QEvent.Type.ShortcutOverride
            and isinstance(event, QKeyEvent)
            and event.key() in (Qt.Key.Key_Escape, Qt.Key.Key_Return, Qt.Key.Key_Enter)
        ):
            event.accept()
            return True
        return super().event(event)

    def keyPressEvent(self, event: QKeyEvent) -> None:
        key = event.key()
        if key in (Qt.Key.Key_Return, Qt.Key.Key_Enter):
            self._finish(commit=True)
        elif key == Qt.Key.Key_Escape:
            self._finish(commit=False)
        else:
            super().keyPressEvent(event)

    def focusOutEvent(self, event: QFocusEvent) -> None:
        super().focusOutEvent(event)
        # The field's own menu (to paste) and a trip to another window (to copy bases
        # there) come back; only moving on within the window throws the bases away.
        if event.reason() not in (
            Qt.FocusReason.PopupFocusReason,
            Qt.FocusReason.ActiveWindowFocusReason,
        ):
            self._finish(commit=False)

    def discard(self) -> None:
        """Close without inserting, as Esc does."""
        self._finish(commit=False)

    def _finish(self, *, commit: bool) -> None:
        if self._done:
            return
        self._done = True
        self.hide()
        if commit and self.text():
            self.committed.emit(self.text())
        else:
            self.discarded.emit()
        self.deleteLater()
