"""The head of a file's tab: the record shown and what can be done with it.

Left: the name, its facts ("4,361 bp · circular · DNA · ..."), which record of the file
(only when it has several; this replaces the list of records), what kind of record it is,
each chooser with its label, the description and the ORF notice. Right: show the map, the
sequence or both (a record without a map, such as a primer, shows its sequence alone and
says so), the four tasks (primers, digest and gel, cloning, aligning reads), exporting the
panels as a figure and undo/redo.
"""

from __future__ import annotations

from collections.abc import Sequence

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QAction, QFont
from PySide6.QtWidgets import (
    QComboBox,
    QHBoxLayout,
    QLabel,
    QMenu,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from core.analysis import RecordKind
from gui.fonts import FIGURE_FAMILY
from gui.icons import icon
from gui.panel import ChipLabel, Segments, secondary
from gui.spacing import SPACE_M, SPACE_S, SPACE_XS

VIEWS = ("map", "sequence", "both")


class DocumentHeader(QWidget):
    record_chosen = Signal(int)
    kind_chosen = Signal(object)  # a RecordKind
    view_chosen = Signal(str)  # one of VIEWS

    def __init__(
        self,
        kinds: dict[RecordKind, str],
        primers: QAction,
        digest: QAction,
        cloning: Sequence[QAction],
        reads: QAction,
        figure: QAction,
        undo: QAction,
        redo: QAction,
        parent: QWidget | None = None,
    ) -> None:
        super().__init__(parent)
        self.name_label = QLabel()
        name_font = QFont(FIGURE_FAMILY)
        name_font.setPointSizeF(self.font().pointSizeF() * 1.6)
        name_font.setWeight(QFont.Weight.DemiBold)
        self.name_label.setFont(name_font)
        self.details_label = ChipLabel()
        self.description_label = QLabel()
        self.description_label.setWordWrap(True)
        # Says when a frame of a circle has no stop codon and so no ORF (orf_notice).
        self.orf_notice_label = secondary(QLabel())
        self.orf_notice_label.setWordWrap(True)
        self.orf_notice_label.hide()
        for label in (self.name_label, self.description_label):
            label.setTextFormat(Qt.TextFormat.PlainText)
            label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)

        self.record_combo = QComboBox()
        self.record_combo.setAccessibleName(self.tr("Record"))
        self.record_combo.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToContents)
        self.record_combo.currentIndexChanged.connect(self.record_chosen)
        self.record_combo.hide()
        # Labelled, so that the choosers do not read as switches of the view.
        self.record_label = self._label(self.tr("Record"), self.record_combo)
        self.record_label.hide()
        self.kind_combo = QComboBox()
        for kind, text in kinds.items():
            self.kind_combo.addItem(text, kind)
        self.kind_combo.activated.connect(
            lambda row: self.kind_chosen.emit(self.kind_combo.itemData(row))
        )
        self.kind_combo.setAccessibleName(self.tr("Record type"))
        self.kind_combo.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToContents)
        kind_label = self._label(self.tr("Type"), self.kind_combo)

        self.views = Segments([self.tr("Map"), self.tr("Sequence"), self.tr("Both")])
        self.view_buttons = dict(zip(VIEWS, self.views.buttons, strict=True))
        for button, tip in zip(
            self.views.buttons,
            (
                self.tr("Show the map"),
                self.tr("Show the sequence"),
                self.tr("Show map and sequence"),
            ),
            strict=True,
        ):
            button.setToolTip(tip)
        self.views.chosen.connect(self._choose_view)
        self.set_view("both")

        primers.setIconText(self.tr("Primers"))
        digest.setIconText(self.tr("Digest && Gel"))
        reads.setIconText(self.tr("Align Reads"))
        self.task_buttons = {
            "primers": self._task_button(primers, "primer"),
            "digest": self._task_button(digest, "gel"),
            "cloning": self._task_button(None, "cloning"),
            "reads": self._task_button(reads, "reads"),
        }
        cloning_button = self.task_buttons["cloning"]
        cloning_button.setText(self.tr("Cloning"))
        cloning_button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        menu = QMenu(cloning_button)
        menu.addActions(list(cloning))
        cloning_button.setMenu(menu)
        figure_button = self._task_button(figure, None)
        undo_buttons = [self._task_button(action, None) for action in (undo, redo)]
        for button in undo_buttons:
            button.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonIconOnly)

        name_row = QHBoxLayout()
        name_row.setSpacing(SPACE_S)
        name_row.addWidget(self.name_label)
        name_row.addSpacing(SPACE_S)
        name_row.addWidget(self.record_label)
        name_row.addWidget(self.record_combo)
        name_row.addSpacing(SPACE_S)
        name_row.addWidget(kind_label)
        name_row.addWidget(self.kind_combo)
        name_row.addStretch(1)
        left = QVBoxLayout()
        left.setSpacing(SPACE_XS)
        left.addLayout(name_row)
        left.addWidget(self.details_label)
        left.addWidget(self.description_label)
        left.addWidget(self.orf_notice_label)

        # Two rows, so that the head stays as narrow as before beside the file tree: the
        # tasks and undo/redo; under them what concerns the panels, the view and the figure.
        tasks = QHBoxLayout()
        tasks.setSpacing(SPACE_XS)
        for button in self.task_buttons.values():
            tasks.addWidget(button)
        tasks.addSpacing(SPACE_M)
        for button in undo_buttons:
            tasks.addWidget(button)
        panels = QHBoxLayout()
        panels.setSpacing(SPACE_M)
        panels.addStretch(1)
        panels.addWidget(self.views)
        panels.addWidget(figure_button)
        right = QVBoxLayout()
        right.setSpacing(SPACE_XS)
        right.addLayout(tasks)
        right.addLayout(panels)

        layout = QHBoxLayout(self)
        layout.setContentsMargins(SPACE_XS, 0, SPACE_XS, 0)
        layout.setSpacing(SPACE_M)
        layout.addLayout(left, stretch=1)
        layout.addLayout(right)
        layout.setAlignment(right, Qt.AlignmentFlag.AlignTop)

    @staticmethod
    def _label(text: str, chooser: QComboBox) -> QLabel:
        label = secondary(QLabel(text))
        label.setBuddy(chooser)
        return label

    def _task_button(self, action: QAction | None, icon_name: str | None) -> QToolButton:
        button = QToolButton()
        button.setAutoRaise(True)
        button.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        if action is None:
            button.setIcon(icon(icon_name))
            return button
        if icon_name is not None:
            action.setIcon(icon(icon_name))  # the button takes it from its action
        button.setDefaultAction(action)
        return button

    def set_records(self, names: Sequence[str], current: int) -> None:
        """The records of the file, by name; the chooser only shows for several."""
        self.record_combo.blockSignals(True)
        self.record_combo.clear()
        self.record_combo.addItems(list(names))
        self.record_combo.setCurrentIndex(current)
        self.record_combo.blockSignals(False)
        self.record_combo.setVisible(len(names) > 1)
        self.record_label.setVisible(len(names) > 1)

    def _choose_view(self, number: int) -> None:
        # Without a map "Sequence" is pressed for show: a click on it keeps the file's choice.
        if self.view_buttons["map"].isEnabled():
            self.view_chosen.emit(VIEWS[number])

    def set_view(self, view: str, map_shown: bool = True) -> None:
        """The view chosen for the file; a record without a map (a primer, a read) shows
        the sequence alone, and the switch says so instead of the choice it keeps."""
        for name in ("map", "both"):
            self.view_buttons[name].setEnabled(map_shown)
        self.view_buttons[view if map_shown else "sequence"].setChecked(True)
