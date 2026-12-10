"""Asks which reads of a file to show, when the file holds more than one.

A FASTA file from a sequencing service often holds a whole plate; only some of its reads
belong to the record at hand. The dialog only collects the choice; the window adds the
reads.
"""

from __future__ import annotations

from collections.abc import Sequence

from PySide6.QtCore import QLocale, Qt
from PySide6.QtWidgets import (
    QHBoxLayout,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QWidget,
)

from core.model import Trace
from gui.dialog_frame import StepDialog, hint, page
from gui.panel import ChipLabel

FILTER_FROM = 10  # a list this long gets a search field


class ReadChoiceDialog(StepDialog):
    def __init__(
        self, file_name: str, traces: Sequence[Trace], parent: QWidget | None = None
    ) -> None:
        locale = QLocale()
        traces = tuple(traces)
        super().__init__(
            self.tr("Choose Reads"),
            parent,
            facts=ChipLabel.CHIP_SEPARATOR.join(
                [file_name, self.tr("{0} reads").format(locale.toString(len(traces)))]
            ),
        )
        self.traces = traces

        self.filter_edit = QLineEdit()
        self.filter_edit.setPlaceholderText(self.tr("Filter by name"))
        self.filter_edit.setClearButtonEnabled(True)
        self.filter_edit.textChanged.connect(self._filter)
        self.filter_edit.setVisible(len(self.traces) >= FILTER_FROM)

        self.list = QListWidget()
        for trace in self.traces:
            item = QListWidgetItem(trace.name)
            item.setFlags(item.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            item.setCheckState(Qt.CheckState.Checked)
            item.setToolTip(self.tr("{0} bases").format(locale.toString(len(trace))))
            self.list.addItem(item)
        self.list.itemChanged.connect(lambda _: self._update())
        self.list.itemActivated.connect(self._toggle)

        all_button = QPushButton(self.tr("Select All"))
        all_button.clicked.connect(lambda: self._check_shown(Qt.CheckState.Checked))
        none_button = QPushButton(self.tr("Select None"))
        none_button.clicked.connect(lambda: self._check_shown(Qt.CheckState.Unchecked))
        for button in (all_button, none_button):
            button.setAutoDefault(False)
        self.count_label = hint()
        row = QHBoxLayout()
        row.addWidget(all_button)
        row.addWidget(none_button)
        row.addStretch(1)
        row.addWidget(self.count_label)

        body, layout = page(self.filter_edit, self.list)
        layout.setStretch(1, 1)
        layout.addLayout(row)
        self.add_step(
            self.tr("Reads"),
            body,
            help=self.tr(
                "A file from a sequencing service often holds a whole plate. Tick the "
                "reads that belong to this record; they are aligned against it."
            ),
        )
        self.resize(460, 520)
        self._update()

    def chosen(self) -> tuple[Trace, ...]:
        """The reads that are ticked, in the order of the file."""
        return tuple(
            trace
            for row, trace in enumerate(self.traces)
            if self.list.item(row).checkState() == Qt.CheckState.Checked
        )

    def _check_shown(self, state: Qt.CheckState) -> None:
        """Tick or untick the reads the filter shows."""
        self.list.blockSignals(True)
        for row in range(self.list.count()):
            item = self.list.item(row)
            if not item.isHidden():
                item.setCheckState(state)
        self.list.blockSignals(False)
        self._update()

    def _toggle(self, item: QListWidgetItem) -> None:
        checked = item.checkState() == Qt.CheckState.Checked
        item.setCheckState(Qt.CheckState.Unchecked if checked else Qt.CheckState.Checked)

    def _filter(self, text: str) -> None:
        needle = text.strip().casefold()
        for row in range(self.list.count()):
            item = self.list.item(row)
            item.setHidden(bool(needle) and needle not in item.text().casefold())

    def _update(self) -> None:
        count = len(self.chosen())
        self.count_label.setText(
            self.tr("{0} of {1} chosen").format(
                QLocale().toString(count), QLocale().toString(len(self.traces))
            )
        )
        self.set_next_text(
            0, self.tr("Add 1 Read") if count == 1 else self.tr("Add {0} Reads").format(count)
        )
        self.next_button.setEnabled(count > 0)
