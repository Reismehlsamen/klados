"""Dialogs for entering bases and for creating or editing a feature."""

from __future__ import annotations

from PySide6.QtCore import QSize, Qt
from PySide6.QtGui import QColor, QFont
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QHBoxLayout,
    QHeaderView,
    QLineEdit,
    QTableWidget,
    QTableWidgetItem,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from core.io import parse_location
from core.model import Feature, Location, Qualifier, Strand
from gui.dialog_frame import StepDialog, form_layout, hint, page, section
from gui.icons import icon
from gui.panel import Segments
from gui.spacing import SPACE_S, SPACE_XS
from gui.table_style import style_table
from gui.theme import current_tokens

# Feature keys of the INSDC feature table that are common on plasmids; any other key can
# be typed in.
COMMON_FEATURE_TYPES = (
    "CDS",
    "gene",
    "promoter",
    "terminator",
    "rep_origin",
    "primer_bind",
    "misc_feature",
    "RBS",
    "regulatory",
    "protein_bind",
    "sig_peptide",
    "mat_peptide",
    "exon",
    "intron",
    "5'UTR",
    "3'UTR",
    "polyA_signal",
    "enhancer",
    "LTR",
    "repeat_region",
    "misc_recomb",
    "oriT",
    "tRNA",
    "rRNA",
    "ncRNA",
)


class FeatureDialog(StepDialog):
    """Creates a feature or edits an existing one, on one page."""

    def __init__(
        self,
        sequence_length: int,
        circular: bool,
        feature: Feature | None = None,
        location: Location | None = None,
        parent: QWidget | None = None,
    ) -> None:
        super().__init__(self.tr("Edit Feature") if feature else self.tr("New Feature"), parent)
        self._length = sequence_length
        self._circular = circular
        self._result: Feature | None = None

        # The name is the qualifier the label comes from; it keeps its place among the
        # qualifiers, so that editing a feature without changing anything changes nothing.
        self._name_key = (feature.label_key if feature else None) or "label"
        others: list[Qualifier] = []
        self._name_position = 0
        name = ""
        taken = False
        for qualifier in feature.qualifiers if feature else ():
            if not taken and feature.label_key and qualifier.key == self._name_key:
                name = qualifier.value
                self._name_position = len(others)
                taken = True
            else:
                others.append(qualifier)
        if feature is not None:
            location = feature.location

        self.name_edit = QLineEdit(name)
        self.name_edit.setPlaceholderText(self.tr("Name"))
        name_font = QFont(self.name_edit.font())
        name_font.setPointSizeF(name_font.pointSizeF() * 1.3)
        name_font.setWeight(QFont.Weight.DemiBold)
        self.name_edit.setFont(name_font)
        self.type_combo = QComboBox()
        self.type_combo.setEditable(True)
        self.type_combo.addItems(COMMON_FEATURE_TYPES)
        self.type_combo.setCurrentText(feature.type if feature else "misc_feature")
        self.type_combo.setMinimumWidth(200)

        self.location_edit = QLineEdit()
        self.location_edit.setPlaceholderText(self.tr("for example 11..40 or join(111..120,1..10)"))
        self.location_edit.setMinimumWidth(320)
        # The location is checked while it is typed, under the field.
        self.location_hint = hint()
        hint_palette = self.location_hint.palette()
        hint_palette.setColor(
            self.location_hint.foregroundRole(), QColor(current_tokens(hint_palette).warn_text)
        )
        self.location_hint.setPalette(hint_palette)
        self.location_hint.hide()

        # The strand is a choice of two, in the segments of the document head.
        self.strand_switch = Segments([self.tr("Forward"), self.tr("Reverse")])
        self.forward_button, self.reverse_button = self.strand_switch.buttons
        self.forward_button.setChecked(True)
        if location is not None:
            if location.strand is None:
                # Parts on both strands: the notation itself says which is where.
                self.location_edit.setText(location.to_insdc())
                self.strand_switch.setEnabled(False)
            else:
                self.location_edit.setText(location.on_top_strand().to_insdc())
                self.reverse_button.setChecked(location.strand is Strand.REVERSE)
        self.location_edit.textChanged.connect(self._check_location)

        self.qualifier_table = QTableWidget(0, 2)
        self.qualifier_table.setHorizontalHeaderLabels([self.tr("Qualifier"), self.tr("Value")])
        style_table(self.qualifier_table)
        self.qualifier_table.setEditTriggers(
            QAbstractItemView.EditTrigger.DoubleClicked
            | QAbstractItemView.EditTrigger.EditKeyPressed
            | QAbstractItemView.EditTrigger.AnyKeyPressed
        )
        header = self.qualifier_table.horizontalHeader()
        header.setSectionResizeMode(0, QHeaderView.ResizeMode.Interactive)
        header.setSectionResizeMode(1, QHeaderView.ResizeMode.Stretch)
        self.qualifier_table.setColumnWidth(0, 140)
        for qualifier in others:
            self._add_row(qualifier.key, qualifier.value)
        add_button = self._icon_button("add", self.tr("Add Qualifier"))
        add_button.clicked.connect(self._add_empty_row)
        remove_button = self._icon_button("delete", self.tr("Remove Qualifier"))
        remove_button.clicked.connect(self._remove_current_row)
        qualifier_row = QHBoxLayout()
        qualifier_row.setSpacing(SPACE_XS)
        qualifier_row.addWidget(section(self.tr("Qualifiers")))
        qualifier_row.addStretch(1)
        qualifier_row.addWidget(add_button, alignment=Qt.AlignmentFlag.AlignBottom)
        qualifier_row.addWidget(remove_button, alignment=Qt.AlignmentFlag.AlignBottom)

        # Errors other than the location's stand in the footer.
        self.error_label = self.message

        location_column = QVBoxLayout()
        location_column.setSpacing(SPACE_XS)
        location_column.addWidget(self.location_edit)
        location_column.addWidget(self.location_hint)
        form = form_layout()
        form.addRow(self.tr("Type"), self.type_combo)
        form.addRow(self.tr("Location"), location_column)
        form.addRow(self.tr("Strand"), self.strand_switch)
        body, layout = page(self.name_edit)
        layout.addSpacing(SPACE_S)
        layout.addLayout(form)
        layout.addSpacing(SPACE_S)
        layout.addLayout(qualifier_row)
        layout.addWidget(self.qualifier_table, stretch=1)
        self.add_step(
            self.tr("Feature"),
            body,
            help=self.tr(
                "The location as in GenBank, counted from 1: 11..40, or "
                "join(111..120,1..10) across the origin of a circular sequence. A "
                "location with parts on both strands names the strand itself.\n\n"
                "Double-click a qualifier to change it."
            ),
            next_text=self.tr("Apply") if feature else self.tr("Add Feature"),
        )
        self.resize(600, 520)
        self.name_edit.setFocus()

    def feature(self) -> Feature:
        """The feature as entered. Only valid after the dialog was accepted."""
        if self._result is None:
            raise ValueError("the dialog was not accepted")
        return self._result

    def accept(self) -> None:
        self._check_location()
        try:
            self._result = self._build()
        except ValueError as exc:
            # An error in the location already stands under its field.
            self.set_message("" if self.location_hint.text() else str(exc), warning=True)
            return
        super().accept()

    def _build(self) -> Feature:
        feature_type = self.type_combo.currentText().strip()
        if not feature_type or len(feature_type.split()) != 1:
            raise ValueError(self.tr("Enter a feature type without blanks, for example CDS."))

        location = parse_location(self.location_edit.text(), self._length, circular=self._circular)
        reverse = self.strand_switch.isEnabled() and self.reverse_button.isChecked()
        if reverse and location.strand is Strand.FORWARD:
            location = location.on_strand(Strand.REVERSE)

        qualifiers = []
        for row in range(self.qualifier_table.rowCount()):
            key = self._cell(row, 0).strip()
            if not key:
                continue
            if len(key.split()) != 1:
                raise ValueError(self.tr("Qualifier names cannot contain blanks: {0}").format(key))
            qualifiers.append(Qualifier(key, self._cell(row, 1).strip()))
        name = self.name_edit.text().strip()
        if name:
            position = min(self._name_position, len(qualifiers))
            qualifiers.insert(position, Qualifier(self._name_key, name))
        return Feature(feature_type, location, tuple(qualifiers))

    def _check_location(self) -> None:
        text = self.location_edit.text().strip()
        message = ""
        if text:
            try:
                parse_location(text, self._length, circular=self._circular)
            except ValueError as exc:
                message = str(exc)
        self.location_hint.setText(message)
        self.location_hint.setVisible(bool(message))

    def _icon_button(self, name: str, tooltip: str) -> QToolButton:
        button = QToolButton()
        button.setIcon(icon(name))
        button.setIconSize(QSize(16, 16))
        button.setAutoRaise(True)
        button.setToolTip(tooltip)
        return button

    def _add_empty_row(self) -> None:
        self._add_row("", "")
        row = self.qualifier_table.rowCount() - 1
        self.qualifier_table.setCurrentCell(row, 0)
        self.qualifier_table.editItem(self.qualifier_table.item(row, 0))

    def _cell(self, row: int, column: int) -> str:
        item = self.qualifier_table.item(row, column)
        return item.text() if item is not None else ""

    def _add_row(self, key: str, value: str) -> None:
        row = self.qualifier_table.rowCount()
        self.qualifier_table.insertRow(row)
        self.qualifier_table.setItem(row, 0, QTableWidgetItem(key))
        self.qualifier_table.setItem(row, 1, QTableWidgetItem(value))

    def _remove_current_row(self) -> None:
        row = self.qualifier_table.currentRow()
        if row >= 0:
            self.qualifier_table.removeRow(row)
