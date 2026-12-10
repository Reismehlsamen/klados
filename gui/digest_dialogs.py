"""Dialog for the virtual digest: which enzymes go on the gel.

It only collects input; the lanes themselves are kept by the main window.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping

from PySide6.QtWidgets import QCheckBox, QLabel, QWidget

from core.analysis import Enzyme, standard_lanes
from gui.dialog_frame import StepDialog, hint, page
from gui.enzyme_dialogs import EnzymePicker
from gui.panel import ChipLabel
from gui.spacing import SPACE_S

_CHIPS = 4  # more ticked enzymes than this are counted in the header, not listed


class LaneDialog(StepDialog):
    """Tick the enzymes of a digest.

    With ``propose`` the dialog asks for the enzymes of a whole gel and then, in a second
    step, offers the usual lanes: uncut, each enzyme alone, all together. Without it the
    enzymes are those of one lane, on one page; none ticked means the uncut molecule.
    ``action`` names the primary button.
    """

    ENZYMES, LANES = range(2)

    def __init__(
        self,
        enzymes: Iterable[Enzyme],
        counts: Mapping[str, int],
        *,
        chosen: Iterable[str] = (),
        propose: bool = False,
        title: str = "",
        action: str = "",
        parent: QWidget | None = None,
    ) -> None:
        super().__init__(title or self.tr("Choose Enzymes"), parent)
        self._propose = propose

        self.picker = EnzymePicker(enzymes, chosen, counts)
        self.uncut_box = QCheckBox(self.tr("A lane with the uncut molecule"))
        self.singles_box = QCheckBox(self.tr("A lane for each enzyme alone"))
        self.together_box = QCheckBox(self.tr("A lane with all enzymes together"))
        self.summary_label = hint()
        self.preview_label = QLabel()  # the lanes in the order of the gel

        enzymes_page, enzymes_layout = page(self.picker)
        enzymes_layout.setStretch(0, 1)
        enzymes_help = self.tr(
            "The count says how often an enzyme cuts this sequence; sites that "
            "methylation blocks do not count. Ticked enzymes stay in the list whatever "
            "the filters say."
        )
        if propose:
            self.add_step(self.tr("Enzymes"), enzymes_page, help=enzymes_help)
            lanes_page, lanes_layout = page(self.uncut_box, self.singles_box, self.together_box)
            lanes_layout.addSpacing(SPACE_S)
            lanes_layout.addWidget(self.summary_label)
            lanes_layout.addWidget(self.preview_label)
            lanes_layout.addStretch(1)
            self.add_step(
                self.tr("Lanes"),
                lanes_page,
                help=self.tr(
                    "The gel shows the lanes next to the ladder: the uncut molecule, each "
                    "enzyme alone, then all enzymes together."
                ),
                next_text=action or self.tr("Digest"),
            )
        else:
            enzymes_layout.addWidget(self.summary_label)
            self.add_step(
                self.tr("Enzymes"),
                enzymes_page,
                help=enzymes_help,
                next_text=action or self.tr("OK"),
            )
        for box in (self.uncut_box, self.singles_box, self.together_box):
            box.setChecked(True)
            box.setVisible(propose)
            box.toggled.connect(self._update)

        self.picker.changed.connect(self._update)
        self.step_changed.connect(lambda _step: self._update())
        self.resize(600, 640)
        self._update()
        self.picker.filter_edit.setFocus()

    def enzymes(self) -> list[Enzyme]:
        """The ticked enzymes, by name."""
        return self.picker.chosen()

    def lanes(self) -> list[tuple[Enzyme, ...]]:
        """The lanes asked for; each is the tuple of its enzymes, empty for uncut."""
        if not self._propose:
            return [tuple(self.enzymes())]
        return standard_lanes(
            self.enzymes(),
            uncut=self.uncut_box.isChecked(),
            singles=self.singles_box.isChecked(),
            together=self.together_box.isChecked(),
        )

    def _update(self) -> None:
        names = [enzyme.name for enzyme in self.enzymes()]
        self.set_facts(
            ChipLabel.CHIP_SEPARATOR.join(names)
            if len(names) <= _CHIPS
            else self.tr("{0} enzymes").format(len(names))
        )
        lanes = self.lanes()
        if self._propose:
            self.summary_label.setText(self.tr("{0} lanes next to the ladder").format(len(lanes)))
            self.preview_label.setText(
                "\n".join(
                    f"{number}   " + (" + ".join(e.name for e in lane) or self.tr("Uncut"))
                    for number, lane in enumerate(lanes, 1)
                )
            )
        else:
            self.summary_label.setText(self.tr("Nothing ticked: the uncut molecule"))
            self.summary_label.setVisible(not names)
        # Moving on to the lanes needs no lane yet; the last step needs one.
        self.next_button.setEnabled(bool(lanes) or not self.is_last_step())
        if names:
            self.set_message("")
