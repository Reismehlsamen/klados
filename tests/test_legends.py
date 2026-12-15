"""Legends of the figure panels name the conditions a figure was drawn under."""

from __future__ import annotations

from PySide6.QtCore import QLocale

from core.model import Topology
from gui.legends import map_legend, primer_legend, sequence_legend


def test_map_legend_names_record_and_methylation() -> None:
    text = map_legend("pDemo", 4361, Topology.CIRCULAR, frozenset({"Dam", "Dcm"}))
    assert text == (
        f"pDemo, {QLocale().toString(4361)} bp, circular. "
        "Dam and Dcm methylation taken into account."
    )
    linear = map_legend("x", 10, Topology.LINEAR, frozenset())
    assert linear == "x, 10 bp, linear. Methylation not taken into account."


def test_primer_legend_names_profile_and_method() -> None:
    assert primer_legend("Q5", 0, 0) == "Tm: SantaLucia, polymerase profile “Q5”."
    assert primer_legend("Q5", 2, 3) == (
        "2 of 3 primers in the list bind this sequence. Tm: SantaLucia, polymerase profile “Q5”."
    )


def test_sequence_legend_only_says_what_the_view_cannot() -> None:
    assert sequence_legend() == ""
    assert sequence_legend(True) == ""
    assert sequence_legend(False) == "No CDS or ORF to translate."


def test_map_legend_follows_a_single_strand() -> None:
    legend = map_legend("r", 20, Topology.LINEAR, frozenset(), single_strand=True)
    assert "20 nt, linear." in legend


def test_map_legend_without_cut_sites() -> None:
    legend = map_legend("r", 20, Topology.LINEAR, frozenset(), cuts_shown=False)
    assert legend == "r, 20 bp, linear."
