"""Legends of the figure panels name the conditions a figure was drawn under."""

from __future__ import annotations

from PySide6.QtCore import QLocale

from core.analysis import CutFilter
from core.analysis.orf import OrfSettings
from core.model import Topology
from gui.legends import map_legend, orf_legend, primer_legend, sequence_legend


def test_map_legend_names_conditions() -> None:
    text = map_legend(
        "pDemo",
        4361,
        Topology.CIRCULAR,
        "Commercial, 6+",
        CutFilter.UNIQUE,
        frozenset({"Dam", "Dcm"}),
    )
    assert text == (
        f"pDemo, {QLocale().toString(4361)} bp, circular. Cut sites of enzymes that cut "
        "once, from the set “Commercial, 6+”; Dam and Dcm methylation taken into account."
    )
    linear = map_legend("x", 10, Topology.LINEAR, "All", CutFilter.ALL, frozenset())
    assert "linear" in linear and "methylation not taken into account" in linear


def test_orf_legend_names_minimum_and_starts() -> None:
    text = orf_legend(OrfSettings(min_codons=75, starts="atg", table=11))
    assert text == "ORFs of at least 75 codons from ATG to a stop codon, genetic code 11."
    assert "open ends" in orf_legend(OrfSettings(starts="any", include_open_ends=True))


def test_primer_legend_names_profile_and_method() -> None:
    assert primer_legend("Q5", 0, 0) == "Tm: SantaLucia, polymerase profile “Q5”."
    assert primer_legend("Q5", 2, 3) == (
        "2 of 3 primers in the list bind this sequence. Tm: SantaLucia, polymerase profile “Q5”."
    )


def test_sequence_legend_names_frames_and_orfs() -> None:
    assert sequence_legend(0, False) == "Both strands, the top one 5'→3'."
    assert "6 frames" in sequence_legend(6, True)
    assert "ORFs outlined" in sequence_legend(3, True)


def test_legends_follow_a_single_strand() -> None:
    assert sequence_legend(0, False, single_strand=True) == "One strand, 5'→3'."
    legend = map_legend(
        "r", 20, Topology.LINEAR, "Set", CutFilter.UNIQUE, frozenset(), single_strand=True
    )
    assert "20 nt, linear." in legend


def test_map_legend_without_cut_sites() -> None:
    legend = map_legend(
        "r", 20, Topology.LINEAR, "Set", CutFilter.UNIQUE, frozenset(), cuts_shown=False
    )
    assert legend == "r, 20 bp, linear."
