"""Legends of the figure panels: one sentence on what a figure shows and under which
conditions, so that a picture taken from the screen says how it was made.

Plain functions without widgets; numbers are written as the rest of the window writes
them (``QLocale``), the words go through Qt's translation like every text.
"""

from __future__ import annotations

from PySide6.QtCore import QCoreApplication, QLocale

from core.analysis import CutFilter
from core.analysis.orf import OrfSettings
from core.model import Topology


def _tr(text: str) -> str:
    return QCoreApplication.translate("Legends", text)


def methylation_text(methylation: frozenset[str]) -> str:
    if not methylation:
        return _tr("methylation not taken into account")
    return _tr("{0} methylation taken into account").format(_tr(" and ").join(sorted(methylation)))


def enzyme_legend(enzyme_set: str, cut_filter: CutFilter, methylation: frozenset[str]) -> str:
    which = {
        CutFilter.UNIQUE: _tr("enzymes that cut once"),
        CutFilter.UP_TO_TWO: _tr("enzymes that cut once or twice"),
        CutFilter.UP_TO_THREE: _tr("enzymes that cut one to three times"),
        CutFilter.ALL: _tr("all enzymes that cut"),
        CutFilter.NONE: _tr("enzymes that do not cut"),
    }[cut_filter]
    return _tr("Cut sites of {0}, from the set “{1}”; {2}.").format(
        which, enzyme_set, methylation_text(methylation)
    )


def map_legend(
    name: str,
    length: int,
    topology: Topology,
    enzyme_set: str,
    cut_filter: CutFilter,
    methylation: frozenset[str],
    *,
    cuts_shown: bool = True,
    single_strand: bool = False,
) -> str:
    shape = _tr("circular") if topology is Topology.CIRCULAR else _tr("linear")
    unit = _tr("nt") if single_strand else _tr("bp")
    record = _tr("{0}, {1} {2}, {3}.").format(name, QLocale().toString(length), unit, shape)
    if not cuts_shown:
        return record
    return f"{record} {enzyme_legend(enzyme_set, cut_filter, methylation)}"


def sequence_legend(frames: int, orfs_shown: bool, *, single_strand: bool = False) -> str:
    strands = (
        _tr("One strand, 5'→3'.") if single_strand else _tr("Both strands, the top one 5'→3'.")
    )
    parts = [strands]
    if frames:
        parts.append(_tr("Translated in {0} frames.").format(frames))
    if orfs_shown:
        parts.append(_tr("ORFs outlined."))
    return " ".join(parts)


def orf_legend(settings: OrfSettings) -> str:
    starts = {
        "atg": _tr("from ATG"),
        "alternative": _tr("from ATG or an alternative start codon"),
        "any": _tr("from any codon"),
    }[settings.starts]
    text = _tr("ORFs of at least {0} codons {1} to a stop codon, genetic code {2}").format(
        settings.min_codons, starts, settings.table
    )
    if settings.include_open_ends:
        text += _tr("; open ends included")
    return f"{text}."


def primer_legend(profile_name: str, binding: int, total: int) -> str:
    text = _tr("Tm: SantaLucia, polymerase profile “{0}”.").format(profile_name)
    if not total:
        return text
    bind = _tr("{0} of {1} primers in the list bind this sequence.").format(
        QLocale().toString(binding), QLocale().toString(total)
    )
    return f"{bind} {text}"
