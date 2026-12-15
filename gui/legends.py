"""Legends of the figure panels: one sentence on what a figure shows and under which
conditions, so that a picture taken from the screen says how it was made.

Plain functions without widgets; numbers are written as the rest of the window writes
them (``QLocale``), the words go through Qt's translation like every text.
"""

from __future__ import annotations

from PySide6.QtCore import QCoreApplication, QLocale

from core.model import Topology


def _tr(text: str) -> str:
    return QCoreApplication.translate("Legends", text)


def methylation_legend(methylation: frozenset[str]) -> str:
    if not methylation:
        return _tr("Methylation not taken into account.")
    return _tr("{0} methylation taken into account.").format(_tr(" and ").join(sorted(methylation)))


def map_legend(
    name: str,
    length: int,
    topology: Topology,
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
    return f"{record} {methylation_legend(methylation)}"


def sequence_legend(genes: bool | None = None) -> str:
    """Only what the view cannot show itself: that translation in their own frame found
    nothing. ``genes``: whether there are genes to translate, ``None`` if not asked for."""
    return _tr("No CDS or ORF to translate.") if genes is False else ""


def primer_legend(profile_name: str, binding: int, total: int) -> str:
    text = _tr("Tm: SantaLucia, polymerase profile “{0}”.").format(profile_name)
    if not total:
        return text
    bind = _tr("{0} of {1} primers in the list bind this sequence.").format(
        QLocale().toString(binding), QLocale().toString(total)
    )
    return f"{bind} {text}"
