"""Texts for cut sites and the ends they leave, as the map, the sequence view, the enzyme
table and the fragment table show them.

One place for these texts, so that an end reads the same everywhere: ``5' AATT``,
``3' TGCA`` or ``blunt``. The overhang is the one :class:`core.analysis.CutSite` holds
(top strand), except for the ends of a fragment, which are read on the strand that
protrudes (see ``core/analysis/digest.py``).
"""

from __future__ import annotations

from PySide6.QtCore import QCoreApplication

from core.analysis import CutSite, EndKind, Enzyme


def _tr(text: str) -> str:
    return QCoreApplication.translate("CutText", text)


def end_text(end_kind: EndKind, overhang: str) -> str:
    """An end from its kind and overhang, for example ``5' AATT`` or ``blunt``."""
    if not overhang:
        return _tr("blunt")
    return f"{end_kind.value} {overhang}"


def ends_text(cut: CutSite) -> str:
    """The ends a cut leaves, for example ``5' AATT`` or ``blunt``."""
    return end_text(cut.end_kind, cut.overhang)


def enzyme_ends(enzyme: Enzyme, cuts: list[CutSite]) -> str:
    """The ends an enzyme leaves: ``5' AATT`` if all its cuts leave the same overhang,
    ``5', 4 nt`` if they differ (or it does not cut), ``blunt``."""
    if enzyme.end_kind is EndKind.BLUNT:
        return _tr("blunt")
    overhangs = {cut.overhang for cut in cuts}
    if len(overhangs) == 1:
        return f"{enzyme.end_kind.value} {overhangs.pop()}"
    return f"{enzyme.end_kind.value}, {enzyme.overhang} nt"


def fragment_end_text(cut: CutSite | None, overhang: str) -> str:
    """One end of a fragment: the enzyme that made it and what it left, for example
    ``EcoRI  5' AATT`` or ``SmaI  blunt``. ``overhang`` is that of this end, read on the
    strand that protrudes."""
    if cut is None:
        return _tr("end of the molecule")
    if not overhang:
        return cut.enzyme.name + "  " + _tr("blunt")
    return f"{cut.enzyme.name}  {cut.end_kind.value} {overhang}"


def cut_tooltip(cut: CutSite) -> str:
    """What a tooltip says about a cut site, in the map and in the sequence view."""
    enzyme = cut.enzyme
    lines = [
        f"{enzyme.name}  {enzyme.notation}",
        _tr("Site {0}").format(cut.site.to_insdc()),
        _tr("Ends: {0}").format(ends_text(cut)),
    ]
    if cut.methylation.reason:
        lines.append(cut.methylation.reason)
    return "\n".join(lines)
