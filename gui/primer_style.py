"""How primer binding sites are named and described in the map and the sequence view.

A binding site that is only computed (from the primer list) is drawn outlined in the
text colour, never filled, so that it cannot be taken for an annotated ``primer_bind``
feature, which is filled in the colour of its class. Its arrow points to the 3' end,
where the polymerase starts.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

from PySide6.QtCore import QCoreApplication, QLocale

from core.analysis.primer import BindingSite
from core.model import Location, Strand


def _tr(text: str) -> str:
    return QCoreApplication.translate("Primers", text)


@dataclass(frozen=True, slots=True)
class PrimerSite:
    """A binding site of a primer from the list, as the views show it.

    ``tm`` is the Tm of the annealed part under the current conditions, None for a
    degenerate primer. ``primer_index`` is the primer's place in the primer list.
    """

    name: str
    site: BindingSite
    tm: float | None
    primer_index: int = -1

    @property
    def location(self) -> Location:
        return self.site.location


#: How many sites of one primer are named before the rest are only counted.
SITES_NAMED = 4


def sites_text(sites: Sequence[BindingSite]) -> str:
    """Where the 3' ends lie, with an arrow for the direction: ``→ 105, ← 1256``. A site
    with mismatches is marked with a star, and beyond the first few sites only counted."""
    if not sites:
        return "\u2013"
    parts = []
    for site in sites[:SITES_NAMED]:
        arrow = "\u2192" if site.strand is Strand.FORWARD else "\u2190"
        note = "*" if site.mismatches else ""
        parts.append(f"{arrow} {QLocale().toString(site.three_prime_end)}{note}")
    if len(sites) > SITES_NAMED:
        parts.append(_tr("+{0} more").format(QLocale().toString(len(sites) - SITES_NAMED)))
    return ", ".join(parts)


def primer_site_label(mark: PrimerSite) -> str:
    return mark.name


def tm_text(tm: float | None) -> str:
    """``61.3 °C``, or a dash for a degenerate primer."""
    if tm is None:
        return "\u2013"
    return f"{QLocale().toString(tm, 'f', 1)} °C"


def primer_site_tooltip(mark: PrimerSite) -> str:
    """Name, strand, place, the annealed part with its Tm, tail and mismatches."""
    site = mark.site
    strand = _tr("forward") if site.strand is Strand.FORWARD else _tr("reverse")
    lines = [
        _tr("Primer {0} ({1})").format(mark.name, strand),
        site.location.to_insdc(),
        _tr("Anneals with {0} bases, Tm {1}").format(len(site.annealed), tm_text(mark.tm)),
    ]
    if site.tail:
        lines.append(_tr("5' tail of {0} bases: {1}").format(len(site.tail), site.tail.lower()))
    if site.mismatches:
        positions = ", ".join(str(len(site.tail) + p + 1) for p in site.mismatches)
        lines.append(_tr("Mismatches at primer positions {0}").format(positions))
    lines.append(_tr("Found from the primer list; not annotated in the record"))
    return "\n".join(lines)
