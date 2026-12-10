"""Texts for GC content and molecular weight, as the record header and the status bar
show them.

The numbers come from core/analysis/composition.py. Weights are average masses of the
free acid; the texts say which strands and ends they assume, because a weight without
that is easy to misread (a plasmid weighed with sodium salts comes out about 5 % heavier).
"""

from __future__ import annotations

from PySide6.QtCore import QCoreApplication, QLocale

from core.analysis.composition import (
    Ends,
    GcContent,
    MolecularWeight,
    dna_molecular_weight,
    gc_content,
    pmol_per_ug,
)


def _tr(text: str) -> str:
    return QCoreApplication.translate("Composition", text)


def gc_text(gc: GcContent) -> str:
    """``GC 50.6 %``, or a dash when no base can be counted."""
    fraction = gc.fraction
    if fraction is None:
        return _tr("GC \u2013")
    return _tr("GC {0} %").format(QLocale().toString(fraction * 100, "f", 1))


def gc_tooltip(gc: GcContent) -> str:
    """How the GC content was counted."""
    locale = QLocale()
    text = _tr("{0} of {1} bases are G or C").format(
        locale.toString(gc.gc), locale.toString(gc.counted)
    )
    if gc.ignored:
        text += "\n" + _tr("{0} ambiguous bases (N, R, Y ...) are not counted").format(
            locale.toString(gc.ignored)
        )
    return text


def mass_text(dalton: float) -> str:
    """A mass with a unit that keeps the number short: Da, kDa or MDa."""
    locale = QLocale()
    if dalton >= 1e6:
        return _tr("{0} MDa").format(locale.toString(dalton / 1e6, "f", 2))
    if dalton >= 1e4:
        return _tr("{0} kDa").format(locale.toString(dalton / 1e3, "f", 1))
    return _tr("{0} Da").format(locale.toString(dalton, "f", 1))


def weight_text(weight: MolecularWeight) -> str:
    """The weight, or its range for an ambiguous sequence."""
    if weight.is_exact:
        return mass_text(weight.low)
    return f"{mass_text(weight.low)} \u2013 {mass_text(weight.high)}"


def strands_text(double_stranded: bool) -> str:
    return _tr("ds") if double_stranded else _tr("ss")


def weight_tooltip(weight: MolecularWeight, *, double_stranded: bool, circular: bool) -> str:
    """The weight with what it assumes, and how many pmol one µg holds."""
    strands = _tr("double-stranded") if double_stranded else _tr("single-stranded")
    ends = _tr("closed circle") if circular else _tr("5'-OH ends")
    lines = [
        _tr("Molecular weight: {0} ({1}, {2})").format(weight_text(weight), strands, ends),
        _tr("Average mass of the free acid, without counter-ions"),
    ]
    if weight.is_exact:
        lines.append(
            _tr("{0} pmol per µg").format(QLocale().toString(pmol_per_ug(weight.low), "g", 3))
        )
    return "\n".join(lines)


def composition(
    sequence: str, *, double_stranded: bool, circular: bool, rna: bool
) -> tuple[GcContent, MolecularWeight | None]:
    """GC content and weight of a record or a piece of it.

    A circular molecule is weighed as a closed circle; anything linear, including a
    piece selected from a circle, with 5'-OH ends, as a PCR product or a synthetic oligo
    has them.
    """
    ends = Ends.CIRCULAR if circular else Ends.FIVE_PRIME_OH
    weight = dna_molecular_weight(sequence, ends=ends, double_stranded=double_stranded, rna=rna)
    return gc_content(sequence), weight
