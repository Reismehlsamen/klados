"""How ORFs are named and described in the map and the sequence view.

ORFs are drawn outlined in a muted colour and never filled, so that they cannot be
taken for annotated features. They are candidates, not genes.
"""

from __future__ import annotations

from PySide6.QtCore import QCoreApplication, QLocale

from core.analysis.orf import Orf


def _tr(text: str) -> str:
    return QCoreApplication.translate("Orfs", text)


def orf_label(orf: Orf) -> str:
    """``ORF 286 aa``."""
    return _tr("ORF {0} aa").format(QLocale().toString(orf.codons))


def orf_tooltip(orf: Orf) -> str:
    """Frame, length and location, and what is unusual about the ORF."""
    frame = f"{orf.frame:+d}"
    lines = [
        _tr("ORF in frame {0}: {1} aa").format(frame, QLocale().toString(orf.codons)),
        orf.location.to_insdc(),
        _tr("Start codon {0}").format(orf.start_codon),
    ]
    if not orf.has_stop:
        lines.append(_tr("Runs off the end of the sequence without a stop codon"))
    if orf.ambiguous:
        lines.append(_tr("Ambiguous bases make some residues uncertain"))
    lines.append(_tr("A candidate for a coding region, not an annotated gene"))
    return "\n".join(lines)
