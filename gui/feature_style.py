"""How features are drawn: which are shown, and in which colour.

Feature types are grouped into a small, fixed set of classes, each with its own colour.
A type always gets the same colour, in every file. A ``misc_feature`` takes its class from
its name (:func:`class_of`), so a promoter is blue however a file writes it. Colour is
never the only cue: every feature is also labelled, and the table and tooltips name its
type.

The palette is a colour-blind-checked categorical set (Okabe-Ito), the same on light
and dark backgrounds.
"""

from __future__ import annotations

import enum
import re
from dataclasses import dataclass
from functools import cache, lru_cache

from PySide6.QtCore import QCoreApplication
from PySide6.QtGui import QColor, QPalette

from core.annotation.library import standard_library
from core.model import Feature
from gui.theme import palette_is_dark
from gui.tokens import tokens

# Shown in the feature table only: a "source" feature spans the whole sequence and would
# cover everything else.
HIDDEN_TYPES = frozenset({"source"})


class FeatureClass(enum.Enum):
    CODING = "coding"
    GENE = "gene"
    REGULATORY = "regulatory"
    TERMINATOR = "terminator"
    ORIGIN = "origin"
    PRIMER = "primer"
    REPEAT = "repeat"
    RNA = "rna"
    OTHER = "other"


_CLASS_OF_TYPE = {
    **dict.fromkeys(
        ("CDS", "mat_peptide", "sig_peptide", "transit_peptide", "propeptide"),
        FeatureClass.CODING,
    ),
    **dict.fromkeys(
        ("gene", "mRNA", "exon", "intron", "5'UTR", "3'UTR", "operon"), FeatureClass.GENE
    ),
    **dict.fromkeys(
        (
            "promoter",
            "regulatory",
            "enhancer",
            "RBS",
            "protein_bind",
            "misc_binding",
            "misc_signal",
            "attenuator",
            "TATA_signal",
            "CAAT_signal",
            "GC_signal",
            "-10_signal",
            "-35_signal",
        ),
        FeatureClass.REGULATORY,
    ),
    **dict.fromkeys(("terminator", "polyA_signal", "polyA_site"), FeatureClass.TERMINATOR),
    **dict.fromkeys(("rep_origin", "oriT"), FeatureClass.ORIGIN),
    **dict.fromkeys(("primer_bind", "primer"), FeatureClass.PRIMER),
    **dict.fromkeys(("repeat_region", "LTR", "misc_recomb", "mobile_element"), FeatureClass.REPEAT),
    **dict.fromkeys(
        ("tRNA", "rRNA", "ncRNA", "tmRNA", "misc_RNA", "precursor_RNA"), FeatureClass.RNA
    ),
}

# The Okabe-Ito set, which stays tellable apart with the common colour-vision
# deficiencies, plus three tones of its own for the classes the set runs short of. The
# same fills serve light and dark backgrounds: every contrast test passes on both.
_FILL = {
    FeatureClass.CODING: "#009E73",
    FeatureClass.REGULATORY: "#0072B2",
    FeatureClass.TERMINATOR: "#CC79A7",
    FeatureClass.ORIGIN: "#E69F00",
    FeatureClass.PRIMER: "#D55E00",
    FeatureClass.GENE: "#56B4E9",
    FeatureClass.REPEAT: "#A89200",
    FeatureClass.RNA: "#7B61A8",
    FeatureClass.OTHER: "#8C9096",
}
#: The dark ink a feature bar carries where white is too faint on its fill.
_DARK_INK = "#0b0b0b"


def _relative_luminance(colour: QColor) -> float:
    """Luminance as WCAG 2.1 defines it, for contrast ratios."""

    def channel(value: float) -> float:
        return value / 12.92 if value <= 0.03928 else ((value + 0.055) / 1.055) ** 2.4

    red, green, blue = channel(colour.redF()), channel(colour.greenF()), channel(colour.blueF())
    return 0.2126 * red + 0.7152 * green + 0.0722 * blue


def contrast_ratio(first: QColor, second: QColor) -> float:
    """How far two colours stand apart, from 1 (the same) to 21 (black on white).

    WCAG 2.1 asks 4.5:1 of text at the sizes used here and 3:1 of a shape that carries
    meaning on its own.
    """
    one, other = _relative_luminance(first), _relative_luminance(second)
    return (max(one, other) + 0.05) / (min(one, other) + 0.05)


def ink_on(fill: QColor) -> QColor:
    """The ink of text on a fill: whichever of white and dark reads better.

    White on a bright fill — the green of a gene, the pink of a primer, the amber of a
    repeat — comes nowhere near the 4.5:1 that WCAG 2.1 asks of text this size, so those
    carry the dark ink instead. Where the two inks are close the white one stays, because
    a near-tie is not worth changing how a map looks. The choice follows the fill: change
    a colour above and the ink follows it.
    """
    white, dark = QColor("#ffffff"), QColor(_DARK_INK)
    if contrast_ratio(dark, fill) >= 1.2 * contrast_ratio(white, fill):
        return dark
    return white


def is_displayed(feature: Feature) -> bool:
    """Whether a feature is drawn on the map and in the sequence view."""
    return feature.type not in HIDDEN_TYPES


def feature_class(feature_type: str) -> FeatureClass:
    """The class of a feature type alone, without looking at the feature's name."""
    known = _CLASS_OF_TYPE.get(feature_type)
    if known is None:
        known = _CLASS_OF_FOLDED_TYPE.get(feature_type.casefold(), FeatureClass.OTHER)
    return known


def class_of(feature: Feature) -> FeatureClass:
    """The class a feature is drawn in.

    The type decides where it says something. Many files, and every Clone Manager import,
    write promoters, origins and resistance genes as ``misc_feature``, which would leave a
    plasmid grey; for those, and for types no class knows, the name decides: first an
    exact match with the standard library, then words such as "promoter" or "ori". A
    feature whose name says nothing stays in "Other".
    """
    by_type = feature_class(feature.type)
    if by_type is not FeatureClass.OTHER or feature.type in _OTHER_ON_PURPOSE:
        return by_type
    return _class_of_names(tuple(feature.qualifier(key) or "" for key in _NAME_QUALIFIERS))


_CLASS_OF_FOLDED_TYPE = {key.casefold(): value for key, value in _CLASS_OF_TYPE.items()}

#: Types that mean "something differs or is unsure here", whatever their note says: a
#: ``misc_difference`` with the note "promoter mutation" is not a promoter.
_OTHER_ON_PURPOSE = frozenset(
    {
        "misc_difference",
        "old_sequence",
        "conflict",
        "variation",
        "unsure",
        "modified_base",
        "gap",
        "assembly_gap",
    }
)

#: Where a name is looked for, the most specific first. The note comes last because it
#: often describes a feature rather than naming it.
_NAME_QUALIFIERS = ("label", "gene", "product", "standard_name", "name", "note")

# Checked in this order, so that "AmpR promoter" is a promoter and "T7 terminator" a
# terminator, not a coding sequence or a promoter.
_NAME_RULES: tuple[tuple[FeatureClass, re.Pattern[str]], ...] = tuple(
    (feature_class_, re.compile(pattern, re.IGNORECASE))
    for feature_class_, pattern in (
        (
            FeatureClass.TERMINATOR,
            r"terminator|\bterm\b|poly ?\(?a\)?(\b|_)|polyadenyl|\bpa signal",
        ),
        (
            FeatureClass.REGULATORY,
            r"promoter|enhancer|operator|\brbs\b|shine.?dalgarno|kozak|\btata\b|\bcap site"
            r"|\blaco\b|\btet ?o\b|\bt7 ?lac\b|\buas\b|\bires\b",
        ),
        (
            FeatureClass.ORIGIN,
            r"\bori\w{0,5}\b|origin|\bcole1\b|\bpmb1\b|\bp15a\b|\bpsc101\b|\b2 ?(µ|u|micron)\b"
            r"|\bars\d*\b|\bcen/ars\b",
        ),
        (FeatureClass.PRIMER, r"primer|priming site|\bm13 ?(fwd|rev|forward|reverse)"),
        (FeatureClass.RNA, r"\b(sg|g|t|r|sh|mi|nc|cr|tracr)rna\b|\bscaffold\b"),
        (
            FeatureClass.REPEAT,
            r"\blox|\bfrt\b|\batt[bplr]\d*\b|\bltr\b|\bitr\b|repeat|transpos|\bis\d+\b|\btn\d+\b"
            r"|recomb",
        ),
        (
            FeatureClass.CODING,
            r"\b(amp|kan|cm|cam|neo|hyg|hph|zeo|puro|bsd|bla|spec|spc|sm|str|gent|gm|tc|tet)r\b"
            r"|resistan|\bbla\b|\blacz|\blaci\b|\baraC\b|\brop\b|gfp|\bmcherry\b|\bmrfp|\bluc\b"
            r"|luciferase|\b(\d+x)?(his|flag|ha|myc|strep|v5|gst|mbp|sumo)(\b|-?tag)|\b\w+-?tag\b|\borf\b"
            r"|\bcds\b|\bnls\b|\bcas9\b|\bcre\b",
        ),
        (FeatureClass.GENE, r"\boperon\b|\bexon\b|\bintron\b|\butr\b"),
    )
)


@lru_cache(maxsize=4096)
def _class_of_names(names: tuple[str, ...]) -> FeatureClass:
    library = _standard_names()
    for name in names:
        if name and name.casefold() in library:
            return library[name.casefold()]
    for name in names:
        if not name:
            continue
        for feature_class_, pattern in _NAME_RULES:
            if pattern.search(name):
                return feature_class_
    return FeatureClass.OTHER


@cache
def _standard_names() -> dict[str, FeatureClass]:
    """The names of the standard library, each with the class of its type."""
    names: dict[str, FeatureClass] = {}
    for entry in standard_library().entries:
        found = feature_class(entry.type)
        if found is not FeatureClass.OTHER:
            names.setdefault(entry.name.casefold(), found)
    return names


def class_label(feature_class_: FeatureClass) -> str:
    translate = QCoreApplication.translate
    return {
        FeatureClass.CODING: translate("FeatureClass", "Coding"),
        FeatureClass.GENE: translate("FeatureClass", "Gene"),
        FeatureClass.REGULATORY: translate("FeatureClass", "Regulatory"),
        FeatureClass.TERMINATOR: translate("FeatureClass", "Terminator"),
        FeatureClass.ORIGIN: translate("FeatureClass", "Origin"),
        FeatureClass.PRIMER: translate("FeatureClass", "Primer"),
        FeatureClass.REPEAT: translate("FeatureClass", "Repeat / recombination"),
        FeatureClass.RNA: translate("FeatureClass", "RNA"),
        FeatureClass.OTHER: translate("FeatureClass", "Other"),
    }[feature_class_]


@dataclass(frozen=True)
class Theme:
    """Colours for one rendering: the screen in light or dark mode, or an export."""

    dark: bool
    surface: QColor
    ink: QColor
    secondary_ink: QColor
    #: The dimmest colour that still carries text: the lower strand of the sequence
    #: view, the position numbers of the maps, the ORF outlines. It keeps a contrast
    #: of at least 4.5:1 against the surface, the ratio WCAG 2.1 asks of body text;
    #: ``axis`` is for lines that say nothing on their own and may be fainter.
    muted: QColor
    axis: QColor
    selection: QColor

    @classmethod
    def from_palette(cls, palette: QPalette) -> Theme:
        surface = palette.color(QPalette.ColorRole.Base)
        return cls._make(
            palette_is_dark(palette), surface, palette.color(QPalette.ColorRole.Highlight)
        )

    @classmethod
    def for_export(cls) -> Theme:
        """Light theme on white, whatever the screen looks like."""
        return cls._make(False, QColor("#ffffff"), QColor("#2a78d6"))

    @classmethod
    def _make(cls, dark: bool, surface: QColor, highlight: QColor) -> Theme:
        selection = QColor(highlight)
        # Light enough that the lower strand (muted) keeps 4.5:1 through it; on white
        # 14 % of the accent is its tint.
        selection.setAlphaF(0.35 if dark else 0.14)
        t = tokens(dark)
        return cls(
            dark,
            surface,
            QColor(t.text),
            QColor(t.text_2),
            QColor(t.text_3),
            QColor(t.line_2),
            selection,
        )

    def fill(self, feature_class_: FeatureClass) -> QColor:
        return QColor(_FILL[feature_class_])

    def edge(self, feature_class_: FeatureClass) -> QColor:
        """The outline of a feature: its fill, a shade darker."""
        return self.fill(feature_class_).darker(150 if self.dark else 128)

    def leader(self, feature_class_: FeatureClass) -> QColor:
        """The line from a feature to its label, in the colour of the feature.

        The line alone says which of two small neighbours a label belongs to, so it keeps
        the 3:1 against the surface that WCAG 2.1 asks of a shape that carries meaning.
        """
        return self._reaching(self.fill(feature_class_), 3)

    def class_text(self, feature_class_: FeatureClass) -> QColor:
        """Text in the colour of a class, such as the stop codons of a translation: as
        text it keeps 4.5:1 against the surface."""
        return self._reaching(self.fill(feature_class_), 4.5)

    def _reaching(self, colour: QColor, ratio: float) -> QColor:
        """``colour``, stepped away from the surface until it stands ``ratio`` off it."""
        for _ in range(12):  # enough for any colour to get there
            if contrast_ratio(colour, self.surface) >= ratio:
                break
            colour = colour.lighter(112) if self.dark else colour.darker(112)
        return colour

    def text_on_fill(self, feature_class_: FeatureClass) -> QColor:
        """The ink a label carries on a feature bar, see :func:`ink_on`."""
        return ink_on(self.fill(feature_class_))
