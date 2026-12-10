"""Dam and Dcm methylation: which bases of a sequence are methylated, and which cuts that blocks.

Plasmids grown in the usual *E. coli* strains carry two methylations that many restriction
enzymes care about:

- Dam methylates the A of every ``GATC``, on both strands (N6-methyladenine, m6A).
- Dcm methylates the inner C of every ``CCWGG``, on both strands (5-methylcytosine, m5C);
  the outer C stays unmethylated.

Where the bases lie, for a motif starting at position ``i`` of the top strand: Dam marks
the top-strand base ``i+1`` and the bottom-strand base paired with ``i+2``; Dcm marks the
top-strand base ``i+1`` and the bottom-strand base paired with ``i+3``. A bottom-strand
base is given by the position of the top-strand base it pairs with. On a circular
sequence a motif may run across the origin. Only plain bases make a motif: ``N`` or
another code in the sequence is never taken as methylated.

Whether an enzyme still cuts comes from REBASE (``msbuffmoretabs.txt``, written to
``core/analysis/data/methylation.json`` by ``tools/build_methylation_data.py``). The file
gives one status per enzyme and methylase, not per position. The rule:

- No methylated base inside the recognition site: the site is cut as usual. Methylation
  in the flank or between the site and a distant cut (Type IIS) is not covered by REBASE
  and not taken into account.
- A methylated base inside the site, on either strand: the status REBASE gives for that
  methylase decides. ``blocked`` leaves the site uncut (:attr:`Effect.BLOCKED`);
  ``impaired``, ``some impaired``, ``some blocked`` and ``variable`` keep the cut but mark
  it (:attr:`Effect.MAY_BE_BLOCKED`); ``cut`` keeps it unmarked; ``-`` (not tested) or no
  entry at all keeps it as :attr:`Effect.UNKNOWN`. With both methylases inside one site the
  stronger effect wins, in the order blocked, may be blocked, unknown, none.
- DpnI cuts only ``GATC`` that Dam has methylated. With Dam on, which means both strands,
  it cuts every ``GATC``; with Dam off its cuts are blocked.
- The other enzymes REBASE's file leaves out cut only modified DNA (MspJI, LpnPI, GlaI,
  ...). Their cuts stay as they are but are marked :attr:`Effect.NEEDS_MODIFIED_DNA`:
  what they need is not modelled.

Hemimethylation, the genotype of the host strain and CpG, EcoBI or EcoKI methylation are
not modelled; the data file keeps the REBASE statuses for CpG, EcoBI and EcoKI anyway.
For DpnI the sources differ on hemimethylated ``GATC``: REBASE MS#846 says it is not cut,
Siwek et al. (2012, doi:10.1093/nar/gks428) that it is at high enzyme concentration, much
less efficiently than ``GATC`` methylated on both strands.
"""

from __future__ import annotations

import enum
import json
import math
import re
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from functools import cache
from importlib import resources
from types import MappingProxyType

from core.model.alphabet import IUPAC_BASES
from core.model.location import Strand

FORMAT_TAG = "klados-methylation"
FORMAT_VERSION = 1

DAM = "Dam"
DCM = "Dcm"
# All methylases REBASE's file reports on; only Dam and Dcm are modelled.
REBASE_METHYLASES = ("Dam", "Dcm", "CpG", "EcoBI", "EcoKI")
REBASE_STATUSES = ("cut", "blocked", "some blocked", "variable", "impaired", "some impaired", "-")
# Not a REBASE status: the enzyme cuts only where this methylase has modified the site.
REQUIRES = "requires"


@dataclass(frozen=True, slots=True)
class Motif:
    """The site a methylase modifies and which bases of it carry the methyl group.

    ``methylated`` gives, per base, its position in the motif and its strand; a bottom
    strand base is given by the position of the top strand base it pairs with.
    """

    methylase: str
    site: str
    modification: str
    methylated: tuple[tuple[int, Strand], ...]


MOTIFS = {
    DAM: Motif(DAM, "GATC", "m6A", ((1, Strand.FORWARD), (2, Strand.REVERSE))),
    DCM: Motif(DCM, "CCWGG", "m5C", ((1, Strand.FORWARD), (3, Strand.REVERSE))),
}
_PATTERNS = {DAM: re.compile("(?=GATC)"), DCM: re.compile("(?=CC[AT]GG)")}
# One bit per methylase and strand, for the per-base marks.
_BIT = {
    (DAM, Strand.FORWARD): 1,
    (DAM, Strand.REVERSE): 2,
    (DCM, Strand.FORWARD): 4,
    (DCM, Strand.REVERSE): 8,
}
_BITS_OF = {
    methylase: _BIT[methylase, Strand.FORWARD] | _BIT[methylase, Strand.REVERSE]
    for methylase in MOTIFS
}


class MethylationDataError(ValueError):
    """The methylation data are not valid."""


class Effect(enum.Enum):
    """What methylation does to one cut site."""

    NONE = ""  # cut as usual (or methylation not modelled)
    BLOCKED = "blocked"  # not cut
    MAY_BE_BLOCKED = "may_be_blocked"  # REBASE: impaired, some impaired, some blocked, variable
    UNKNOWN = "unknown"  # methylated inside the site, but REBASE has no tested result
    NEEDS_MODIFIED_DNA = "needs_modified_dna"  # the enzyme cuts only modified DNA; not modelled


# The stronger effect wins when two methylases lie in one site.
_STRENGTH = {
    Effect.NONE: 0,
    Effect.NEEDS_MODIFIED_DNA: 1,
    Effect.UNKNOWN: 2,
    Effect.MAY_BE_BLOCKED: 3,
    Effect.BLOCKED: 4,
}
_EFFECT_OF_STATUS = {
    "cut": Effect.NONE,
    "blocked": Effect.BLOCKED,
    "impaired": Effect.MAY_BE_BLOCKED,
    "some impaired": Effect.MAY_BE_BLOCKED,
    "some blocked": Effect.MAY_BE_BLOCKED,
    "variable": Effect.MAY_BE_BLOCKED,
    "-": Effect.UNKNOWN,
}


@dataclass(frozen=True, slots=True)
class SiteMethylation:
    """What methylation does to one cut site.

    ``methylases`` are the methylases (``"Dam"``, ``"Dcm"``) that cause the effect; for
    :attr:`Effect.NONE` those whose methylation lies in the site without stopping the
    enzyme. ``statuses`` holds the REBASE status for each of them, in the same order
    (``"-"`` stands for "not tested", an empty string for "not in REBASE"). ``reason`` says
    it in a sentence (English, not translated).
    """

    effect: Effect = Effect.NONE
    methylases: tuple[str, ...] = ()
    statuses: tuple[str, ...] = ()
    reason: str = ""

    @property
    def is_blocked(self) -> bool:
        return self.effect is Effect.BLOCKED

    @property
    def is_uncertain(self) -> bool:
        """The cut is kept, but methylation may change that or was not modelled."""
        return self.effect in (Effect.MAY_BE_BLOCKED, Effect.UNKNOWN, Effect.NEEDS_MODIFIED_DNA)


NOT_AFFECTED = SiteMethylation()


@dataclass(frozen=True, slots=True, order=True)
class MethylatedBase:
    """One methylated base: its position on the top strand (for a bottom-strand base, the
    position of the base it pairs with), its strand and the methylase that put it there."""

    position: int
    strand: Strand
    methylase: str

    @property
    def modification(self) -> str:
        return MOTIFS[self.methylase].modification


def methylases_from(names: Iterable[str]) -> frozenset[str]:
    """``{"dam", "Dcm"}`` and the like as the canonical names ``{"Dam", "Dcm"}``.

    Raises ``ValueError`` for anything else: CpG, EcoBI and EcoKI are not modelled.
    """
    if isinstance(names, str):
        names = (names,)
    canonical = {name.casefold(): name for name in MOTIFS}
    result = set()
    for name in names:
        key = name.strip().casefold()
        if key not in canonical:
            raise ValueError(f"unknown methylation {name!r}; only Dam and Dcm are modelled")
        result.add(canonical[key])
    return frozenset(result)


def methylated_bases(
    sequence: str, *, circular: bool = False, dam: bool = True, dcm: bool = True
) -> list[MethylatedBase]:
    """The bases Dam and Dcm methylate in a double-stranded sequence, by position."""
    wanted = [m for m, on in ((DAM, dam), (DCM, dcm)) if on]
    marks = _marks(_text(sequence), circular, frozenset(wanted))
    found = []
    for position, bits in enumerate(marks):
        if bits:
            for (methylase, strand), bit in _BIT.items():
                if bits & bit:
                    found.append(MethylatedBase(position, strand, methylase))
    found.sort()
    return found


def _text(sequence: str) -> str:
    return sequence.upper().replace("U", "T")


def _marks(text: str, circular: bool, methylases: frozenset[str]) -> bytearray:
    """One byte per base, with a bit for every methylase and strand that marks it."""
    length = len(text)
    marks = bytearray(length)
    if not length:
        return marks
    for methylase in methylases:
        motif = MOTIFS[methylase]
        size = len(motif.site)
        searched = (
            (text * (1 + math.ceil(size / length)))[: length + size - 1] if circular else text
        )
        for match in _PATTERNS[methylase].finditer(searched):
            start = match.start()
            if start >= length:
                break
            for offset, strand in motif.methylated:
                marks[(start + offset) % length] |= _BIT[methylase, strand]
    return marks


def possible_overlap(site: str, methylase: str) -> str:
    """Whether a methylase can put a methyl group inside a recognition site.

    ``"always"``: every sequence that matches the site contains the methylase's motif
    (BamHI GGATCC contains GATC). ``"possible"``: some sequences do, through the flank
    (XbaI in TCTAGATC) or through ``N`` in the site (BglI). ``""``: never. The site is
    taken on its top strand; both motifs read the same on either strand.
    """
    motif = MOTIFS[methylase]
    site = site.upper()
    length, size = len(site), len(motif.site)
    result = ""
    for offset in range(-(size - 1), length):
        inside = [k for k in range(size) if 0 <= offset + k < length]
        if not any(0 <= offset + k < length for k, _ in motif.methylated):
            continue
        if not all(
            set(IUPAC_BASES[site[offset + k]]) & set(IUPAC_BASES[motif.site[k]]) for k in inside
        ):
            continue
        if len(inside) == size and all(
            set(IUPAC_BASES[site[offset + k]]) <= set(IUPAC_BASES[motif.site[k]]) for k in inside
        ):
            return "always"
        result = "possible"
    return result


# --------------------------------------------------------------------------- the data


@dataclass(frozen=True)
class MethylationData:
    """How methylation affects the enzymes, from REBASE.

    ``statuses`` maps an enzyme name to the REBASE status per methylase (``"blocked"``,
    ``"-"`` ...), including the gaps filled by hand-checked rows (``reviewed`` holds their
    notes). An enzyme that cuts only methylated DNA of a methylase has the status
    :data:`REQUIRES` for it (DpnI and Dam). ``needs_modified_dna`` holds the enzymes REBASE's
    file leaves out because they cut only modified DNA, with a note each. ``overlaps``
    gives, per enzyme and modelled methylase, ``"always"`` or ``"possible"`` as
    :func:`possible_overlap` computes it.
    """

    statuses: Mapping[str, Mapping[str, str]]
    reviewed: Mapping[str, Mapping[str, str]] = field(default_factory=dict)
    needs_modified_dna: Mapping[str, str] = field(default_factory=dict)
    overlaps: Mapping[str, Mapping[str, str]] = field(default_factory=dict)
    source: str = ""
    file: str = ""
    url: str = ""
    file_date: str = ""
    sha256: str = ""
    citation: str = ""

    def __post_init__(self) -> None:
        for name in ("statuses", "reviewed", "overlaps"):
            value = getattr(self, name)
            object.__setattr__(
                self,
                name,
                MappingProxyType({k: MappingProxyType(dict(v)) for k, v in value.items()}),
            )
        object.__setattr__(
            self, "needs_modified_dna", MappingProxyType(dict(self.needs_modified_dna))
        )

    def status(self, enzyme: str, methylase: str) -> str | None:
        """The REBASE status, ``None`` if there is none for this enzyme and methylase."""
        return self.statuses.get(enzyme, {}).get(methylase)

    def requirement(self, enzyme: str) -> str | None:
        """The methylase whose methylation the enzyme needs in order to cut (DpnI: Dam)."""
        for methylase, status in self.statuses.get(enzyme, {}).items():
            if status == REQUIRES:
                return methylase
        return None

    def note(self, enzyme: str, methylase: str) -> str:
        """The note of a hand-checked row, or ``""``."""
        return self.reviewed.get(enzyme, {}).get(methylase, "")

    def overlap(self, enzyme: str, methylase: str) -> str:
        return self.overlaps.get(enzyme, {}).get(methylase, "")


def methylation_to_json(data: MethylationData) -> str:
    names = sorted(
        set(data.statuses) | set(data.needs_modified_dna) | set(data.overlaps), key=str.casefold
    )
    enzymes = {}
    for name in names:
        entry: dict[str, object] = {"status": dict(data.statuses.get(name, {}))}
        if name in data.overlaps:
            entry["overlap"] = dict(data.overlaps[name])
        if name in data.reviewed:
            entry["reviewed"] = dict(data.reviewed[name])
        if name in data.needs_modified_dna:
            entry["needs_modified_dna"] = data.needs_modified_dna[name]
        enzymes[name] = entry
    document = {
        "format": FORMAT_TAG,
        "version": FORMAT_VERSION,
        "source": data.source,
        "file": data.file,
        "url": data.url,
        "file_date": data.file_date,
        "sha256": data.sha256,
        "citation": data.citation,
        "enzymes": enzymes,
    }
    return json.dumps(document, indent=1, ensure_ascii=False) + "\n"


def methylation_from_json(text: str, what: str = "methylation data") -> MethylationData:
    """Read data written by :func:`methylation_to_json`. Raises ``MethylationDataError``."""
    allowed = {*REBASE_STATUSES, REQUIRES}
    try:
        document = json.loads(text)
        if document.get("format") != FORMAT_TAG or document.get("version") != FORMAT_VERSION:
            raise MethylationDataError(f"{what} is not in the expected format")
        statuses, reviewed, needs, overlaps = {}, {}, {}, {}
        for name, entry in document["enzymes"].items():
            status = {str(m): str(s) for m, s in entry.get("status", {}).items()}
            wrong = {m for m in status if m not in REBASE_METHYLASES} | {
                s for s in status.values() if s not in allowed
            }
            if wrong:
                raise MethylationDataError(f"{what}: {name} has unknown entries {sorted(wrong)}")
            statuses[name] = status
            if "overlap" in entry:
                overlaps[name] = {str(m): str(kind) for m, kind in entry["overlap"].items()}
            if "reviewed" in entry:
                reviewed[name] = {str(m): str(note) for m, note in entry["reviewed"].items()}
            if "needs_modified_dna" in entry:
                needs[name] = str(entry["needs_modified_dna"])
    except (KeyError, TypeError, AttributeError, ValueError) as exc:
        if isinstance(exc, MethylationDataError):
            raise
        raise MethylationDataError(f"{what} cannot be read: {exc}") from exc
    return MethylationData(
        statuses,
        reviewed,
        needs,
        overlaps,
        source=str(document.get("source", "")),
        file=str(document.get("file", "")),
        url=str(document.get("url", "")),
        file_date=str(document.get("file_date", "")),
        sha256=str(document.get("sha256", "")),
        citation=str(document.get("citation", "")),
    )


@cache
def rebase_methylation() -> MethylationData:
    """The methylation sensitivities that come with the program, taken from REBASE."""
    text = (
        resources.files(__package__).joinpath("data/methylation.json").read_text(encoding="utf-8")
    )
    return methylation_from_json(text, "the methylation data")


# --------------------------------------------------------------------------- the rule


class SequenceMethylation:
    """The methylated bases of one sequence, ready to judge cut sites against.

    ``methylases`` are the methylases at work (``{"Dam", "Dcm"}``, or empty for DNA
    without methylation, such as a PCR product). Built once per sequence; asking for a
    site then costs a slice of the per-base marks.
    """

    def __init__(
        self,
        sequence: str,
        methylases: Iterable[str],
        *,
        circular: bool = False,
        data: MethylationData | None = None,
    ) -> None:
        self.methylases = methylases_from(methylases)
        self.circular = circular
        self.data = data if data is not None else rebase_methylation()
        self._marks = _marks(_text(sequence), circular, self.methylases)
        self.length = len(self._marks)

    def bits_in(self, start: int, size: int) -> int:
        """The marks of all bases in ``[start, start + size)``, wrapping on a circle."""
        end = start + size
        if end <= self.length:
            window = self._marks[start:end]
        else:
            window = self._marks[start:] + self._marks[: end - self.length]
        if not any(window):
            return 0
        bits = 0
        for value in window:
            bits |= value
        return bits

    def effect(self, enzyme: str, start: int, size: int) -> SiteMethylation:
        """What methylation does to a site of ``enzyme`` (a name) at ``[start, start+size)``."""
        data = self.data
        bits = self.bits_in(start, size)
        required = data.requirement(enzyme)
        if required is not None:
            return self._required(enzyme, required, bits)
        if enzyme in data.needs_modified_dna:
            return SiteMethylation(
                Effect.NEEDS_MODIFIED_DNA,
                reason=f"{enzyme} cuts only modified DNA; this is not modelled",
            )
        if not bits:
            return NOT_AFFECTED

        found = []
        for methylase in (DAM, DCM):
            if bits & _BITS_OF[methylase]:
                status = data.status(enzyme, methylase)
                effect = _EFFECT_OF_STATUS.get(status or "-", Effect.UNKNOWN)
                found.append((effect, methylase, status or ""))
        strongest = max(_STRENGTH[effect] for effect, _, _ in found)
        chosen = [(m, s) for effect, m, s in found if _STRENGTH[effect] == strongest]
        effect = next(effect for effect, _, _ in found if _STRENGTH[effect] == strongest)
        return SiteMethylation(
            effect,
            tuple(m for m, _ in chosen),
            tuple(s for _, s in chosen),
            _reason(effect, chosen),
        )

    def _required(self, enzyme: str, methylase: str, bits: int) -> SiteMethylation:
        # Methylated on both strands of the site: what DpnI needs.
        if bits & _BITS_OF[methylase] == _BITS_OF[methylase]:
            return SiteMethylation(
                Effect.NONE,
                (methylase,),
                (REQUIRES,),
                f"Cut: {enzyme} cuts this site because {methylase} has methylated both strands",
            )
        why = "is off" if methylase not in self.methylases else "does not cover this site"
        return SiteMethylation(
            Effect.BLOCKED,
            (methylase,),
            (REQUIRES,),
            f"Not cut: {enzyme} cuts only DNA methylated by {methylase}, and {methylase} "
            f"methylation {why}",
        )


def _status_text(status: str) -> str:
    if status == "-":
        return "not tested"
    return status or "no entry"


def _reason(effect: Effect, chosen: list[tuple[str, str]]) -> str:
    names = " and ".join(m for m, _ in chosen)
    rebase = "; ".join(f"{m}: {_status_text(s)}" for m, s in chosen)
    if effect is Effect.BLOCKED:
        return f"Blocked by {names} methylation (REBASE {rebase})"
    if effect is Effect.MAY_BE_BLOCKED:
        return f"May be blocked by {names} methylation (REBASE {rebase})"
    if effect is Effect.UNKNOWN:
        return f"Overlaps {names} methylation; effect unknown (REBASE {rebase})"
    return f"Overlaps {names} methylation but is cut (REBASE {rebase})"
