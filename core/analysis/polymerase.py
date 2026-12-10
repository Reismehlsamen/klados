"""Polymerase profiles: the buffer a primer anneals in, and the supplier's rule for the
annealing temperature (Ta).

The thermodynamics are the same for every polymerase (core/analysis/primer.py). What
differs is the buffer, which shifts the Tm, and the rule by which the supplier turns the
primers' Tm into an annealing temperature. A profile holds both, with its source.

Buffer
======

A profile's :class:`~core.analysis.primer.Conditions` are those of the 1X reaction as the
supplier's protocol states them. Each value says whether it is *published* or
*assumed*: the buffers of master mixes and high-fidelity enzymes are proprietary, and
their salt is not published. An assumed value is primer3's default and is shown as such,
so the program never claims a "Q5 Tm"; it says "Tm after SantaLucia at ... mM Na+/K+,
... mM Mg2+". The Tm of a supplier's own calculator, which may know its buffer, can
differ by a few degrees; it is no reference here.

How a buffer becomes conditions:

- Monovalent cations are K+, Na+ and NH4+ together, and Tris counts half, as von Ahsen
  et al. (2001, Clin. Chem. 47, 1956) count it (about half of Tris is protonated at the
  pH of a PCR buffer); Biopython's ``salt_correction`` does the same.
- Mg2+ counts the same whichever salt it comes as: MgCl2 and MgSO4 both give free Mg2+,
  which enters the Tm as a divalent cation. The salt is kept in the profile because the
  protocols name it.
- dNTPs are the total of all four (200 uM each makes 0.8 mM).
- The primer concentration is the one the protocol recommends; where it gives a range,
  the middle is assumed.
- Additives (DMSO, betaine, GC enhancers) can be recorded; their effect on the Tm is not
  modelled, and a profile with additives says so.

Annealing temperature
=====================

Every rule here starts from the Tm of the *weaker* primer of a pair, the lower Tm; for a
primer with a 5' tail that is the Tm of the part that anneals to the template, which is
what matters in the first cycles. The rule adds ``offset`` and keeps the result within
``minimum`` and ``maximum`` where the protocol gives such limits. A rule can be a
*starting point* for a gradient (the supplier says to start there and go up) rather
than the temperature to use; it says so. A profile without a published rule gives no
Ta, only the range from its protocol.

A profile can carry a ``correction`` in °C from the lab's own gradient PCRs, with a note
of where it comes from; it is added to the suggested Ta. Own lab results are an
admissible source.

Profiles that come with the program
===================================

A few common polymerases, from the suppliers' public protocols (read 2026-11-18):

- GoTaq Master Mix (Promega): Green and Colorless, also G2; product information sheet
  9PIM712, revised 9/21, and the G2 sheets (revised 4/18). 2X mix with 3 mM MgCl2 and
  400 uM of each dNTP, so 1.5 mM and 200 uM at 1X; primers 0.1-1.0 uM. Annealing: "starting
  approximately 5 °C below the calculated melting temperature of the primers and
  increasing the temperature in increments of 1 °C"; "the annealing temperature of the
  reaction is dependent upon the primer with the lowest Tm". The buffer's salt is
  proprietary.
- GoTaq G2 Hot Start Master Mix (Promega): sheet 9PIM742 and the colorless one, revised
  4/18. As above, but 4 mM MgCl2 in the 2X mix, so 2 mM at 1X.
- Pfu DNA Polymerase (Promega): product information sheet 9PIM774, revised 4/24. 10X
  buffer with MgSO4: 200 mM Tris-HCl pH 8.8, 100 mM KCl, 100 mM (NH4)2SO4, 20 mM MgSO4,
  1 % Triton X-100, 1 mg/ml BSA; at 1X 10 mM K+, 20 mM NH4+, 20 mM Tris, 2 mM Mg2+; 200 uM
  of each dNTP; primers 0.1-1.0 uM. No rule for the annealing temperature: it "will
  depend upon the sequences of the two primers"; the cycling table gives 42-65 °C.
- Q5 High-Fidelity (New England Biolabs): manual of the Q5 High-Fidelity PCR Kit
  E0555, version 5.0_7/25, which covers the Q5 High-Fidelity 2X Master Mix: 2 mM Mg2+ at
  1X, 200 uM of each dNTP, primers 0.5 uM. "Typically, use a 10-30 second annealing step at
  3 °C above the Tm of the lower Tm primer"; the cycling table gives 50-72 °C, and for
  high-Tm primers a two-step protocol is possible. The 1X reaction with the 5X Q5 Reaction
  Buffer (M0491) has the same Mg2+, dNTPs and primers; its protocol page could not be read
  automatically. The buffer's salt is proprietary.

"Standard (primer3)" is no polymerase: primer3's default conditions and no Ta rule.
"""

from __future__ import annotations

import json
import math
from collections.abc import Sequence
from dataclasses import dataclass, field, replace
from pathlib import Path

from core.analysis.primer import Conditions
from core.io.formats import SequenceFileError
from core.io.writer import write_text_atomically

FORMAT_VERSION = 1
STANDARD_PROFILE = "Standard (primer3)"
# The fields of Conditions, in the order they are listed.
CONDITION_FIELDS = ("oligo_nm", "monovalent_mm", "divalent_mm", "dntp_mm")


class ProfileError(Exception):
    """A profile or a file of profiles that makes no sense."""


@dataclass(frozen=True, slots=True)
class Additive:
    """Something in the buffer besides salt, e.g. DMSO 5 %; not part of the Tm."""

    name: str
    amount: float
    unit: str


@dataclass(frozen=True, slots=True)
class AnnealingRule:
    """How the supplier turns the lower Tm of a pair into an annealing temperature.

    ``offset`` is None where the protocol gives no rule. ``starting_point`` marks a rule
    that gives where to start a gradient, not the temperature to use.
    """

    offset: float | None = None
    minimum: float | None = None
    maximum: float | None = None
    starting_point: bool = False
    note: str = ""

    def __post_init__(self) -> None:
        for name in ("offset", "minimum", "maximum"):
            value = getattr(self, name)
            if value is not None and not math.isfinite(value):
                raise ProfileError(f"the {name} of an annealing rule must be a number")
        if self.minimum is not None and self.maximum is not None and self.minimum > self.maximum:
            raise ProfileError("the lowest annealing temperature lies above the highest")


@dataclass(frozen=True, slots=True)
class AnnealingSuggestion:
    """A suggested Ta, or None where the profile has no rule, and how it came about."""

    temperature: float | None
    lower_tm: float
    profile: str
    clamped: bool = False
    starting_point: bool = False
    corrected_by: float = 0.0


@dataclass(frozen=True, slots=True)
class PolymeraseProfile:
    """Buffer conditions and annealing rule of a polymerase, with their source.

    ``assumed`` names the fields of ``conditions`` that are not published but assumed (see
    the module header). ``correction`` is added to the suggested Ta; ``correction_note``
    says where it comes from.
    """

    name: str
    conditions: Conditions
    annealing: AnnealingRule = field(default_factory=AnnealingRule)
    supplier: str = ""
    description: str = ""
    magnesium_salt: str = "MgCl2"
    additives: tuple[Additive, ...] = ()
    assumed: frozenset[str] = frozenset()
    source: str = ""
    correction: float = 0.0
    correction_note: str = ""

    def __post_init__(self) -> None:
        if not self.name.strip():
            raise ProfileError("a polymerase profile needs a name")
        object.__setattr__(self, "name", self.name.strip())
        object.__setattr__(self, "additives", tuple(self.additives))
        assumed = frozenset(self.assumed)
        if not assumed <= set(CONDITION_FIELDS):
            raise ProfileError(f"unknown condition in {sorted(assumed)}")
        object.__setattr__(self, "assumed", assumed)
        if not math.isfinite(self.correction):
            raise ProfileError("the correction must be a number")

    def suggest_annealing(self, tm_first: float, tm_second: float) -> AnnealingSuggestion:
        """The Ta for two primers of these Tm values (of the parts that anneal)."""
        lower = min(tm_first, tm_second)
        rule = self.annealing
        if rule.offset is None:
            return AnnealingSuggestion(None, lower, self.name)
        value = lower + rule.offset + self.correction
        clamped = False
        if rule.maximum is not None and value > rule.maximum:
            value, clamped = rule.maximum, True
        if rule.minimum is not None and value < rule.minimum:
            value, clamped = rule.minimum, True
        return AnnealingSuggestion(
            value, lower, self.name, clamped, rule.starting_point, self.correction
        )


def _standard() -> PolymeraseProfile:
    return PolymeraseProfile(
        STANDARD_PROFILE,
        Conditions(),
        description="primer3's default conditions; no polymerase and no annealing rule.",
        assumed=frozenset(CONDITION_FIELDS),
        source="primer3 defaults (primer3 2.x, PRIMER_SALT_MONOVALENT and related settings)",
    )


_GOTAQ_RULE = AnnealingRule(
    offset=-5.0,
    starting_point=True,
    note="Start about 5 °C below the Tm of the primer with the lower Tm and go up in "
    "steps of 1 °C.",
)


def built_in_profiles() -> tuple[PolymeraseProfile, ...]:
    """The profiles that come with the program, standard first (see the module header)."""
    return (
        _standard(),
        PolymeraseProfile(
            "GoTaq Master Mix",
            Conditions(oligo_nm=550, monovalent_mm=50, divalent_mm=1.5, dntp_mm=0.8),
            _GOTAQ_RULE,
            supplier="Promega",
            description="GoTaq Green and Colorless Master Mix, also G2; not the G2 Hot "
            "Start mixes, which have more Mg2+.",
            assumed=frozenset({"monovalent_mm", "oligo_nm"}),
            source="Promega, GoTaq Green Master Mix product information sheet 9PIM712, "
            "revised 9/21; GoTaq G2 Green and Colorless Master Mix sheets, revised 4/18; "
            "read 2026-11-18",
        ),
        PolymeraseProfile(
            "GoTaq G2 Hot Start Master Mix",
            Conditions(oligo_nm=550, monovalent_mm=50, divalent_mm=2.0, dntp_mm=0.8),
            _GOTAQ_RULE,
            supplier="Promega",
            description="GoTaq G2 Hot Start Green and Colorless Master Mix.",
            assumed=frozenset({"monovalent_mm", "oligo_nm"}),
            source="Promega, GoTaq G2 Hot Start Green Master Mix product information "
            "sheet 9PIM742 and the Colorless sheet, revised 4/18; read 2026-11-18",
        ),
        PolymeraseProfile(
            "Pfu DNA Polymerase (Promega)",
            # K+ 10 mM, NH4+ 20 mM, half of 20 mM Tris.
            Conditions(oligo_nm=550, monovalent_mm=40, divalent_mm=2.0, dntp_mm=0.8),
            AnnealingRule(
                minimum=42.0,
                maximum=65.0,
                note="The protocol gives no rule; the annealing temperature depends on "
                "the primers. Its cycling table gives 42-65 °C.",
            ),
            supplier="Promega",
            description="Pfu DNA Polymerase with its 10X Reaction Buffer with MgSO4.",
            magnesium_salt="MgSO4",
            assumed=frozenset({"oligo_nm"}),
            source="Promega, Pfu DNA Polymerase product information sheet 9PIM774, "
            "revised 4/24; read 2026-11-18",
        ),
        PolymeraseProfile(
            "Q5 High-Fidelity",
            Conditions(oligo_nm=500, monovalent_mm=50, divalent_mm=2.0, dntp_mm=0.8),
            AnnealingRule(
                offset=3.0,
                minimum=50.0,
                maximum=72.0,
                note="3 °C above the Tm of the primer with the lower Tm; at 72 °C and "
                "above, a two-step protocol without annealing step is possible.",
            ),
            supplier="New England Biolabs",
            description="Q5 High-Fidelity DNA Polymerase with Q5 Reaction Buffer, and "
            "the Q5 High-Fidelity 2X Master Mix; without the GC Enhancer.",
            assumed=frozenset({"monovalent_mm"}),
            source="New England Biolabs, Q5 High-Fidelity PCR Kit (E0555) manual, version "
            "5.0_7/25; read 2026-11-18",
        ),
    )


# --- The user's own profiles, kept as JSON ---------------------------------------------


def profile_to_dict(profile: PolymeraseProfile) -> dict:
    rule = profile.annealing
    return {
        "name": profile.name,
        "supplier": profile.supplier,
        "description": profile.description,
        "conditions": {name: getattr(profile.conditions, name) for name in CONDITION_FIELDS},
        "assumed": sorted(profile.assumed),
        "magnesium_salt": profile.magnesium_salt,
        "additives": [
            {"name": a.name, "amount": a.amount, "unit": a.unit} for a in profile.additives
        ],
        "annealing": {
            "offset": rule.offset,
            "minimum": rule.minimum,
            "maximum": rule.maximum,
            "starting_point": rule.starting_point,
            "note": rule.note,
        },
        "correction": profile.correction,
        "correction_note": profile.correction_note,
        "source": profile.source,
    }


def profile_from_dict(data: dict) -> PolymeraseProfile:
    """Raises ``ProfileError`` for anything that is not a valid profile."""
    try:
        conditions = Conditions(**{name: data["conditions"][name] for name in CONDITION_FIELDS})
        rule_data = data.get("annealing", {})
        rule = AnnealingRule(
            offset=_number_or_none(rule_data.get("offset")),
            minimum=_number_or_none(rule_data.get("minimum")),
            maximum=_number_or_none(rule_data.get("maximum")),
            starting_point=bool(rule_data.get("starting_point", False)),
            note=str(rule_data.get("note", "")),
        )
        additives = tuple(
            Additive(str(a["name"]), float(a["amount"]), str(a["unit"]))
            for a in data.get("additives", [])
        )
        return PolymeraseProfile(
            name=str(data["name"]),
            conditions=conditions,
            annealing=rule,
            supplier=str(data.get("supplier", "")),
            description=str(data.get("description", "")),
            magnesium_salt=str(data.get("magnesium_salt", "MgCl2")),
            additives=additives,
            assumed=frozenset(data.get("assumed", [])),
            source=str(data.get("source", "")),
            correction=float(data.get("correction", 0.0)),
            correction_note=str(data.get("correction_note", "")),
        )
    except (KeyError, TypeError, ValueError, AttributeError) as exc:
        raise ProfileError(f"not a valid polymerase profile: {exc}") from exc


def _number_or_none(value: object) -> float | None:
    return None if value is None else float(value)  # type: ignore[arg-type]


def read_profiles(path: Path | str) -> list[PolymeraseProfile]:
    """The user's profiles; a file that does not exist holds none.

    Raises:
        ProfileError: if the file cannot be read or is not a file of profiles.
    """
    path = Path(path)
    if not path.exists():
        return []
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise ProfileError(f"Cannot read {path.name}: {exc}") from exc
    if not isinstance(data, dict) or not isinstance(data.get("profiles"), list):
        raise ProfileError(f"{path.name} is not a file of polymerase profiles.")
    return [profile_from_dict(item) for item in data["profiles"]]


def write_profiles(profiles: Sequence[PolymeraseProfile], path: Path | str) -> None:
    """Write the user's profiles, replacing the file. Raises ``ProfileError``."""
    path = Path(path)
    names = [profile.name.casefold() for profile in profiles]
    if len(set(names)) != len(names):
        raise ProfileError("Two polymerase profiles must not have the same name.")
    text = json.dumps(
        {"format": FORMAT_VERSION, "profiles": [profile_to_dict(p) for p in profiles]},
        indent=2,
        ensure_ascii=False,
    )
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        write_text_atomically(path, text + "\n")
    except (OSError, SequenceFileError) as exc:
        raise ProfileError(str(exc)) from exc


def copy_profile(profile: PolymeraseProfile, name: str) -> PolymeraseProfile:
    """A profile of the user's own that starts as a copy of another."""
    return replace(profile, name=name)
