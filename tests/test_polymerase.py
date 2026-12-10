"""Polymerase profiles (core/analysis/polymerase.py) against the suppliers' protocols.

Expected values, read 2026-11-18 (see tests/reference/README.md):

- Promega GoTaq Green Master Mix, sheet 9PIM712 (9/21): 2X mix with 3 mM MgCl2 and 400 uM
  of each dNTP; primers 0.1-1.0 uM; start annealing about 5 °C below the Tm of the
  primer with the lowest Tm.
- Promega GoTaq G2 Hot Start Green Master Mix, sheet 9PIM742 (4/18): 4 mM MgCl2 in 2X.
- Promega Pfu DNA Polymerase, sheet 9PIM774 (4/24): 10X buffer 200 mM Tris-HCl, 100 mM KCl,
  100 mM (NH4)2SO4, 20 mM MgSO4; 200 uM of each dNTP; no annealing rule, 42-65 °C.
- NEB Q5 High-Fidelity PCR Kit manual E0555 (5.0_7/25): 2 mM Mg2+, 200 uM of each dNTP,
  0.5 uM primers; anneal 3 °C above the Tm of the lower-Tm primer; 50-72 °C.
- Biopython ``Tm_NN`` with the buffer written out as Biopython takes it (Na, K, Tris, Mg,
  dNTPs): the Tm under each profile.
"""

from __future__ import annotations

import random
from pathlib import Path

import pytest
from Bio.SeqUtils import MeltingTemp

from core.analysis.polymerase import (
    STANDARD_PROFILE,
    Additive,
    AnnealingRule,
    PolymeraseProfile,
    ProfileError,
    built_in_profiles,
    read_profiles,
    write_profiles,
)
from core.analysis.primer import Conditions, melting_temperature

PROFILES = {profile.name: profile for profile in built_in_profiles()}
GOTAQ = PROFILES["GoTaq Master Mix"]
GOTAQ_HOT_START = PROFILES["GoTaq G2 Hot Start Master Mix"]
PFU = PROFILES["Pfu DNA Polymerase (Promega)"]
Q5 = PROFILES["Q5 High-Fidelity"]


def test_the_lab_polymerases_come_with_the_program() -> None:
    assert list(PROFILES) == [
        STANDARD_PROFILE,
        "GoTaq Master Mix",
        "GoTaq G2 Hot Start Master Mix",
        "Pfu DNA Polymerase (Promega)",
        "Q5 High-Fidelity",
    ]
    assert PROFILES[STANDARD_PROFILE].conditions == Conditions()
    for profile in PROFILES.values():
        assert profile.source


def test_buffers_are_those_of_the_protocols_at_1x() -> None:
    # 2X mixes: 3 mM (4 mM for the hot-start G2 mixes) MgCl2, 400 uM of each dNTP.
    assert (GOTAQ.conditions.divalent_mm, GOTAQ.conditions.dntp_mm) == (1.5, 0.8)
    assert (GOTAQ_HOT_START.conditions.divalent_mm, GOTAQ_HOT_START.conditions.dntp_mm) == (
        2.0,
        0.8,
    )
    # 10X Pfu buffer: 20 mM MgSO4; 100 mM KCl, 100 mM (NH4)2SO4 and 200 mM Tris -> 10 mM K+,
    # 20 mM NH4+ and half of 20 mM Tris at 1X.
    assert PFU.magnesium_salt == "MgSO4"
    assert PFU.conditions == Conditions(oligo_nm=550, monovalent_mm=40, divalent_mm=2, dntp_mm=0.8)
    assert (Q5.conditions.divalent_mm, Q5.conditions.dntp_mm, Q5.conditions.oligo_nm) == (
        2.0,
        0.8,
        500,
    )


def test_unpublished_values_are_marked_as_assumed() -> None:
    # The salt of the GoTaq and Q5 buffers is proprietary; the primer concentration of
    # GoTaq and Pfu is a range, of which the middle is taken.
    assert GOTAQ.assumed == {"monovalent_mm", "oligo_nm"}
    assert Q5.assumed == {"monovalent_mm"}
    assert PFU.assumed == {"oligo_nm"}
    assert GOTAQ.conditions.oligo_nm == pytest.approx((100 + 1000) / 2)


def test_q5_anneals_3_degrees_above_the_lower_tm_within_50_to_72() -> None:
    suggestion = Q5.suggest_annealing(62.0, 60.0)
    assert suggestion.temperature == 63.0
    assert suggestion.lower_tm == 60.0
    assert not suggestion.starting_point and not suggestion.clamped
    high = Q5.suggest_annealing(71.0, 75.0)
    assert (high.temperature, high.clamped) == (72.0, True)
    low = Q5.suggest_annealing(44.0, 60.0)
    assert (low.temperature, low.clamped) == (50.0, True)


def test_gotaq_starts_a_gradient_5_degrees_below_the_lower_tm() -> None:
    for profile in (GOTAQ, GOTAQ_HOT_START):
        suggestion = profile.suggest_annealing(58.0, 60.0)
        assert suggestion.temperature == 53.0
        assert suggestion.starting_point


def test_pfu_has_no_published_rule_but_a_range() -> None:
    suggestion = PFU.suggest_annealing(58.0, 60.0)
    assert suggestion.temperature is None
    assert (PFU.annealing.minimum, PFU.annealing.maximum) == (42.0, 65.0)
    assert PROFILES[STANDARD_PROFILE].suggest_annealing(58.0, 60.0).temperature is None


def test_a_correction_from_own_gradients_shifts_the_suggestion() -> None:
    corrected = PolymeraseProfile(
        "Q5, our cycler",
        Q5.conditions,
        Q5.annealing,
        correction=-1.5,
        correction_note="gradient PCR 2026-11-10, 4 primer pairs",
    )
    suggestion = corrected.suggest_annealing(60.0, 61.0)
    assert suggestion.temperature == pytest.approx(61.5)
    assert suggestion.corrected_by == -1.5


def _biopython_tm(sequence: str, **buffer: float) -> float:
    return MeltingTemp.Tm_NN(sequence, nn_table=MeltingTemp.DNA_NN3, saltcorr=5, **buffer)


def test_tm_under_each_profile_agrees_with_biopython_given_the_buffer() -> None:
    rng = random.Random(2026)
    primers = ["".join(rng.choice("ACGT") for _ in range(rng.randint(18, 30))) for _ in range(30)]
    primers = [p for p in primers if p != p[::-1].translate(str.maketrans("ACGT", "TGCA"))]
    buffers = {
        # The salt of GoTaq and Q5 is not published: primer3's 50 mM is assumed.
        GOTAQ.name: {"Na": 50, "Mg": 1.5, "dNTPs": 0.8, "dnac1": 275, "dnac2": 275},
        GOTAQ_HOT_START.name: {"Na": 50, "Mg": 2.0, "dNTPs": 0.8, "dnac1": 275, "dnac2": 275},
        # NH4+ as Na+ (Biopython has no field for it), K+ and Tris as they are.
        PFU.name: {
            "Na": 20,
            "K": 10,
            "Tris": 20,
            "Mg": 2.0,
            "dNTPs": 0.8,
            "dnac1": 275,
            "dnac2": 275,
        },
        Q5.name: {"Na": 50, "Mg": 2.0, "dNTPs": 0.8, "dnac1": 250, "dnac2": 250},
    }
    for name, buffer in buffers.items():
        conditions = PROFILES[name].conditions
        for primer in primers:
            assert melting_temperature(primer, conditions) == pytest.approx(
                _biopython_tm(primer, **buffer), abs=0.01
            )


def test_own_profiles_round_trip_through_json(tmp_path: Path) -> None:
    own = PolymeraseProfile(
        "Phusion (borrowed)",
        Conditions(oligo_nm=500, monovalent_mm=50, divalent_mm=1.5, dntp_mm=0.8),
        AnnealingRule(offset=3.0, maximum=72.0, note="as the lab does it"),
        supplier="someone",
        additives=(Additive("DMSO", 3.0, "%"),),
        assumed=frozenset({"monovalent_mm"}),
        source="own notes",
        correction=1.0,
        correction_note="gradient",
    )
    path = tmp_path / "sub" / "Polymerase Profiles.json"
    assert read_profiles(path) == []
    write_profiles([own, Q5], path)
    assert read_profiles(path) == [own, Q5]


def test_profile_files_refuse_nonsense(tmp_path: Path) -> None:
    with pytest.raises(ProfileError):
        write_profiles([Q5, Q5], tmp_path / "twice.json")
    bad = tmp_path / "bad.json"
    bad.write_text('{"profiles": [{"name": "x"}]}', encoding="utf-8")
    with pytest.raises(ProfileError):
        read_profiles(bad)
    bad.write_text("not json", encoding="utf-8")
    with pytest.raises(ProfileError):
        read_profiles(bad)
    with pytest.raises(ProfileError):
        PolymeraseProfile(" ", Conditions())
    with pytest.raises(ProfileError):
        AnnealingRule(minimum=70, maximum=60)
