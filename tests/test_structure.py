"""Secondary structure: the fold of a stretch of DNA or RNA through ViennaRNA.

Independent expectations: the cloverleaf of yeast tRNA-Phe, known from its crystal
structure, and two hairpins added up by hand from published nearest neighbour tables (see
tests/reference/README.md, "Secondary structure").
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from core.analysis.structure import (
    MAX_DNA_TEMPERATURE,
    MAX_LENGTH,
    MAX_RNA_TEMPERATURE,
    MAX_SODIUM_MM,
    MIN_SODIUM_MM,
    REFERENCE_SECONDS,
    STANDARD_SODIUM_MM,
    Fold,
    StructureError,
    calibrate,
    estimate_seconds,
    fold,
    main,
    prepare,
    sodium_equivalent_mm,
)

# These tests fold through ViennaRNA, which Klados does not bring (test_structure_optional.py covers
# its absence).
pytest.importorskip("RNA")

# Yeast tRNA-Phe and its cloverleaf: acceptor stem 1-7/66-72, D stem 10-13/22-25,
# anticodon stem 27-31/39-43, T stem 49-53/61-65, ACCA unpaired.
TRNA_PHE = "GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCACCA"
CLOVERLEAF = "(((((((..((((........)))).(((((.......))))).....(((((.......))))))))))))...."
DNA_EXAMPLE = "GGGAGGTCGTTACATCTGGGTAACACCGGTACTGATCCGGTGACCTCCC"


def test_trna_folds_into_its_cloverleaf() -> None:
    result = fold(TRNA_PHE, is_rna=True)
    assert result.dot_bracket == CLOVERLEAF
    assert result.delta_g < -15
    assert result.is_rna and result.temperature == 37.0
    assert result.sodium_mm == STANDARD_SODIUM_MM


def test_rna_hairpin_matches_turner_2004() -> None:
    # Three GG/CC stacks of -3.30 and a hairpin loop of three of +5.40 (no terminal
    # mismatch for loops of three), from ViennaRNA's rna_turner2004.par: -4.50 kcal/mol.
    result = fold("GGGGAAACCCC", is_rna=True)
    assert result.delta_g == pytest.approx(-4.50, abs=0.05)
    assert result.dot_bracket == "((((...))))"
    assert result.sequence == "GGGGAAACCCC"


def test_dna_hairpin_matches_published_dna_energies() -> None:
    # Three GG/CC stacks of -1.83 (SantaLucia, Biopython's DNA_NN3) and a hairpin loop of
    # three of +3.40 (ViennaRNA's dna_mathews2004.par): -2.08 kcal/mol.
    result = fold("GGGGTTTCCCC", is_rna=False)
    assert result.delta_g == pytest.approx(-2.08, abs=0.15)
    assert result.dot_bracket == "((((...))))"


def test_dna_without_t_folds_with_dna_energies() -> None:
    # The letters do not decide: the same bases fold far more stably as RNA.
    as_dna = fold("GGGGAAACCCC", is_rna=False)
    assert as_dna.delta_g == pytest.approx(fold("GGGGTTTCCCC", is_rna=False).delta_g, abs=0.5)
    assert as_dna.delta_g > fold("GGGGAAACCCC", is_rna=True).delta_g + 2


def test_rna_written_with_t_folds_as_rna() -> None:
    with_t = fold("GGGGTTTCCCC", is_rna=True)
    with_u = fold("GGGGUUUCCCC", is_rna=True)
    assert with_t == with_u
    assert with_t.sequence == "GGGGUUUCCCC"


def test_dna_written_with_u_folds_as_dna() -> None:
    assert fold("GGGGUUUCCCC", is_rna=False) == fold("GGGGTTTCCCC", is_rna=False)


def test_less_salt_makes_structures_less_stable() -> None:
    standard = fold(DNA_EXAMPLE, is_rna=False)
    pcr = fold(DNA_EXAMPLE, is_rna=False, sodium_mm=50.0)
    assert pcr.sodium_mm == 50.0
    assert pcr.delta_g > standard.delta_g + 2
    physiological = fold(TRNA_PHE, is_rna=True, sodium_mm=150.0)
    assert physiological.delta_g > fold(TRNA_PHE, is_rna=True).delta_g


@pytest.mark.parametrize("sodium", [MIN_SODIUM_MM - 1, MAX_SODIUM_MM + 1])
def test_salt_outside_the_model_is_refused(sodium: float) -> None:
    with pytest.raises(StructureError, match="Na"):
        fold(DNA_EXAMPLE, is_rna=False, sodium_mm=sodium)


def test_sodium_equivalent_counts_free_magnesium_as_von_ahsen() -> None:
    # 50 mM K+, 1.5 mM Mg2+, 0.6 mM dNTP: 50 + 120 * sqrt(0.9).
    assert sodium_equivalent_mm(50.0, 1.5, 0.6) == pytest.approx(163.84, abs=0.01)
    # dNTPs binding all Mg2+ leave the monovalent ions alone.
    assert sodium_equivalent_mm(50.0, 0.5, 0.6) == pytest.approx(50.0)


def test_higher_temperature_makes_rna_less_stable() -> None:
    at_37 = fold(TRNA_PHE, is_rna=True).delta_g
    at_60 = fold(TRNA_PHE, is_rna=True, temperature=60.0).delta_g
    assert at_60 > at_37


def test_dna_above_its_trusted_temperature_is_refused() -> None:
    """ViennaRNA's DNA parameters lack temperature terms in parts; above 45 degrees their
    energies stop rising with the temperature, which no real structure does."""
    fold(DNA_EXAMPLE, is_rna=False, temperature=MAX_DNA_TEMPERATURE)
    with pytest.raises(StructureError, match="DNA"):
        fold(DNA_EXAMPLE, is_rna=False, temperature=MAX_DNA_TEMPERATURE + 1)


@pytest.mark.parametrize("temperature", [-1.0, MAX_RNA_TEMPERATURE + 1])
def test_rna_temperatures_outside_the_model_are_refused(temperature: float) -> None:
    with pytest.raises(StructureError, match="temperature"):
        fold(TRNA_PHE, is_rna=True, temperature=temperature)


def test_lowercase_is_accepted() -> None:
    assert prepare("ggggaaacccc", is_rna=True) == "GGGGAAACCCC"


def test_ambiguous_codes_are_refused() -> None:
    with pytest.raises(StructureError, match="N"):
        fold("GGGGNAACCCC", is_rna=True)


def test_mixed_t_and_u_in_input_is_still_one_alphabet() -> None:
    assert prepare("ACGTU", is_rna=True) == "ACGUU"
    assert prepare("ACGTU", is_rna=False) == "ACGTT"


def test_too_long_is_refused() -> None:
    with pytest.raises(StructureError, match=str(MAX_LENGTH)):
        prepare("A" * (MAX_LENGTH + 1), is_rna=True)
    assert len(prepare("A" * MAX_LENGTH, is_rna=True)) == MAX_LENGTH


def test_empty_is_refused() -> None:
    with pytest.raises(StructureError):
        prepare("", is_rna=False)


def test_a_sequence_that_cannot_pair_stays_unfolded() -> None:
    result = fold("AAAAAAAAAA", is_rna=True)
    assert result.delta_g == 0.0
    assert result.pairs == ()
    assert result.dot_bracket == ".........."


def test_pairs_are_ordered_and_partners_agree() -> None:
    result = fold(TRNA_PHE, is_rna=True)
    assert list(result.pairs) == sorted(result.pairs)
    assert all(i < j for i, j in result.pairs)
    partner = result.partner
    for i, j in result.pairs:
        assert partner[i] == j and partner[j] == i
    assert sum(p is not None for p in partner) == 2 * len(result.pairs)


def test_json_round_trip() -> None:
    result = fold(DNA_EXAMPLE, is_rna=False, temperature=30.0, sodium_mm=100.0)
    assert Fold.from_json(json.loads(json.dumps(result.to_json()))) == result


def test_worker_writes_the_fold(tmp_path: Path) -> None:
    source, target = tmp_path / "in.json", tmp_path / "out.json"
    request = {"sequence": TRNA_PHE, "is_rna": True, "temperature": 37.0, "sodium_mm": 150.0}
    source.write_text(json.dumps(request), encoding="utf-8")
    assert main([str(source), str(target)]) == 0
    answer = json.loads(target.read_text(encoding="utf-8"))
    assert Fold.from_json(answer["fold"]) == fold(TRNA_PHE, is_rna=True, sodium_mm=150.0)
    assert answer["seconds"] >= 0


def test_worker_reports_a_refused_sequence(tmp_path: Path) -> None:
    source, target = tmp_path / "in.json", tmp_path / "out.json"
    request = {"sequence": "ACGN", "is_rna": True, "temperature": 37.0, "sodium_mm": 1021.0}
    source.write_text(json.dumps(request), encoding="utf-8")
    assert main([str(source), str(target)]) == 1
    assert "N" in json.loads(target.read_text(encoding="utf-8"))["error"]


def test_estimate_follows_the_measured_table() -> None:
    for is_rna, table in REFERENCE_SECONDS.items():
        for length, seconds in table:
            assert estimate_seconds(length, is_rna=is_rna) == pytest.approx(seconds)


def test_estimate_grows_with_length() -> None:
    lengths = [10, 50, 100, 150, 250, 333, 500, 750, 999, 1000, 2000, MAX_LENGTH]
    for is_rna in (False, True):
        times = [estimate_seconds(n, is_rna=is_rna) for n in lengths]
        assert times == sorted(times)
        assert times[0] > 0


def test_estimate_scales_with_the_speed_of_the_computer() -> None:
    assert estimate_seconds(450, is_rna=True, speed=2.0) == pytest.approx(
        2 * estimate_seconds(450, is_rna=True)
    )


def test_calibration_gives_a_positive_factor() -> None:
    assert 0 < calibrate() < 100


# --- How sure the structure is -------------------------------------------------------------


def test_every_base_gets_the_probability_of_its_state() -> None:
    result = fold(TRNA_PHE, is_rna=True)
    assert len(result.probabilities) == result.length
    assert all(0.0 <= p <= 1.0 for p in result.probabilities)


def test_a_base_that_cannot_pair_is_certainly_unpaired() -> None:
    result = fold("AAAAAAAAAA", is_rna=True)
    assert result.probabilities == pytest.approx([1.0] * 10, abs=1e-3)
    assert result.ensemble_share == pytest.approx(1.0, abs=1e-3)


def test_a_strong_hairpin_is_probable() -> None:
    # A UUCG tetraloop on a stem without repeats: no shifted pairing competes.
    result = fold("GGACUUCGGUCC", is_rna=True)
    assert result.dot_bracket == "((((....))))"
    assert min(result.probabilities) > 0.95
    assert result.ensemble_share > 0.9


def test_a_stem_that_can_slip_is_uncertain_pair_by_pair() -> None:
    """GGGG...CCCC also pairs shifted by one base; each pair shown is far from sure even
    though the bases are paired somehow."""
    result = fold("GGGGAAACCCC", is_rna=True)
    assert max(result.probabilities[i] for i, _ in result.pairs) < 0.7


def test_paired_bases_share_the_probability_of_their_pair() -> None:
    result = fold(TRNA_PHE, is_rna=True)
    for i, j in result.pairs:
        assert result.probabilities[i] == pytest.approx(result.probabilities[j], abs=1e-3)


def test_the_cloverleaf_is_only_a_small_share_of_the_trna_ensemble() -> None:
    # Many structures close to the cloverleaf compete; ViennaRNA puts it at about 6 %.
    assert 0.01 < fold(TRNA_PHE, is_rna=True).ensemble_share < 0.2


def test_probabilities_survive_the_json_round_trip() -> None:
    result = fold(TRNA_PHE, is_rna=True, sodium_mm=150.0)
    again = Fold.from_json(json.loads(json.dumps(result.to_json())))
    assert again.probabilities == result.probabilities
    assert again.ensemble_share == result.ensemble_share
