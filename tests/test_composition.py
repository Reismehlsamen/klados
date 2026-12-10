"""Base counts, GC content and molecular weight against values from open sources.

Sources of the expected values (each test names its own):

- Base counts and GC of pBR322 (GenBank J01749.1) and pUC19 (L09137.2, and M77789.2,
  its reverse complement rotated by 2002 bp), counted with Biopython 1.88 ``gc_fraction``.
  M77789.2 is an independent record of the same plasmid: its A/T and C/G counts must be
  those of L09137.2 swapped.
- Nucleotide masses worked out by hand from IUPAC standard atomic weights; molecular
  weights of DNA from Biopython 1.88 ``Bio.SeqUtils.molecular_weight`` (5'-phosphate,
  ``double_stranded``, ``circular``) and its docstring (AGC: DNA 949.61, RNA 997.61).
- Oligos with 5'-OH: the OligoCalc formula (Kibbe, Nucleic Acids Res. 2007, 35, W43-W46),
  sum of residues A 313.21, T 304.2, C 289.18, G 329.21, less 61.96.
- Protein weights from Biopython 1.88 ``ProteinAnalysis.molecular_weight`` on the
  annotated translations of J01749.1.
- The synthetic reference construct: base composition 26 A, 34 C, 32 G, 28 T, counted by
  hand (tests/reference/README.md).
"""

from __future__ import annotations

import random
import warnings

import pytest
from Bio.SeqUtils import gc_fraction
from Bio.SeqUtils import molecular_weight as bio_molecular_weight
from Bio.SeqUtils.ProtParam import ProteinAnalysis

from core.analysis.composition import (
    HPO3,
    WATER,
    Ends,
    GcContent,
    MolecularWeight,
    base_counts,
    dna_molecular_weight,
    gc_content,
    pmol_per_ug,
    protein_molecular_weight,
)
from core.io.reader import read_file
from core.model.alphabet import reverse_complement


def _record(reference_dir, name: str):
    (record,) = read_file(reference_dir / name).records
    return record


def _exact(weight: MolecularWeight | None) -> float:
    assert weight is not None and weight.is_exact
    return weight.low


# --- base counts and GC ----------------------------------------------------------------


@pytest.mark.parametrize(
    ("file_name", "counts", "gc"),
    [
        # Counted with Biopython 1.88 from NCBI GenBank J01749.1 (4361 bp).
        ("pBR322_J01749.1.gb", {"A": 983, "C": 1210, "G": 1134, "T": 1034}, 2344),
        # Biopython 1.88 on NCBI GenBank L09137.2 (2686 bp).
        ("pUC19_L09137.2.gb", {"A": 667, "C": 675, "G": 685, "T": 659}, 1360),
        # M77789.2 is the other strand of L09137.2: A<->T and C<->G swapped, GC the same.
        ("pUC19_M77789.2.gb", {"A": 659, "C": 685, "G": 675, "T": 667}, 1360),
    ],
)
def test_counts_and_gc_of_public_plasmids(reference_dir, file_name, counts, gc) -> None:
    record = _record(reference_dir, file_name)
    assert base_counts(record.sequence) == counts
    result = gc_content(record.sequence)
    assert result == GcContent(gc=gc, counted=len(record), ignored=0)
    assert result.fraction == pytest.approx(gc_fraction(record.sequence))


def test_gc_percent_of_pbr322_and_puc19(reference_dir) -> None:
    # 2344/4361 = 53.7491 % and 1360/2686 = 50.6329 % (Biopython gc_fraction).
    pbr322 = gc_content(_record(reference_dir, "pBR322_J01749.1.gb").sequence)
    puc19 = gc_content(_record(reference_dir, "pUC19_L09137.2.gb").sequence)
    assert pbr322.fraction == pytest.approx(0.537491, abs=1e-6)
    assert puc19.fraction == pytest.approx(0.506329, abs=1e-6)


def test_synthetic_construct(reference_sequence: str) -> None:
    # 26 A, 34 C, 32 G, 28 T, counted by hand (tests/reference/README.md): GC 66/120.
    assert base_counts(reference_sequence) == {"A": 26, "C": 34, "G": 32, "T": 28}
    result = gc_content(reference_sequence)
    assert (result.gc, result.counted, result.ignored) == (66, 120, 0)
    assert result.fraction == pytest.approx(0.55)


@pytest.mark.parametrize(
    ("sequence", "gc", "counted", "fraction"),
    [
        # Biopython 1.88 gc_fraction(ambiguous="remove"), except that Biopython gives 0
        # where nothing can be counted and Klados says it is undefined.
        ("ACGTN", 2, 4, 0.5),
        ("ACGTS", 3, 5, 0.6),
        ("ACGTW", 2, 5, 0.4),
        ("SSWW", 2, 4, 0.5),
        ("ACGTRY", 2, 4, 0.5),
        ("NNNN", 0, 0, None),
        ("", 0, 0, None),
        ("acgu", 2, 4, 0.5),  # RNA, lower case
    ],
)
def test_gc_counts_only_certain_bases(sequence, gc, counted, fraction) -> None:
    result = gc_content(sequence)
    assert (result.gc, result.counted, result.ignored) == (gc, counted, len(sequence) - counted)
    assert result.fraction == (pytest.approx(fraction) if fraction is not None else None)


def test_gc_agrees_with_biopython_on_ambiguous_sequences() -> None:
    rng = random.Random(17)
    for _ in range(200):
        sequence = "".join(rng.choice("ACGTACGTRYSWKMBDHVN") for _ in range(rng.randint(1, 60)))
        result = gc_content(sequence)
        if result.counted:
            assert result.fraction == pytest.approx(gc_fraction(sequence, ambiguous="remove"))


def test_base_counts_list_ambiguity_codes_and_rna() -> None:
    assert base_counts("") == {"A": 0, "C": 0, "G": 0, "T": 0}
    assert base_counts("acgun") == {"A": 1, "C": 1, "G": 1, "U": 1, "N": 1}
    assert list(base_counts("NWSACGT")) == ["A", "C", "G", "T", "S", "W", "N"]


def test_not_a_nucleotide_sequence() -> None:
    with pytest.raises(ValueError):
        gc_content("ACGX")
    with pytest.raises(ValueError):
        base_counts("ACG-T")
    with pytest.raises(ValueError):
        dna_molecular_weight("ACGTU")


# --- molecular weight of DNA and RNA -----------------------------------------------------

# IUPAC standard atomic weights (the values behind Biopython's tables).
_ATOMIC = {"C": 12.0107, "H": 1.00794, "N": 14.0067, "O": 15.9994, "P": 30.973762}
_DNMP_FORMULAS = {  # free-acid 2'-deoxynucleoside 5'-monophosphates
    "A": {"C": 10, "H": 14, "N": 5, "O": 6, "P": 1},
    "C": {"C": 9, "H": 14, "N": 3, "O": 7, "P": 1},
    "G": {"C": 10, "H": 14, "N": 5, "O": 7, "P": 1},
    "T": {"C": 10, "H": 15, "N": 2, "O": 8, "P": 1},
}


def _formula_mass(formula: dict[str, int]) -> float:
    return sum(_ATOMIC[element] * count for element, count in formula.items())


def test_acgt_by_hand() -> None:
    # Sum of the four dNMPs from atomic weights: 1307.8486. Water and HPO3 likewise.
    dnmp_sum = sum(_formula_mass(formula) for formula in _DNMP_FORMULAS.values())
    assert dnmp_sum == pytest.approx(1307.8486, abs=1e-3)
    assert _formula_mass({"H": 2, "O": 1}) == pytest.approx(WATER, abs=1e-4)
    assert _formula_mass({"H": 1, "P": 1, "O": 3}) == pytest.approx(HPO3, abs=1e-4)
    # Biopython 1.88 molecular_weight, and by hand: 1307.8486 - 3 * 18.0153 etc.
    phosphate = Ends.FIVE_PRIME_PHOSPHATE
    assert _exact(dna_molecular_weight("ACGT", ends=phosphate)) == pytest.approx(
        1253.8027, abs=1e-3
    )
    assert _exact(dna_molecular_weight("ACGT", ends=Ends.CIRCULAR)) == pytest.approx(
        1235.7874, abs=1e-3
    )
    assert _exact(
        dna_molecular_weight("ACGT", ends=phosphate, double_stranded=True)
    ) == pytest.approx(2507.6054, abs=1e-3)
    assert _exact(
        dna_molecular_weight("ACGT", ends=Ends.CIRCULAR, double_stranded=True)
    ) == pytest.approx(2471.5748, abs=1e-3)


def test_biopython_docstring_values() -> None:
    # Bio.SeqUtils.molecular_weight docstring: AGC is 949.61 as DNA and 997.61 as RNA.
    assert _exact(dna_molecular_weight("AGC", ends="five_prime_phosphate")) == pytest.approx(
        949.61, abs=0.005
    )
    rna = dna_molecular_weight("AGC", ends="five_prime_phosphate", rna=True)
    assert _exact(rna) == pytest.approx(997.61, abs=0.005)


def _random_sequences(alphabet: str, count: int = 100) -> list[str]:
    rng = random.Random(4361)
    return ["".join(rng.choice(alphabet) for _ in range(rng.randint(1, 300))) for _ in range(count)]


@pytest.mark.parametrize("double_stranded", [False, True])
@pytest.mark.parametrize("circular", [False, True])
@pytest.mark.parametrize("seq_type", ["DNA", "RNA"])
def test_agrees_with_biopython(seq_type, circular, double_stranded) -> None:
    # Biopython assumes a 5'-phosphate on each linear strand.
    ends = Ends.CIRCULAR if circular else Ends.FIVE_PRIME_PHOSPHATE
    for sequence in _random_sequences("ACGT" if seq_type == "DNA" else "ACGU"):
        expected = bio_molecular_weight(
            sequence, seq_type, double_stranded=double_stranded, circular=circular
        )
        ours = dna_molecular_weight(
            sequence, ends=ends, double_stranded=double_stranded, rna=seq_type == "RNA"
        )
        assert _exact(ours) == pytest.approx(expected, abs=1e-6)


def test_five_prime_oh_lacks_one_hpo3_per_strand() -> None:
    for sequence in _random_sequences("ACGT", 30):
        for strands in (1, 2):
            double = strands == 2
            phosphate = dna_molecular_weight(
                sequence, ends=Ends.FIVE_PRIME_PHOSPHATE, double_stranded=double
            )
            hydroxyl = dna_molecular_weight(
                sequence, ends=Ends.FIVE_PRIME_OH, double_stranded=double
            )
            assert _exact(phosphate) - _exact(hydroxyl) == pytest.approx(strands * 79.9799)


def _oligocalc(sequence: str) -> float:
    """OligoCalc (Kibbe 2007), anhydrous weight of an oligo with 5'-OH."""
    residue = {"A": 313.21, "T": 304.2, "C": 289.18, "G": 329.21}
    return sum(residue[base] for base in sequence) - 61.96


@pytest.mark.parametrize(
    ("name", "sequence", "five_prime_p", "oligocalc"),
    [
        # 5'-P from Biopython 1.88; 5'-OH by the OligoCalc formula, worked out by hand.
        ("M13 forward (-20)", "GTAAAACGACGGCCAGT", 5308.40, 5228.47),
        ("T7 promoter", "TAATACGACTCACTATAGGG", 6204.98, 6125.07),
        ("dT20", "T" * 20, 6101.88, 6022.04),
    ],
)
def test_primers_agree_with_oligocalc(name, sequence, five_prime_p, oligocalc) -> None:
    assert _oligocalc(sequence) == pytest.approx(oligocalc, abs=0.005)
    phosphate = _exact(dna_molecular_weight(sequence, ends=Ends.FIVE_PRIME_PHOSPHATE))
    assert phosphate == pytest.approx(five_prime_p, abs=0.005)
    hydroxyl = _exact(dna_molecular_weight(sequence))  # 5'-OH is the default
    assert hydroxyl == pytest.approx(oligocalc, abs=0.2)


@pytest.mark.parametrize(
    ("file_name", "circular_ds", "linear_ds_phosphate"),
    [
        # Biopython 1.88 molecular_weight(double_stranded=True, circular=True / False).
        ("pUC19_L09137.2.gb", 1_659_679.27, 1_659_715.30),
        ("pUC19_M77789.2.gb", 1_659_679.27, 1_659_715.30),  # same plasmid, other strand
        ("pBR322_J01749.1.gb", 2_694_795.96, 2_694_831.99),
    ],
)
def test_plasmids_double_stranded(reference_dir, file_name, circular_ds, linear_ds_phosphate):
    sequence = _record(reference_dir, file_name).sequence
    circular = dna_molecular_weight(sequence, ends="circular", double_stranded=True)
    assert _exact(circular) == pytest.approx(circular_ds, abs=1.0)
    linear = dna_molecular_weight(sequence, ends="five_prime_phosphate", double_stranded=True)
    assert _exact(linear) == pytest.approx(linear_ds_phosphate, abs=1.0)


def test_strands_add_up_for_overhanging_ends() -> None:
    # An EcoRI fragment with GGATCC inside: both strands read 5'-AATTCGGATCCG-3' and
    # carry a 5'-phosphate; the duplex is 8 bp with 4-base 5' overhangs.
    top = "AATTCGGATCCG"
    bottom = "AATTC" + reverse_complement("GGATCC") + "G"
    whole = dna_molecular_weight(top, ends="five_prime_phosphate") + dna_molecular_weight(
        bottom, ends="five_prime_phosphate"
    )
    expected = bio_molecular_weight(top) + bio_molecular_weight(bottom)
    assert _exact(whole) == pytest.approx(expected)


# Lightest and heaviest reading of each code: C < T < A < G as dNMPs (Biopython tables),
# C < U < A < G as NMPs.
_READINGS = {
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}  # fmt: skip
_ORDER = {"C": 0, "T": 1, "U": 1, "A": 2, "G": 3}


def _resolve(sequence: str, pick, rna: bool) -> str:
    out = []
    for code in sequence:
        readings = _READINGS.get(code, code)
        if rna:
            readings = readings.replace("T", "U")
        out.append(pick(readings, key=_ORDER.__getitem__))
    return "".join(out)


@pytest.mark.parametrize("rna", [False, True])
def test_ambiguous_codes_give_a_range(rna: bool) -> None:
    alphabet = ("ACGU" if rna else "ACGT") * 3 + "RYSWKMBDHVN"
    seq_type = "RNA" if rna else "DNA"
    for sequence in _random_sequences(alphabet, 60):
        for double in (False, True):
            weight = dna_molecular_weight(
                sequence, ends="five_prime_phosphate", double_stranded=double, rna=rna
            )
            lightest = _resolve(sequence, min, rna)
            heaviest = _resolve(sequence, max, rna)
            # The partner strand of the lightest top strand is not the lightest partner
            # strand, so compare each strand on its own.
            low = bio_molecular_weight(lightest, seq_type)
            high = bio_molecular_weight(heaviest, seq_type)
            if double:
                partner = reverse_complement(sequence)
                low += bio_molecular_weight(_resolve(partner, min, rna), seq_type)
                high += bio_molecular_weight(_resolve(partner, max, rna), seq_type)
            assert weight.low == pytest.approx(low)
            assert weight.high == pytest.approx(high)
            assert weight.is_exact == (lightest == heaviest)


def test_acgtn_range() -> None:
    # N reads lightest as C and heaviest as G: ACGTC and ACGTG (Biopython, 5'-P).
    weight = dna_molecular_weight("ACGTN", ends="five_prime_phosphate")
    assert weight.low == pytest.approx(bio_molecular_weight("ACGTC"))
    assert weight.high == pytest.approx(bio_molecular_weight("ACGTG"))
    assert not weight.is_exact


def test_rna_records_written_with_t() -> None:
    # GenBank writes RNA with T; weighed as RNA, T counts as U.
    assert dna_molecular_weight("ACGT", rna=True) == dna_molecular_weight("ACGU")
    # A strand without U still has a partner strand of RNA (Biopython, seq_type "RNA").
    double = dna_molecular_weight(
        "AAC", ends="five_prime_phosphate", double_stranded=True, rna=True
    )
    assert _exact(double) == pytest.approx(bio_molecular_weight("AAC", "RNA", double_stranded=True))
    with pytest.raises(ValueError):
        dna_molecular_weight("ACGU", rna=False)


def test_empty_sequence_and_unknown_ends() -> None:
    assert dna_molecular_weight("") is None
    assert dna_molecular_weight("", ends="circular", double_stranded=True) is None
    with pytest.raises(ValueError):
        dna_molecular_weight("ACGT", ends="three_prime_phosphate")


def test_pmol_per_ug() -> None:
    # 1 µg / (1,659,679.27 g/mol) = 0.6025 pmol for pUC19 (10^6 / MW).
    assert pmol_per_ug(1_659_679.27) == pytest.approx(0.602526, abs=1e-6)
    assert pmol_per_ug(1e6) == pytest.approx(1.0)
    with pytest.raises(ValueError):
        pmol_per_ug(0)


# --- protein ---------------------------------------------------------------------------


def _translations(reference_dir) -> dict[str, str]:
    record = _record(reference_dir, "pBR322_J01749.1.gb")
    return {
        feature.qualifier("product"): feature.qualifier("translation")
        for feature in record.features
        if feature.type == "CDS"
    }


@pytest.mark.parametrize(
    ("product", "length", "expected"),
    [
        # Biopython 1.88 ProteinAnalysis.molecular_weight on the J01749.1 translations.
        ("beta-lactamase", 286, 31514.84),
        ("tetracycline resistance protein", 396, 41509.70),
        ("ROP protein", 63, 7227.97),
    ],
)
def test_protein_weights_of_pbr322(reference_dir, product, length, expected) -> None:
    protein = _translations(reference_dir)[product]
    assert len(protein) == length
    weight = protein_molecular_weight(protein)
    assert weight == pytest.approx(expected, abs=0.01)
    assert weight == pytest.approx(ProteinAnalysis(protein).molecular_weight(), abs=1e-6)
    assert protein_molecular_weight(protein + "*") == weight  # a final stop is left out


def test_protein_agrees_with_biopython() -> None:
    rng = random.Random(286)
    residues = "ACDEFGHIKLMNPQRSTVWY"
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for _ in range(100):
            protein = "".join(rng.choice(residues) for _ in range(rng.randint(1, 400)))
            assert protein_molecular_weight(protein) == pytest.approx(
                ProteinAnalysis(protein).molecular_weight(), abs=1e-6
            )


@pytest.mark.parametrize("protein", ["MKXL", "MBL", "MZL", "MJL", "MK*L", "", "*"])
def test_protein_without_single_mass(protein: str) -> None:
    assert protein_molecular_weight(protein) is None


def test_not_a_protein() -> None:
    with pytest.raises(ValueError):
        protein_molecular_weight("MK1L")
