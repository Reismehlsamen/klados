"""Pairwise alignment of DNA and protein: scores, columns, differences, consensus, circular
molecules, where the letters come from, and the files the alignment is written to.

Expected values come from textbooks and public entries: the worked examples of the
Needleman-Wunsch and Smith-Waterman articles of Wikipedia, the BLOSUM50 example of
Durbin et al. (1998, Biological Sequence Analysis, ch. 2), and the two GenBank entries of
pUC19 in ``tests/reference/`` (L09137.2 is pUC19c, the same plasmid written from the other
strand). Scores of random pairs are checked against Gotoh's recursion written out below,
independently of Biopython's aligner.
"""

from __future__ import annotations

import math
import random
from pathlib import Path

import pytest
from Bio import AlignIO
from Bio.Align import substitution_matrices

from core.align import (
    MAX_CELLS,
    AlignmentTooLarge,
    AlignMode,
    ColumnKind,
    PairwiseSettings,
    SequenceKind,
    align_pair,
    guess_kind,
    source_from_feature,
    source_from_location,
    source_from_record,
    sources_from_file,
    sources_from_text,
)
from core.align.pairwise import orient_circular
from core.io import (
    AlignmentFormat,
    SequenceFileError,
    alignment_format_for_suffix,
    clustal_text,
    read_file,
    write_alignment,
)
from core.model import (
    Feature,
    Location,
    Qualifier,
    Segment,
    SequenceRecord,
    Topology,
    reverse_complement,
)
from tests.conftest import REFERENCE_DIR, REFERENCE_SEQUENCE

PROTEIN = SequenceKind.PROTEIN


def _simple(match: float, mismatch: float, gap: float, mode=AlignMode.GLOBAL) -> PairwiseSettings:
    return PairwiseSettings(
        mode=mode, matrix="Simple", match=match, mismatch=mismatch, gap_open=gap, gap_extend=gap
    )


# ---------------------------------------------------------------------- textbook examples


def test_needleman_wunsch_example_of_wikipedia() -> None:
    """GCATGCG against GATTACA, match +1, mismatch -1, gap -1: score 0."""
    alignment = align_pair("GCATGCG", "GATTACA", _simple(1, 1, 1))
    assert alignment.score == 0
    assert alignment.aligned_first() == "GCATG-CG"
    assert alignment.aligned_second() == "G-ATTACA"
    assert alignment.match_line() == "* **  * "
    # G, A, T and C identical (4 of 8 columns), G/T and G/A mismatches, two gaps.
    assert alignment.identities == 4
    assert alignment.gaps == 2
    assert alignment.identity == pytest.approx(4 / 8)


def test_smith_waterman_example_of_wikipedia() -> None:
    """TGTTACGG against GGTTGACTA, match +3, mismatch -3, linear gap -2: score 13,
    GTT-AC over GTTGAC."""
    alignment = align_pair("TGTTACGG", "GGTTGACTA", _simple(3, 3, 2, AlignMode.LOCAL))
    assert alignment.score == 13
    assert alignment.aligned_first() == "GTT-AC"
    assert alignment.aligned_second() == "GTTGAC"
    assert alignment.first_range == (1, 6)
    assert alignment.second_range == (1, 7)
    [gap] = alignment.differences
    assert gap.kind is ColumnKind.GAP_IN_FIRST
    assert (gap.first_start, gap.first_length) == (4, 0)  # between T and A of the first
    assert (gap.second_start, gap.second_residues) == (4, "G")


def test_blosum50_example_of_durbin() -> None:
    """HEAGAWGHEE against PAWHEAE, BLOSUM50, linear gap -8: best local score 28,
    AWGHE over AW-HE (Durbin et al. 1998, fig. 2.6)."""
    settings = PairwiseSettings(
        kind=PROTEIN, mode=AlignMode.LOCAL, matrix="BLOSUM50", gap_open=8, gap_extend=8
    )
    alignment = align_pair("HEAGAWGHEE", "PAWHEAE", settings)
    assert alignment.score == 28
    assert alignment.aligned_first() == "AWGHE"
    assert alignment.aligned_second() == "AW-HE"
    assert alignment.match_line() == "** **"
    assert alignment.consensus() == "AW-HE"


def test_global_blosum50_example_of_durbin() -> None:
    """The same pair aligned globally: score 1 (Durbin et al. 1998, fig. 2.5)."""
    settings = PairwiseSettings(kind=PROTEIN, matrix="BLOSUM50", gap_open=8, gap_extend=8)
    alignment = align_pair("HEAGAWGHEE", "PAWHEAE", settings)
    assert alignment.score == 1
    assert alignment.aligned_first().replace("-", "") == "HEAGAWGHEE"
    assert alignment.aligned_second().replace("-", "") == "PAWHEAE"


# ---------------------------------------------------------------------- against Gotoh


def _gotoh(a: str, b: str, score, gap_open: float, gap_extend: float, mode: AlignMode) -> float:
    """The best score by Gotoh's recursion: M ends in a pair, X in a gap of b, Y in a gap
    of a. A gap of n columns costs open + (n - 1) * extend."""
    n, m = len(a), len(b)
    low = -math.inf
    local = mode is AlignMode.LOCAL
    free = mode is AlignMode.ENDS_FREE
    M = [[low] * (m + 1) for _ in range(n + 1)]
    X = [[low] * (m + 1) for _ in range(n + 1)]
    Y = [[low] * (m + 1) for _ in range(n + 1)]
    M[0][0] = 0.0
    if not local:
        for i in range(1, n + 1):
            X[i][0] = 0.0 if free else -gap_open - (i - 1) * gap_extend
        for j in range(1, m + 1):
            Y[0][j] = 0.0 if free else -gap_open - (j - 1) * gap_extend
    best = 0.0 if local else low
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            before = max(M[i - 1][j - 1], X[i - 1][j - 1], Y[i - 1][j - 1])
            if local:
                before = max(before, 0.0)
            M[i][j] = score(a[i - 1], b[j - 1]) + before
            X[i][j] = max(M[i - 1][j] - gap_open, X[i - 1][j] - gap_extend, Y[i - 1][j] - gap_open)
            Y[i][j] = max(M[i][j - 1] - gap_open, Y[i][j - 1] - gap_extend, X[i][j - 1] - gap_open)
            if local:
                best = max(best, M[i][j])
    if local:
        return best
    if free:
        ends = [max(M[i][m], X[i][m], Y[i][m]) for i in range(n + 1)]
        ends += [max(M[n][j], X[n][j], Y[n][j]) for j in range(m + 1)]
        return max(ends)
    return max(M[n][m], X[n][m], Y[n][m])


def _column_score(alignment, score, gap_open, gap_extend) -> float:
    """The score of the columns as given, counted independently of the aligner."""
    first, second = alignment.aligned_first(), alignment.aligned_second()
    free = alignment.settings.mode is AlignMode.ENDS_FREE
    total, previous = 0.0, None
    length = len(first)
    for column, (x, y) in enumerate(zip(first, second, strict=True)):
        if x != "-" and y != "-":
            total += score(x, y)
            previous = None
            continue
        state = "x" if y == "-" else "y"
        if free:
            row = alignment.first_columns if state == "y" else alignment.second_columns
            at_start = all(i < 0 for i in row[: column + 1])
            at_end = all(i < 0 for i in row[column:])
            if at_start or at_end:
                previous = state
                continue
        total -= gap_extend if previous == state else gap_open
        previous = state
    assert length == len(alignment)
    return total


@pytest.mark.parametrize("mode", list(AlignMode))
@pytest.mark.parametrize("kind", list(SequenceKind))
def test_scores_agree_with_gotohs_recursion(mode: AlignMode, kind: SequenceKind) -> None:
    rng = random.Random(f"{mode.value}{kind.value}")
    letters = "ACGT" if kind is SequenceKind.DNA else "ACDEFGHIKLMNPQRSTVWY"
    name = "NUC.4.4" if kind is SequenceKind.DNA else "BLOSUM62"
    matrix = substitution_matrices.load(name)

    def score(x: str, y: str) -> float:
        return float(matrix[x, y])

    for _ in range(12):
        a = "".join(rng.choice(letters) for _ in range(rng.randint(5, 40)))
        b = list(a)
        for _ in range(rng.randint(0, 8)):
            position = rng.randrange(len(b))
            action = rng.choice("sid")
            if action == "s":
                b[position] = rng.choice(letters)
            elif action == "i":
                b.insert(position, rng.choice(letters))
            elif len(b) > 3:
                del b[position]
        b = "".join(b)
        gap_open, gap_extend = rng.choice([(10, 0.5), (5, 2), (3, 3)])
        settings = PairwiseSettings(kind=kind, mode=mode, gap_open=gap_open, gap_extend=gap_extend)
        alignment = align_pair(a, b, settings)
        assert alignment.score == pytest.approx(_gotoh(a, b, score, gap_open, gap_extend, mode))
        if len(alignment):
            assert _column_score(alignment, score, gap_open, gap_extend) == pytest.approx(
                alignment.score
            )
        if mode is not AlignMode.LOCAL:
            assert alignment.aligned_first().replace("-", "") == a
            assert alignment.aligned_second().replace("-", "") == b


# ---------------------------------------------------------------------- columns


def test_gaps_lie_leftmost_in_a_run_of_equal_bases() -> None:
    alignment = align_pair("CCAAAAGG", "CCAAAGG")
    assert alignment.aligned_second() == "CC-AAAGG"
    [gap] = alignment.differences
    assert gap.kind is ColumnKind.GAP_IN_SECOND
    assert (gap.first_start, gap.first_residues) == (2, "A")
    assert gap.second_start == 2


def test_free_end_gaps_place_a_gene_inside_a_longer_sequence() -> None:
    gene = "ATGGCTAGCAAAGGAGAAGAAC"
    longer = "GGGCCCTTTAAA" + gene + "TTTGGGCCCAAA"
    ends_free = align_pair(longer, gene, PairwiseSettings(mode=AlignMode.ENDS_FREE))
    assert ends_free.aligned_second() == "-" * 12 + gene + "-" * 12
    assert ends_free.score == 5 * len(gene)
    # Scored end gaps cost 2 x (10 + 11 x 0.5).
    scored = align_pair(longer, gene)
    assert scored.score == 5 * len(gene) - 2 * (10 + 11 * 0.5)


def test_identity_similarity_and_consensus_of_dna_with_codes() -> None:
    # A/A identical, R/G similar (R may be G), C/T mismatch, N/N similar (unsure).
    alignment = align_pair("ARCNA", "AGTNA", _simple(2, 3, 5))
    assert alignment.kinds == (
        ColumnKind.IDENTICAL,
        ColumnKind.SIMILAR,
        ColumnKind.MISMATCH,
        ColumnKind.SIMILAR,
        ColumnKind.IDENTICAL,
    )
    assert alignment.consensus() == "ARYNA"  # C or T is Y
    assert alignment.identity == pytest.approx(2 / 5)
    assert alignment.similarity == pytest.approx(4 / 5)
    assert [d.kind for d in alignment.differences] == [
        ColumnKind.SIMILAR,
        ColumnKind.MISMATCH,
        ColumnKind.SIMILAR,
    ]


def test_rna_is_compared_with_dna() -> None:
    alignment = align_pair("ACGUACGU", "ACGTACGT")
    assert alignment.identity == 1
    assert alignment.aligned_first() == "ACGUACGU"
    assert alignment.consensus() == "ACGTACGT"


def test_protein_similarity_follows_the_matrix() -> None:
    # I/L scores 2 in BLOSUM62 (similar), W/G -2 (mismatch).
    alignment = align_pair("MKIW", "MKLG", PairwiseSettings(kind=PROTEIN))
    assert alignment.match_line() == "**: "
    assert alignment.consensus() == "MKXX"


def test_letters_without_a_score_are_scored_as_x_and_named() -> None:
    alignment = align_pair("MKUAG", "MKCAG", PairwiseSettings(kind=PROTEIN))
    assert alignment.notes == ("U in the first sequence is scored as X",)
    assert alignment.aligned_first() == "MKUAG"


def test_wrong_letters_and_sizes_are_refused() -> None:
    with pytest.raises(ValueError, match="no DNA"):
        align_pair("ACGT", "ACQT")
    with pytest.raises(ValueError, match="empty"):
        align_pair("", "ACGT")
    with pytest.raises(ValueError, match="no matrix"):
        align_pair("ACGT", "ACGT", PairwiseSettings(matrix="BLOSUM62"))
    side = math.isqrt(MAX_CELLS) + 1
    with pytest.raises(AlignmentTooLarge):
        align_pair("A" * side, "A" * side)


def test_the_kind_is_guessed_from_the_letters() -> None:
    assert guess_kind("ACGTNNRY") is SequenceKind.DNA
    assert guess_kind("acgu") is SequenceKind.DNA
    assert guess_kind("MKVLAAGIW*") is SequenceKind.PROTEIN
    assert guess_kind("HHHHHH") is SequenceKind.PROTEIN  # H is a code, but no DNA is all H
    assert guess_kind("NNKNNKNNK") is SequenceKind.DNA  # a degenerate primer


# ---------------------------------------------------------------------- circular DNA


def test_puc19c_is_puc19_from_the_other_strand() -> None:
    puc19c = read_file(REFERENCE_DIR / "pUC19_L09137.2.gb").records[0]
    puc19 = read_file(REFERENCE_DIR / "pUC19_M77789.2.gb").records[0]
    orientation = orient_circular(puc19c.sequence, puc19.sequence)
    assert orientation.reverse
    second = source_from_record(puc19).oriented(orientation.rotation, orientation.reverse)
    # Checked base by base, without the aligner: the two entries are the same molecule.
    assert second.sequence == puc19c.sequence
    alignment = align_pair(puc19c.sequence, second.sequence)
    assert alignment.identity == 1
    assert not alignment.differences
    # Base 1 of pUC19c pairs with the base of pUC19 the rotation puts first.
    assert second.original_index(0) == (orientation.rotation - 1) % len(puc19)
    assert second.original == puc19.sequence


def test_orientation_of_a_rotated_copy_with_differences() -> None:
    rng = random.Random(7)
    first = "".join(rng.choice("ACGT") for _ in range(3000))
    changed = list(first)
    changed[1500] = "A" if changed[1500] != "A" else "C"
    del changed[2000:2010]
    changed = "".join(changed)
    for rotation in (0, 1, 777, 2989):
        rotated = changed[rotation:] + changed[:rotation]
        for reverse in (False, True):
            given = reverse_complement(rotated) if reverse else rotated
            orientation = orient_circular(first, given)
            assert orientation.reverse is reverse
            source = sources_from_text(given)[0][0]
            turned = source.oriented(orientation.rotation, orientation.reverse)
            alignment = align_pair(first, turned.sequence)
            assert [d.kind for d in alignment.differences] == [
                ColumnKind.MISMATCH,
                ColumnKind.GAP_IN_SECOND,
            ]
            gap = alignment.differences[1]
            assert gap.first_length == 10


def test_ranges_of_a_turned_source_are_those_of_the_original() -> None:
    record = SequenceRecord("ring", "AACCGGTTAC", topology=Topology.CIRCULAR)
    source = source_from_record(record)
    turned = source.oriented(7, False)  # TAC AACCGGT
    assert turned.sequence == "TACAACCGGT"
    assert turned.original_ranges(0, 5) == [(7, 10), (0, 2)]
    assert turned.locate(0, 5) == Location((Segment(7, 10), Segment(0, 2)))
    back = turned.oriented(0, True)
    assert back.sequence == reverse_complement(record.sequence)
    assert back.original_ranges(0, 2) == [(8, 10)]
    assert back.original_index(0) == 9
    assert back.locate(0, 2) == Location.simple(8, 10)


# ---------------------------------------------------------------------- sources


@pytest.fixture
def reference_record() -> SequenceRecord:
    return read_file(REFERENCE_DIR / "synthetic_circular.gb").records[0]


def _feature(record: SequenceRecord, label: str) -> Feature:
    return next(f for f in record.features if f.label == label)


def test_a_feature_on_the_reverse_strand_maps_back_to_its_bases(reference_record) -> None:
    gene = next(f for f in reference_record.features if f.type == "gene")
    source = source_from_feature(reference_record, gene)
    assert source.sequence == "GCCAGTGAATTCGAGCTCGGTACCCGGGGA"  # tests/reference/README.md
    # The first five letters read the bottom strand from base 80 down to 76.
    assert source.locate(0, 5) == Location.simple(75, 80)
    assert source.is_part_of(reference_record)


def test_a_feature_across_the_origin_maps_to_both_ends(reference_record) -> None:
    source = source_from_feature(reference_record, _feature(reference_record, "spans origin"))
    assert source.sequence == "CCCTGGCGTTATGACCATGA"
    location = source.locate(8, 12)
    assert [(s.start, s.end) for s in location.segments] == [(118, 120), (0, 2)]


def test_the_protein_of_a_cds_maps_each_residue_to_its_codon() -> None:
    cds = Feature("CDS", Location.simple(3, 18), (Qualifier("label", "orf"),))
    record = SequenceRecord("r", "CCC" + "ATGAAATTTGGGTAA" + "CCC")
    source = source_from_feature(record, cds, protein=True)
    assert source.kind is PROTEIN
    assert source.sequence == "MKFG"  # the stop at the end is left off
    assert source.locate(1, 3) == Location.simple(6, 12)
    shifted = Feature("CDS", Location.simple(2, 18), (Qualifier("codon_start", "2"),))
    assert source_from_feature(record, shifted, protein=True).locate(0, 1) == Location.simple(3, 6)


def test_a_selected_stretch_is_a_source(reference_record) -> None:
    source = source_from_location(reference_record, Location.simple(10, 40))
    assert source.sequence == REFERENCE_SEQUENCE[10:40]
    assert source.locate(0, 30) == Location.simple(10, 40)
    assert not source.circular


def test_text_gives_fasta_records_or_bare_letters() -> None:
    sources, notes = sources_from_text(">one\nACGT ACGT\n12 AC-GT\n>two protein\nMKVL*\n")
    assert [(s.name, s.sequence, s.kind) for s in sources] == [
        ("one", "ACGTACGTACGT", SequenceKind.DNA),
        ("two protein", "MKVL", PROTEIN),
    ]
    assert notes == ["one: 1 gap characters were dropped"]
    [bare], _ = sources_from_text("mkvlaag", "pasted")
    assert (bare.name, bare.sequence, bare.kind) == ("pasted", "MKVLAAG", PROTEIN)
    with pytest.raises(ValueError):
        sources_from_text(">empty\n\n")
    with pytest.raises(ValueError, match="unexpected"):
        sources_from_text("ACGT#")


def test_files_give_dna_records_and_protein_fasta(tmp_path: Path) -> None:
    sources, _ = sources_from_file(REFERENCE_DIR / "synthetic_circular.gb")
    assert [(s.sequence, s.circular, s.origin) for s in sources] == [
        (REFERENCE_SEQUENCE, True, None)
    ]
    proteins = tmp_path / "proteins.fasta"
    proteins.write_text(">gfp\nMSKGEELFTGVVPILVELDGDVNGHKF\n>tag\nHHHHHH\n", encoding="utf-8")
    sources, _ = sources_from_file(proteins)
    assert [(s.name, s.kind) for s in sources] == [("gfp", PROTEIN), ("tag", PROTEIN)]
    nonsense = tmp_path / "nonsense.txt"
    nonsense.write_text("this is no sequence file", encoding="utf-8")
    with pytest.raises(SequenceFileError):
        sources_from_file(nonsense)


# ---------------------------------------------------------------------- files


def test_fasta_and_clustal_files_read_back_with_biopython(tmp_path: Path) -> None:
    rng = random.Random(3)
    first = "".join(rng.choice("ACGT") for _ in range(150))
    second = first[:40] + first[50:120] + "GGG" + first[120:]
    alignment = align_pair(first, second)
    rows = [("pUC19 copy", alignment.aligned_first()), ("pUC19 copy", alignment.aligned_second())]

    fasta = tmp_path / "pair.fasta"
    warnings = write_alignment(fasta, rows, AlignmentFormat.FASTA)
    assert len(warnings) == 2  # a blank, and the second of the same name
    read = AlignIO.read(fasta, "fasta")
    assert [r.id for r in read] == ["pUC19_copy", "pUC19_copy_2"]
    assert [str(r.seq) for r in read] == [letters for _, letters in rows]

    clustal = tmp_path / "pair.aln"
    write_alignment(clustal, rows, AlignmentFormat.CLUSTAL, alignment.match_line())
    read = AlignIO.read(clustal, "clustal")
    assert [str(r.seq) for r in read] == [letters for _, letters in rows]
    assert read.column_annotations["clustal_consensus"] == alignment.match_line()


def test_clustal_blocks_are_sixty_columns() -> None:
    text, _ = clustal_text([("a", "A" * 130), ("b", "A" * 130)], "*" * 130)
    lines = text.splitlines()
    assert lines[0].startswith("CLUSTAL")
    block = [line for line in lines if line.startswith("a ")]
    assert [len(line.split()[1]) for line in block] == [60, 60, 10]
    assert alignment_format_for_suffix(".ALN") is AlignmentFormat.CLUSTAL
    assert alignment_format_for_suffix(".fa") is AlignmentFormat.FASTA
    assert alignment_format_for_suffix(".gb") is None
    with pytest.raises(ValueError):
        clustal_text([("a", "AC"), ("b", "A")])
