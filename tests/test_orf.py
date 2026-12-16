"""ORF search (core/analysis/orf.py) against annotated genes and an independent reference.

Expected values and their sources:

- pBR322, NCBI GenBank J01749.1 (tests/reference): the annotated CDS of tet (86..1276) and
  bla (complement(3293..4153)) with their /translation qualifiers; the rop CDS 1915..2106
  starts with GTG, so under ATG-only rules the ORF covering it starts at the upstream ATG
  (1882..2106, 74 aa, whose residues 12..74 are the annotated 63-aa Rop protein); with the
  alternative starts of table 11 it grows to 1747..2106 (119 aa).
- pUC19, NCBI GenBank L09137.2 and M77789.2: two independent records of the same plasmid,
  M77789.2 being the reverse complement of L09137.2 rotated by 2002 bp. The pUC19 bla
  (complement(1626..2486)) differs from the annotated pBR322 bla only at residues 82
  (V -> I) and 182 (A -> V). lacZ alpha (complement(146..469), 107 aa) begins like E. coli
  lacZ (NCBI J01636.1: MTMITDSLAVVLQRR...) with the 20 polylinker residues
  PSLHACRSTLEDPRVPSSNS in place of lacZ residues 6-7 (DS). The ORF across the origin of
  M77789.2 has the same protein as L09137.2 558..707.
  These positions come from the research notes (orf-gc-mw.md), checked there by protein
  identity with the annotated genes.
- An independent brute-force implementation below (codon by codon around the circle,
  Biopython for every codon) must give the same ORFs on random sequences.
"""

from __future__ import annotations

import random
import time
from pathlib import Path

import pytest
from Bio.Data import CodonTable
from Bio.Seq import Seq
from Bio.Seq import translate as bio_translate

from core.analysis.orf import (
    DEFAULT_MIN_CODONS,
    MIN_CODONS_FLOOR,
    START_MODES,
    Orf,
    find_orfs,
    find_orfs_and_open_frames,
    frames_without_stop,
)
from core.analysis.translation import translate, translate_frame
from core.io import read_file
from core.model import Location, Segment, SequenceRecord, Strand, reverse_complement


def _record(reference_dir: Path, name: str) -> SequenceRecord:
    result = read_file(reference_dir / name)
    assert result.warnings == ()
    (record,) = result.records
    return record


@pytest.fixture(scope="module")
def pbr322(reference_dir: Path) -> SequenceRecord:
    return _record(reference_dir, "pBR322_J01749.1.gb")


@pytest.fixture(scope="module")
def puc19(reference_dir: Path) -> SequenceRecord:
    return _record(reference_dir, "pUC19_L09137.2.gb")


@pytest.fixture(scope="module")
def puc19_m77789(reference_dir: Path) -> SequenceRecord:
    return _record(reference_dir, "pUC19_M77789.2.gb")


def _at(orfs: tuple[Orf, ...], insdc: str) -> Orf:
    found = [orf for orf in orfs if orf.location.to_insdc() == insdc]
    assert len(found) == 1, f"no single ORF at {insdc}: {[o.location.to_insdc() for o in orfs]}"
    return found[0]


def _cds(record: SequenceRecord, key: str, value: str):
    (feature,) = [f for f in record.features if f.type == "CDS" and f.qualifier(key) == value]
    return feature


def _positions(orf: Orf) -> tuple[int, ...]:
    """Top-strand positions of the ORF's bases in reading order."""
    result: list[int] = []
    for segment in orf.location.segments:
        if segment.strand is Strand.FORWARD:
            result.extend(range(segment.start, segment.end))
        else:
            result.extend(range(segment.end - 1, segment.start - 1, -1))
    return tuple(result)


def _read(sequence: str, orf: Orf) -> list[str]:
    """The ORF's bases as its strand reads them: complemented on the reverse strand."""
    if orf.strand is Strand.FORWARD:
        return [sequence[p] for p in _positions(orf)]
    return [reverse_complement(sequence[p]) for p in _positions(orf)]


def _check_consistent(orf: Orf, sequence: str, circular: bool, starts: str) -> None:
    """The location reads to the protein, the frame matches translation.py."""
    record_sequence = "".join(_read(sequence, orf))
    assert record_sequence[:3] == orf.start_codon
    coding = record_sequence[:-3] if orf.has_stop else record_sequence
    protein = translate(coding, orf.table)
    if starts == "alternative":
        protein = "M" + protein[1:]
    assert protein == orf.protein
    assert orf.codons == len(orf.protein)
    if orf.has_stop:
        assert translate(record_sequence[-3:], orf.table) == "*"
        assert len(record_sequence) == 3 * orf.codons + 3
    if circular:
        assert len(record_sequence) <= len(sequence)
    # The 5' codon lies where translate_frame puts codons of the ORF's frame, unless it
    # runs across the origin itself, where translate_frame has no codon.
    first = _positions(orf)[:3]
    if max(first) - min(first) == 2:
        frame = translate_frame(sequence, orf.frame, orf.table)
        assert frame.codon_start(_codon_index(frame, min(first))) == min(first)


def _codon_index(frame, lowest: int) -> int:
    offset = abs(frame.frame) - 1
    if frame.frame > 0:
        assert (lowest - offset) % 3 == 0
        return (lowest - offset) // 3
    distance = frame.sequence_length - offset - 3 - lowest
    assert distance % 3 == 0
    return distance // 3


# --- annotated genes ------------------------------------------------------------------


def test_pbr322_tet_and_bla_equal_the_annotated_cds(pbr322: SequenceRecord) -> None:
    orfs = find_orfs(pbr322.sequence, pbr322.is_circular)  # defaults: ATG, table 1, 100

    tet = _at(orfs, "86..1276")
    assert tet.codons == 396
    assert tet.frame == 2
    assert tet.strand is Strand.FORWARD
    assert tet.start_codon == "ATG"
    assert tet.has_stop and not tet.ambiguous
    assert tet.protein == _cds(pbr322, "gene", "tet").qualifier("translation")
    assert tet.location == _cds(pbr322, "gene", "tet").location

    bla = _at(orfs, "complement(3293..4153)")
    assert bla.codons == 286
    assert bla.frame == -2
    assert bla.location.segments == (Segment(3292, 4153, Strand.REVERSE),)
    assert bla.protein == _cds(pbr322, "gene", "bla").qualifier("translation")

    for orf in orfs:
        _check_consistent(orf, pbr322.sequence, True, "atg")


def test_table_11_gives_the_same_orfs_with_atg_only(pbr322: SequenceRecord) -> None:
    standard = find_orfs(pbr322.sequence, True, min_codons=25)
    bacterial = find_orfs(pbr322.sequence, True, min_codons=25, table=11)
    assert [o.location for o in standard] == [o.location for o in bacterial]
    assert {o.table for o in bacterial} == {11}


def test_rop_is_extended_to_the_upstream_atg(pbr322: SequenceRecord) -> None:
    rop = _cds(pbr322, "product", "ROP protein")
    assert rop.location.to_insdc() == "1915..2106"
    annotated = rop.qualifier("translation")
    assert len(annotated) == 63

    atg = _at(find_orfs(pbr322.sequence, True, min_codons=25, table=11), "1882..2106")
    assert atg.codons == 74
    # The annotated protein starts at the GTG codon 1915..1917, which GenBank gives as M
    # (initiator); inside the ATG ORF the same codon reads V.
    assert atg.protein[11] == "V" and annotated[0] == "M"
    assert atg.protein[12:] == annotated[1:]
    assert atg.protein.startswith("MNRNPPYTEASVTKQEK")
    assert atg.protein.endswith("ENL")

    alternative = find_orfs(pbr322.sequence, True, min_codons=25, table=11, starts="alternative")
    longer = _at(alternative, "1747..2106")
    assert longer.codons == 119
    assert longer.protein[0] == "M"
    assert longer.protein.endswith(atg.protein)
    assert longer.start_codon in CodonTable.unambiguous_dna_by_id[11].start_codons
    for orf in alternative:
        _check_consistent(orf, pbr322.sequence, True, "alternative")


def test_puc19_bla_and_lacz_alpha(pbr322: SequenceRecord, puc19: SequenceRecord) -> None:
    orfs = find_orfs(puc19.sequence, True)

    bla = _at(orfs, "complement(1626..2486)")
    assert bla.codons == 286
    pbr322_bla = _cds(pbr322, "gene", "bla").qualifier("translation")
    differences = [
        (i + 1, a, b)
        for i, (a, b) in enumerate(zip(pbr322_bla, bla.protein, strict=True))
        if a != b
    ]
    assert differences == [(82, "V", "I"), (182, "A", "V")]

    lacz = _at(orfs, "complement(146..469)")
    assert lacz.codons == 107
    assert lacz.protein == (
        "MTMITPSLHACRSTLEDPRVPSSNSLAVVLQRRDWENPGVTQLNRLAAHPPFASWRNSEEARTDRPSQQLRSLNGEWR"
        "LMRYFLLTHLCGISHRIWCTLSTICSDAA"
    )
    # E. coli lacZ (J01636.1) N-terminus with the polylinker in place of residues 6-7.
    lacz_n_terminus = "MTMITDSLAVVLQRRDWENPGVTQLNRLAAHPPFASWRNSEEARTDRPSQQLRSLNGEWR"
    assert lacz.protein.startswith(lacz_n_terminus[:5] + "PSLHACRSTLEDPRVPSSNS")
    assert lacz.protein[25:].startswith(lacz_n_terminus[7:])

    # At 100 codons the map of pUC19 shows bla, lacZ alpha and one more ORF.
    assert len(orfs) == 3
    for orf in orfs:
        _check_consistent(orf, puc19.sequence, True, "atg")


def test_orf_across_the_origin_matches_the_other_record(
    puc19: SequenceRecord, puc19_m77789: SequenceRecord
) -> None:
    options = {"min_codons": 25, "table": 11}
    spanning = _at(
        find_orfs(puc19_m77789.sequence, True, **options), "complement(join(2664..2686,1..127))"
    )
    # Biological order: the 5' part up to the origin first.
    assert spanning.location.segments == (
        Segment(0, 127, Strand.REVERSE),
        Segment(2663, 2686, Strand.REVERSE),
    )
    assert spanning.codons == 49
    assert spanning.frame == -(2559 % 3 + 1)  # 5' codon ends 2686 - 127 bases before the end
    assert puc19_m77789.extract(spanning.location)[:-3] != ""
    assert translate(puc19_m77789.extract(spanning.location)) == spanning.protein + "*"

    same = _at(find_orfs(puc19.sequence, True, **options), "558..707")
    assert same.protein == spanning.protein
    assert spanning.protein.startswith("MSELTHINCVAL")
    assert spanning.protein.endswith("LAH")
    _check_consistent(spanning, puc19_m77789.sequence, True, "atg")


@pytest.mark.parametrize("starts", START_MODES)
def test_both_puc19_records_give_the_same_orfs(
    puc19: SequenceRecord, puc19_m77789: SequenceRecord, starts: str
) -> None:
    def proteins(record):
        return sorted(
            o.protein for o in find_orfs(record.sequence, True, min_codons=25, starts=starts)
        )

    assert proteins(puc19) == proteins(puc19_m77789)


def test_orf_counts_regression(pbr322: SequenceRecord, puc19: SequenceRecord) -> None:
    # Regression only: the same counts came from the independent prototype in the
    # research notes; not yet cross-checked against EMBOSS getorf.
    def count(record, circular, minimum):
        return len(find_orfs(record.sequence, circular, min_codons=minimum, table=11))

    assert [count(pbr322, True, m) for m in (25, 50, 75, 100, 150)] == [35, 15, 9, 7, 3]
    assert count(pbr322, False, 25) == 34
    assert [count(puc19, True, m) for m in (25, 50, 75, 100, 150)] == [16, 7, 4, 3, 1]
    assert count(puc19, False, 25) == 15


# --- invariances ----------------------------------------------------------------------


def _shape(orfs, transform) -> set:
    return {
        (o.strand, tuple(transform(p) for p in _positions(o)), o.protein, o.start_codon)
        for o in orfs
    }


@pytest.mark.parametrize("starts", START_MODES)
@pytest.mark.parametrize("shift", [1, 2, 1000, 2002, 4360])
def test_rotation_does_not_change_the_orfs(pbr322: SequenceRecord, starts: str, shift: int) -> None:
    sequence = pbr322.sequence
    n = len(sequence)
    rotated = sequence[shift:] + sequence[:shift]
    original = find_orfs(sequence, True, min_codons=25, starts=starts)
    moved = find_orfs(rotated, True, min_codons=25, starts=starts)
    assert _shape(moved, lambda p: (p + shift) % n) == _shape(original, lambda p: p)


@pytest.mark.parametrize("circular", [True, False])
@pytest.mark.parametrize("starts", START_MODES)
def test_reverse_complement_mirrors_the_orfs(
    puc19: SequenceRecord, circular: bool, starts: str
) -> None:
    sequence = puc19.sequence
    n = len(sequence)
    options = {"min_codons": 25, "starts": starts, "include_open_ends": True}
    original = find_orfs(sequence, circular, **options)
    mirrored = find_orfs(reverse_complement(sequence), circular, **options)
    flipped = {
        (Strand(-strand), positions, protein, codon)
        for strand, positions, protein, codon in _shape(mirrored, lambda p: n - 1 - p)
    }
    assert flipped == _shape(original, lambda p: p)


# --- constructed cases ----------------------------------------------------------------


@pytest.mark.parametrize("codons", [MIN_CODONS_FLOOR, DEFAULT_MIN_CODONS])
def test_minimum_length_is_inclusive(codons: int) -> None:
    sequence = "CC" + "ATG" + "GCT" * (codons - 1) + "TAA" + "CC"
    insdc = f"3..{2 + 3 * codons + 3}"
    found = _at(find_orfs(sequence, False, min_codons=codons), insdc)
    assert found.codons == codons
    assert found.protein == "M" + "A" * (codons - 1)
    assert all(
        o.location.to_insdc() != insdc for o in find_orfs(sequence, False, min_codons=codons + 1)
    )


def test_invalid_options_are_refused() -> None:
    with pytest.raises(ValueError, match="at least 10"):
        find_orfs("ATG" * 20, False, min_codons=MIN_CODONS_FLOOR - 1)
    with pytest.raises(ValueError, match="start codon mode"):
        find_orfs("ATG" * 20, False, starts="gtg")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="genetic code 7"):
        find_orfs("ATG" * 20, False, table=7)
    with pytest.raises(ValueError, match="not a nucleotide"):
        find_orfs("ATGX" * 20, False)


def test_orf_ending_exactly_at_the_origin() -> None:
    sequence = "GG" + "ATG" + "GCT" * 30 + "TAA"
    n = len(sequence)
    forward = _at(find_orfs(sequence, True, min_codons=10), f"3..{n}")
    assert forward.location.segments == (Segment(2, n),)
    assert forward.codons == 31

    reverse = _at(find_orfs(reverse_complement(sequence), True, min_codons=10), "complement(1..96)")
    assert reverse.location.segments == (Segment(0, 96, Strand.REVERSE),)
    assert reverse.protein == forward.protein
    # The first codon ends 2 bases before the end of the top strand: frame -3, as
    # translate_frame(sequence, -3) reads from the third-to-last base.
    assert reverse.frame == -3


def test_forward_orf_across_the_origin() -> None:
    sequence = "GG" + "ATG" + "GCT" * 30 + "TAA"
    rotated = sequence[50:] + sequence[:50]  # the ATG now lies at 98 - 50 + 2 = 50
    n = len(rotated)
    orf = _at(find_orfs(rotated, True, min_codons=10), f"join(51..{n},1..48)")
    assert orf.location.segments == (Segment(50, n), Segment(0, 48))
    assert orf.frame == 50 % 3 + 1
    assert orf.protein == "M" + "A" * 30
    assert find_orfs(rotated, False, min_codons=10) == ()  # cut open, the ORF is gone


@pytest.mark.parametrize("extra", [0, 1, 2])
def test_circle_without_any_stop(extra: int) -> None:
    rng = random.Random(7)
    sequence = "ATG" + "".join(rng.choice("GC") for _ in range(117 + extra))
    for starts in START_MODES:
        assert find_orfs(sequence, True, min_codons=10, starts=starts) == ()
    assert frames_without_stop(sequence, True) == (1, 2, 3, -1, -2, -3)
    # Cut open, the frame runs off the end and is reported only on request.
    assert find_orfs(sequence, False, min_codons=10) == ()
    (open_orf,) = find_orfs(sequence, False, min_codons=10, include_open_ends=True)
    length = 3 * (len(sequence) // 3)
    assert open_orf.location.to_insdc() == f"1..>{length}"
    assert not open_orf.has_stop


def test_frames_without_stop_per_frame() -> None:
    sequence = "TAA" + "GCC" * 20  # 63 bases; worked out codon by codon by hand
    assert frames_without_stop(sequence, True) == (2, 3, -1, -3)
    # Linear, the reverse frame -2 loses its only stop, TAG across the origin.
    assert frames_without_stop(sequence, False) == (2, 3, -1, -2, -3)


def test_stop_more_than_one_turn_away() -> None:
    # 34 bases, one stop codon; the frames join around the circle, so stop to stop
    # would be longer than the molecule. The ORF takes the furthest start within a turn.
    sequence = "TAA" + "G" * 31
    (orf,) = find_orfs(sequence, True, min_codons=10, starts="any")
    assert orf.location.to_insdc() == "join(5..34,1..3)"
    assert orf.codons == 10
    assert orf.protein == "G" * 10
    assert frames_without_stop(sequence, True) == (-1, -2, -3)


def test_linear_orf_running_off_the_end() -> None:
    sequence = "CC" + "ATG" + "GCC" * 30
    assert all(o.location.start != 2 for o in find_orfs(sequence, False, min_codons=10))

    orf = _at(find_orfs(sequence, False, min_codons=10, include_open_ends=True), "3..>95")
    assert not orf.has_stop
    assert orf.codons == 31
    assert orf.protein == "M" + "A" * 30
    assert not orf.open_start
    assert orf.location.segments == (Segment(2, 95, Strand.FORWARD, fuzzy_end=True),)

    mirrored = find_orfs(reverse_complement(sequence), False, min_codons=10, include_open_ends=True)
    reverse = _at(mirrored, "complement(<1..93)")
    assert reverse.protein == orf.protein
    assert reverse.location.segments == (Segment(0, 93, Strand.REVERSE, fuzzy_start=True),)


def test_stop_to_stop_with_open_start_on_a_linear_sequence() -> None:
    sequence = "GCC" * 20 + "TAA" + "GG"
    assert all(o.frame != 1 for o in find_orfs(sequence, False, min_codons=10, starts="any"))
    orfs = find_orfs(sequence, False, min_codons=10, starts="any", include_open_ends=True)
    first = _at(orfs, "<1..63")
    assert first.open_start and first.has_stop
    assert first.codons == 20
    both_open = _at(orfs, "<2..>64")
    assert both_open.open_start and not both_open.has_stop


def test_ambiguous_codons() -> None:
    body = "GCC" * 12
    # TAN may be TAA or TAC: no certain stop, the ORF goes on and is flagged.
    orf = _at(find_orfs("ATG" + body + "TAN" + body + "TAA", False, min_codons=10), "1..81")
    assert orf.ambiguous
    assert orf.protein == "M" + "A" * 12 + "X" + "A" * 12
    # TAR (TAA or TAG) and TRA (TAA or TGA) are stops in every reading.
    for stop in ("TAR", "TRA"):
        ended = _at(find_orfs("ATG" + body + stop + body + "TAA", False, min_codons=10), "1..42")
        assert not ended.ambiguous
        assert ended.codons == 13
    # ATN would be a start in every reading of table 11, but starts must be certain.
    assert (
        find_orfs("ATN" + body + "TAA", False, min_codons=10, table=11, starts="alternative") == ()
    )


def test_rna() -> None:
    orf = _at(find_orfs("AUG" + "GCC" * 12 + "UAA", False, min_codons=10), "1..42")
    assert orf.start_codon == "AUG"
    assert orf.protein == "M" + "A" * 12


def test_200_kb_is_fast() -> None:
    rng = random.Random(200)
    sequence = "".join(rng.choice("ACGT") for _ in range(200_000))
    find_orfs("ATG" * 40, True, min_codons=10)  # build the codon tables first
    for options in ({}, {"min_codons": 10, "starts": "any"}):
        began = time.perf_counter()
        find_orfs(sequence, True, **options)
        assert time.perf_counter() - began < 1.6  # 1.53 s once on a busy CI runner


# --- independent brute force ----------------------------------------------------------


def _brute_force(
    sequence: str, circular: bool, table: int, min_codons: int, starts: str, open_ends: bool
) -> set:
    """ORFs found by walking upstream from every stop, one codon at a time."""
    n = len(sequence)
    if starts == "atg":
        start_codons = {"ATG"}
    else:
        start_codons = set(CodonTable.unambiguous_dna_by_id[table].start_codons) | {"ATG"}
    found = set()
    for sign, strand in ((1, sequence), (-1, str(Seq(sequence).reverse_complement()))):

        def codon(i, strand=strand):
            if circular:
                return "".join(strand[(i + k) % n] for k in range(3))
            return strand[i : i + 3]

        stop_at = [
            (circular or i + 3 <= n) and str(bio_translate(codon(i), table=table)) == "*"
            for i in range(n)
        ]

        def is_start(c):
            return starts == "any" or c in start_codons

        def walk(end, has_stop, stop_at=stop_at):
            """Furthest start upstream of the codon ending at ``end``; reached the 5' end?"""
            best, k = None, 1
            while True:
                position = end - 3 * k
                if circular:
                    if 3 * k + (3 if has_stop else 0) > n or stop_at[position % n]:
                        return best, False
                elif position < 0:
                    return best, True
                elif stop_at[position]:
                    return best, False
                if is_start(codon(position % n)):
                    best = k
                k += 1

        def emit(begin, length, has_stop, open_start, strand=strand, sign=sign):
            text = "".join(strand[(begin + i) % n] for i in range(length))
            coding = text[:-3] if has_stop else text
            protein = str(bio_translate(coding, table=table))
            if starts == "alternative":
                protein = "M" + protein[1:]
            positions = tuple(
                (begin + i) % n if sign > 0 else n - 1 - (begin + i) % n for i in range(length)
            )
            found.add((sign, positions, protein, text[:3], has_stop, open_start))

        for q in range(n):
            if not stop_at[q]:
                continue
            best, reached_5prime = walk(q, True)
            open_start = reached_5prime and starts == "any"
            if best is None or best < min_codons or (open_start and not open_ends):
                continue
            emit(q - 3 * best, 3 * best + 3, True, open_start)
        if open_ends and not circular:
            for phase in range(3):
                if n - phase < 3:
                    continue
                end = phase + 3 * ((n - phase) // 3)
                best, reached_5prime = walk(end, False)  # codons end-3, end-6, ...
                if best is not None and best >= min_codons:
                    emit(end - 3 * best, 3 * best, False, reached_5prime and starts == "any")
    return found


def _as_found(orfs: tuple[Orf, ...]) -> set:
    return {
        (int(o.strand), _positions(o), o.protein, o.start_codon, o.has_stop, o.open_start)
        for o in orfs
    }


def _random_sequence(rng: random.Random, length: int) -> str:
    # GC-rich, so that stops are rare and ORFs long; now and then an ambiguous base.
    letters = "A" * 4 + "T" * 4 + "C" * 9 + "G" * 9 + "NRYK"
    return "".join(rng.choice(letters) for _ in range(length))


@pytest.mark.parametrize("seed", range(40))
def test_agrees_with_brute_force(seed: int) -> None:
    rng = random.Random(seed)
    sequence = _random_sequence(rng, rng.randint(30, 260))
    for circular in (True, False):
        for starts in START_MODES:
            for table in (1, 11):
                for open_ends in (False, True):
                    orfs = find_orfs(
                        sequence,
                        circular,
                        table=table,
                        min_codons=MIN_CODONS_FLOOR,
                        starts=starts,
                        include_open_ends=open_ends,
                    )
                    expected = _brute_force(
                        sequence, circular, table, MIN_CODONS_FLOOR, starts, open_ends
                    )
                    assert _as_found(orfs) == expected, (circular, starts, table, open_ends)
                    for orf in orfs:
                        _check_consistent(orf, sequence, circular, starts)
                        assert orf.ambiguous == any(c in "XBZJ" for c in orf.protein)
                        Location(orf.location.segments)  # valid segments


def test_brute_force_finds_something() -> None:
    # Guard against a vacuous comparison: the random cases contain ORFs of every kind.
    kinds = set()
    for seed in range(40):
        rng = random.Random(seed)
        sequence = _random_sequence(rng, rng.randint(30, 260))
        for circular in (True, False):
            for orf in find_orfs(
                sequence, circular, min_codons=10, starts="any", include_open_ends=True
            ):
                kinds.add((circular, orf.location.is_compound, orf.has_stop, orf.ambiguous))
    assert any(c and compound and stop for c, compound, stop, _ in kinds)  # across the origin
    assert (False, False, False, False) in kinds  # open end
    assert any(kind[3] for kind in kinds)  # ambiguous


@pytest.mark.parametrize("circular", [False, True])
def test_open_frames_come_with_the_orfs(circular: bool) -> None:
    generator = random.Random(5)
    for length in (300, 301, 302, 600, 1203):
        # Few stops: some frames have none at all.
        sequence = "".join(generator.choice("ACGGCA") for _ in range(length))
        for table in (1, 11):
            orfs, open_frames = find_orfs_and_open_frames(
                sequence, circular, table=table, min_codons=10
            )
            assert orfs == find_orfs(sequence, circular, table=table, min_codons=10)
            expected = frames_without_stop(sequence, True, table=table) if circular else ()
            assert open_frames == expected
