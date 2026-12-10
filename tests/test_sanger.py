"""Sanger reads: reading chromatograms, trimming, and aligning them to a reference.

The reads are simulated by ``tools/make_sample_files.py``, which does not import
``core/``: it writes ABIF files after the published layout and knows which differences
it built in. The alignment is checked against those and against Biopython's
``PairwiseAligner`` run over the whole reference; trimming against Mott's algorithm on
hand-made qualities and against Biopython's ``abi-trim``.
"""

from __future__ import annotations

import random
from pathlib import Path

from Bio import SeqIO
from Bio.Align import PairwiseAligner

from core.align import DifferenceKind, align_read, quality_trim, span_location
from core.align.sanger import GAP_EXTEND, GAP_OPEN, MATCH, MISMATCH
from core.io import FileFormat, detect_format, read_file, read_traces
from core.model import TRACE_BASES, Location, Segment, Trace, reverse_complement


def _template(seed: int, length: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def _write_read(sample_tools, tmp_path: Path, read, seed: int = 1) -> Trace:
    path = tmp_path / f"{read.name}.ab1"
    path.write_bytes(sample_tools.ab1(read, random.Random(seed), lane=1, run_time=(9, 30)))
    result = read_traces(path)
    assert result.warnings == ()
    (trace,) = result.traces
    return trace


def _not_in_a_run(sequence: str, position: int) -> bool:
    return sequence[position - 1] != sequence[position] != sequence[position + 1]


# ---------------------------------------------------------------------- reading


def test_an_ab1_file_gives_bases_qualities_peaks_and_curves(sample_tools, tmp_path) -> None:
    template = _template(1, 3000)
    read = sample_tools.sanger_read(
        template, template[100:120], random.Random(2), name="clone_F", well="A01"
    )
    trace = _write_read(sample_tools, tmp_path, read)
    assert trace.name == "clone_F"
    assert trace.bases == read.calls
    assert list(trace.qualities) == read.qualities
    assert len(trace.peaks) == len(trace.bases)
    assert len(trace.curves) == 4 and trace.scan_count > trace.peaks[-1]
    # The file stores the curves as G, A, T, C (FWO_1); at the peak of a clearly called
    # base, its own curve must be the highest once they are in the order A, C, G, T.
    clear = [i for i, q in enumerate(trace.qualities) if q >= 40 and trace.bases[i] in "ACGT"]
    assert len(clear) > 500
    for index in clear:
        heights = [curve[trace.peaks[index]] for curve in trace.curves]
        assert TRACE_BASES[heights.index(max(heights))] == trace.bases[index]


def test_reverse_complement_of_a_trace_swaps_and_reverses_the_curves() -> None:
    trace = Trace(
        "r",
        "ACGN",
        (10, 20, 30, 40),
        (1, 3, 5, 7),
        (
            (1, 0, 0, 0, 0, 0, 0, 0, 9),
            (0, 0, 0, 2, 0, 0, 0, 0, 0),
            (0, 0, 0, 0, 0, 3, 0, 0, 0),
            (0,) * 9,
        ),
    )
    back = trace.reverse_complement()
    assert back.bases == "NCGT"
    assert back.qualities == (40, 30, 20, 10)
    assert back.peaks == (1, 3, 5, 7)
    # The A curve becomes the T curve, read backwards; C becomes G.
    assert back.curves[3] == trace.curves[0][::-1]
    assert back.curves[2] == trace.curves[1][::-1]
    assert back.reverse_complement() == trace


def test_an_ab1_file_opens_as_a_record_with_a_warning(sample_tools, tmp_path) -> None:
    template = _template(3, 2000)
    read = sample_tools.sanger_read(
        template, template[50:70], random.Random(4), name="r1", well="B02"
    )
    path = tmp_path / "r1.ab1"
    path.write_bytes(sample_tools.ab1(read, random.Random(1), lane=1, run_time=(9, 30)))
    assert detect_format(path) is FileFormat.ABI
    # Content wins over a wrong suffix.
    misnamed = tmp_path / "r1.txt"
    misnamed.write_bytes(path.read_bytes())
    assert detect_format(misnamed) is FileFormat.ABI
    result = read_file(path)
    (record,) = result.records
    assert record.sequence == read.calls
    assert any("chromatogram" in warning for warning in result.warnings)


def test_missing_parts_of_an_ab1_file_are_reported(sample_tools, tmp_path) -> None:
    template = _template(5, 2000)
    read = sample_tools.sanger_read(
        template, template[50:70], random.Random(6), name="r2", well="C03"
    )
    data = sample_tools.ab1(read, random.Random(1), lane=1, run_time=(9, 30))
    # Tag names are four bytes in the directory; renaming hides a tag from readers.
    path = tmp_path / "no_quality.ab1"
    path.write_bytes(data.replace(b"PCON", b"XCON"))
    result = read_traces(path)
    assert result.traces[0].qualities == ()
    assert result.traces[0].has_curves
    assert any("no quality values" in warning for warning in result.warnings)

    path = tmp_path / "no_curves.ab1"
    path.write_bytes(data.replace(b"DATA", b"XATA"))
    result = read_traces(path)
    assert not result.traces[0].has_curves
    assert result.traces[0].bases == read.calls
    assert any("no curves" in warning for warning in result.warnings)


def test_a_text_file_gives_reads_without_quality(tmp_path) -> None:
    path = tmp_path / "two.fasta"
    path.write_text(">a\nACGTACGTAC\n>b\nTTTTGGGG\n", encoding="utf-8")
    result = read_traces(path)
    assert [trace.bases for trace in result.traces] == ["ACGTACGTAC", "TTTTGGGG"]
    assert all(not trace.has_qualities and not trace.has_curves for trace in result.traces)
    assert any("without trimming" in warning for warning in result.warnings)


# ---------------------------------------------------------------------- trimming


def test_mott_trimming_keeps_the_best_scoring_stretch() -> None:
    assert quality_trim([5] * 10 + [40] * 50 + [5] * 10) == (10, 60)
    # A short dip inside good bases does not split the read: the sum stays positive.
    assert quality_trim([40] * 30 + [8] * 3 + [40] * 30) == (0, 63)
    # A long poor stretch does; the larger good part wins.
    assert quality_trim([40] * 20 + [3] * 60 + [40] * 40) == (80, 120)
    assert quality_trim([5] * 30) == (0, 0)
    assert quality_trim([]) == (0, 0)


def test_trimming_agrees_with_biopythons_abi_trim(sample_tools, tmp_path) -> None:
    # Qualities that rise and fall without a dip: Biopython's abi-trim then starts where
    # Mott's stretch starts and, by its way of counting, ends one base before.
    rng = random.Random(7)
    count = 600
    qualities = [min(60, 2 + i // 2, 2 + (count - i) // 3) for i in range(count)]
    calls = "".join(rng.choice("ACGT") for _ in range(count))
    read = sample_tools.Read("ramp", calls, qualities)
    path = tmp_path / "ramp.ab1"
    path.write_bytes(sample_tools.ab1(read, random.Random(1), lane=1, run_time=(9, 30)))
    start, end = quality_trim(read_traces(path).traces[0].qualities)
    biopython = str(SeqIO.read(path, "abi-trim").seq)
    assert biopython == calls[start : end - 1]


# ---------------------------------------------------------------------- aligning


def test_a_matching_forward_read_reports_no_confident_differences(sample_tools, tmp_path) -> None:
    template = _template(11, 4000)
    read = sample_tools.sanger_read(
        template, template[500:520], random.Random(12), name="ok", well="A1"
    )
    alignment = align_read(_write_read(sample_tools, tmp_path, read), template, circular=True)
    assert alignment.is_placed and not alignment.reverse
    # The read starts 30-45 bases past the primer.
    assert 550 <= alignment.reference_start <= 600
    assert alignment.reference_span > 700
    # Errors the simulation made are all in poor bases.
    assert all(d.is_low_quality for d in alignment.problems)


def test_designed_differences_are_found_at_their_positions(sample_tools, tmp_path) -> None:
    template = _template(21, 5000)
    rng = random.Random(22)
    # Positions in the clone's template, all well inside the read's good part and none
    # inside a run of equal bases, so that each has exactly one place.
    substitution = next(p for p in range(1100, 1200) if _not_in_a_run(template, p))
    deletion = next(p for p in range(1300, 1400) if _not_in_a_run(template, p))
    insertion = next(p for p in range(1500, 1600) if _not_in_a_run(template, p))
    other = {"A": "C", "C": "G", "G": "T", "T": "A"}[template[substitution]]
    inserted = "".join(b for b in "ACGT" if b not in template[insertion - 1 : insertion + 1])[:2]
    clone = (
        template[:substitution]
        + other
        + template[substitution + 1 : deletion]
        + template[deletion + 1 : insertion]
        + inserted
        + template[insertion:]
    )
    read = sample_tools.sanger_read(clone, clone[700:720], rng, name="mut", well="A2", length=1100)
    alignment = align_read(_write_read(sample_tools, tmp_path, read), template, circular=True)
    confident = [d for d in alignment.problems if not d.is_low_quality]
    assert [(d.kind, d.reference_start, d.reference_bases, d.read_bases) for d in confident] == [
        (DifferenceKind.SUBSTITUTION, substitution, template[substitution], other),
        (DifferenceKind.DELETION, deletion, template[deletion], ""),
        (DifferenceKind.INSERTION, insertion, "", inserted),
    ]
    insertion_location = alignment.location_of(confident[2])
    assert insertion_location == Location.simple(insertion - 1, insertion + 1)


def test_a_reverse_read_is_turned_onto_the_top_strand(sample_tools, tmp_path) -> None:
    template = _template(31, 4000)
    substitution = next(p for p in range(2000, 2100) if _not_in_a_run(template, p))
    other = {"A": "G", "G": "A", "C": "T", "T": "C"}[template[substitution]]
    clone = template[:substitution] + other + template[substitution + 1 :]
    # A primer on the bottom strand, downstream of the change, reads towards it.
    primer = reverse_complement(clone[2600:2620])
    read = sample_tools.sanger_read(clone, primer, random.Random(32), name="rev", well="A3")
    trace = _write_read(sample_tools, tmp_path, read)
    alignment = align_read(trace, template, circular=True)
    assert alignment.reverse
    assert alignment.oriented.bases == reverse_complement(trace.bases)
    confident = [d for d in alignment.problems if not d.is_low_quality]
    assert [(d.kind, d.reference_start, d.read_bases) for d in confident] == [
        (DifferenceKind.SUBSTITUTION, substitution, other)
    ]
    # The curve of the changed base, on the top strand, peaks at that base.
    column = confident[0].first_column
    index = alignment.read_columns[column]
    oriented = alignment.oriented
    heights = [curve[oriented.peaks[index]] for curve in oriented.curves]
    assert TRACE_BASES[heights.index(max(heights))] == other


def test_a_read_across_the_origin_of_a_circular_reference(sample_tools, tmp_path) -> None:
    template = _template(41, 3000)
    substitution = next(p for p in range(150, 250) if _not_in_a_run(template, p))
    other = {"A": "T", "T": "A", "C": "G", "G": "C"}[template[substitution]]
    clone = template[:substitution] + other + template[substitution + 1 :]
    read = sample_tools.sanger_read(
        clone, clone[2400:2420], random.Random(42), name="ori", well="A4"
    )
    alignment = align_read(_write_read(sample_tools, tmp_path, read), template, circular=True)
    assert 2440 <= alignment.reference_start < 2500
    assert alignment.reference_start + alignment.reference_span > 3000
    assert alignment.covered_location().is_compound
    confident = [d for d in alignment.problems if not d.is_low_quality]
    assert [(d.kind, d.reference_start) for d in confident] == [
        (DifferenceKind.SUBSTITUTION, substitution)
    ]
    # The same read does not fit across the end of a linear molecule.
    linear = align_read(_write_read(sample_tools, tmp_path, read), template, circular=False)
    assert linear.is_placed
    assert linear.reference_start + linear.reference_span <= 3000


def test_a_deletion_in_a_run_of_equal_bases_is_reported_at_its_left_end() -> None:
    flank = _template(51, 300)
    template = flank[:150] + "CAAAAG" + flank[150:]
    clone = flank[:150] + "CAAAG" + flank[150:]
    alignment = align_read(Trace("hp", clone), template, circular=False)
    (difference,) = alignment.problems
    assert difference.kind is DifferenceKind.DELETION
    assert difference.reference_start == 151  # the first A of the run
    assert difference.quality is None


def test_a_double_peak_is_an_ambiguous_base(sample_tools, tmp_path) -> None:
    template = _template(61, 3000)
    position = next(p for p in range(1100, 1200) if _not_in_a_run(template, p))
    second = (
        template[:position]
        + {"A": "G", "G": "A", "C": "T", "T": "C"}[template[position]]
        + template[position + 1 :]
    )
    read = sample_tools.sanger_read(
        template, template[700:720], random.Random(62), name="mix", well="A5", mixed_with=second
    )
    alignment = align_read(_write_read(sample_tools, tmp_path, read), template, circular=True)
    ambiguous = [d for d in alignment.problems if d.kind is DifferenceKind.AMBIGUOUS]
    assert position in [d.reference_start for d in ambiguous]
    (mixed,) = [d for d in ambiguous if d.reference_start == position]
    assert mixed.read_bases in ("R", "Y")


def test_a_failed_read_is_not_placed(sample_tools, tmp_path) -> None:
    template = _template(71, 3000)
    read = sample_tools.sanger_read(
        template,
        template[700:720],
        random.Random(72),
        name="bad",
        well="A6",
        length=160,
        failed=True,
    )
    alignment = align_read(_write_read(sample_tools, tmp_path, read), template, circular=True)
    assert not alignment.is_placed
    assert alignment.problem == "too few bases of good quality"


def test_a_read_from_elsewhere_is_not_placed() -> None:
    alignment = align_read(Trace("x", _template(81, 800)), _template(82, 5000), circular=True)
    assert not alignment.is_placed
    assert alignment.problem


def test_placement_finds_the_best_local_alignment_on_the_whole_reference() -> None:
    # Biopython's aligner with the same scores, run over the whole reference without
    # looking up words first, finds no better alignment than the one placed.
    rng = random.Random(91)
    reference = _template(92, 20_000)
    for _ in range(10):
        start = rng.randrange(0, 19_000)
        bases = list(reference[start : start + 800])
        for _ in range(8):
            position = rng.randrange(len(bases))
            action = rng.choice("sdi")
            if action == "s":
                bases[position] = rng.choice("ACGT")
            elif action == "d":
                del bases[position]
            else:
                bases.insert(position, rng.choice("ACGT"))
        read = "".join(bases)
        if rng.random() < 0.5:
            read = reverse_complement(read)
        alignment = align_read(Trace("r", read), reference, circular=False)
        oriented = alignment.oriented.bases
        aligner = PairwiseAligner(
            mode="local",
            match_score=MATCH,
            mismatch_score=MISMATCH,
            open_gap_score=GAP_OPEN,
            extend_gap_score=GAP_EXTEND,
        )
        assert _score(alignment, reference, oriented) == aligner.score(reference, oriented)


def _score(alignment, reference: str, read: str) -> float:
    score = 0.0
    previous_gap = None
    for position, index in zip(alignment.reference_columns, alignment.read_columns, strict=True):
        gap = "read" if index < 0 else "reference" if position < 0 else None
        if gap is None:
            score += MATCH if reference[position] == read[index] else MISMATCH
        else:
            score += GAP_EXTEND if gap == previous_gap else GAP_OPEN
        previous_gap = gap
    return score


def test_span_location_runs_across_the_origin() -> None:
    assert span_location(95, 10, 100, True) == Location((Segment(95, 100), Segment(0, 5)))
    assert span_location(105, 3, 100, True) == Location.simple(5, 8)
    assert span_location(10, 0, 100, False) == Location.simple(10, 10)
