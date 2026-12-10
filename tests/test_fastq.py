"""FASTQ reads: bases with qualities, no curves; and what is refused.

The files are written here by hand, character by character, so the expected qualities are
known without ``core/``.
"""

from __future__ import annotations

import random
from pathlib import Path

import pytest

from core.align import align_read
from core.io import SequenceFileError, read_traces


def _write(tmp_path: Path, text: str, name: str = "reads.fastq") -> Path:
    path = tmp_path / name
    path.write_bytes(text.encode("utf-8"))
    return path


def _phred33(values: list[int]) -> str:
    return "".join(chr(33 + value) for value in values)


def test_a_fastq_file_gives_reads_with_qualities_and_no_curves(tmp_path) -> None:
    text = f"@r1 run=3 ch=7\nACGTN\n+\n{_phred33([0, 10, 20, 40, 2])}\n@r2\nttga\n+r2\nIIII\n"
    path = _write(tmp_path, text)
    result = read_traces(path)
    first, second = result.traces
    assert (first.name, first.bases, first.qualities) == ("r1", "ACGTN", (0, 10, 20, 40, 2))
    assert (second.name, second.bases, second.qualities) == ("r2", "TTGA", (40,) * 4)
    assert first.has_qualities and not first.has_curves and first.peaks == ()
    assert first.source == str(path.absolute())
    assert any("no chromatogram" in warning for warning in result.warnings)


def test_fq_suffix_and_windows_line_endings_and_a_bom(tmp_path) -> None:
    text = "﻿@a\r\nACGT\r\n+\r\n!!II\r\n\r\n"
    result = read_traces(_write(tmp_path, text, "x.fq"))
    assert result.traces[0].qualities == (0, 0, 40, 40)
    assert result.traces[0].bases == "ACGT"


def test_the_content_decides_not_the_suffix(tmp_path) -> None:
    result = read_traces(_write(tmp_path, "@a\nACGT\n+\n!!II\n", "reads.txt"))
    assert result.traces[0].qualities == (0, 0, 40, 40)


def test_the_full_range_of_phred_33(tmp_path) -> None:
    quality = _phred33(list(range(0, 94)))
    result = read_traces(_write(tmp_path, f"@a\n{'A' * 94}\n+\n{quality}\n"))
    assert result.traces[0].qualities == tuple(range(94))


def test_other_characters_in_the_bases_are_read_as_n_with_a_warning(tmp_path) -> None:
    result = read_traces(_write(tmp_path, "@a\nAC.-U\n+\n#IIII\n"))
    assert result.traces[0].bases == "ACNNT"
    assert any("2 base calls are no nucleotide codes" in warning for warning in result.warnings)


# ------------------------------------------------------------- the encodings


def test_phred_64_is_refused_with_the_reason(tmp_path) -> None:
    # Illumina 1.5: Q10..Q40 are "J".."h" (74..104). Phred+33 could read the same text.
    text = "@a\nACGTACGT\n+\nhhhhJJJJ\n"
    with pytest.raises(SequenceFileError, match=r"cannot be told.*Phred\+64.*not read"):
        read_traces(_write(tmp_path, text))


def test_solexa_is_refused(tmp_path) -> None:
    with pytest.raises(SequenceFileError, match="cannot be told"):
        read_traces(_write(tmp_path, "@a\nACGT\n+\n;<hh\n"))


def test_a_file_with_only_good_phred_33_qualities_is_refused_too(tmp_path) -> None:
    # "?" to "I" (Q30 to Q40) is also plausible Phred+64: there is no way to know.
    with pytest.raises(SequenceFileError, match="cannot be told"):
        read_traces(_write(tmp_path, "@a\nACGT\n+\n?@IA\n"))


def test_one_low_quality_proves_phred_33_for_the_whole_file(tmp_path) -> None:
    # The first read alone would be ambiguous; the second one has a "#".
    text = "@a\nACGT\n+\nIIII\n@b\nACGT\n+\nII#I\n"
    result = read_traces(_write(tmp_path, text))
    assert result.traces[0].qualities == (40, 40, 40, 40)
    assert result.traces[1].qualities == (40, 40, 2, 40)


def test_a_character_above_h_proves_phred_33(tmp_path) -> None:
    result = read_traces(_write(tmp_path, "@a\nACGT\n+\nhhhm\n"))
    assert result.traces[0].qualities == (71, 71, 71, 76)


# ------------------------------------------------------------- damaged files


def test_a_record_with_missing_qualities_stops_the_reading(tmp_path) -> None:
    text = "@a\nACGT\n+\n#III\n@b\nACGT\n+\nII\n@c\nACGT\n+\nIIII\n"
    result = read_traces(_write(tmp_path, text))
    assert [trace.name for trace in result.traces] == ["a"]
    assert any(
        "record 2 has 4 bases but 2 quality values" in warning and "1 reads kept" in warning
        for warning in result.warnings
    )


def test_a_file_cut_off_inside_a_record(tmp_path) -> None:
    result = read_traces(_write(tmp_path, "@a\nACGT\n+\n#III\n@b\nAC\n"))
    assert [trace.name for trace in result.traces] == ["a"]
    assert any("record 2 is cut off" in warning for warning in result.warnings)


def test_a_record_over_several_lines_is_reported(tmp_path) -> None:
    result = read_traces(_write(tmp_path, "@a\nACGT\n+\n#III\n@b\nAC\nGT\n+\nII\nII\n"))
    assert [trace.name for trace in result.traces] == ["a"]
    assert any("several lines" in warning for warning in result.warnings)


def test_characters_that_are_no_quality(tmp_path) -> None:
    for bad in ("II I", "IIéI"):
        result = read_traces(_write(tmp_path, f"@ok\nAC\n+\n!I\n@a\nACGT\n+\n{bad}\n"))
        assert [trace.name for trace in result.traces] == ["ok"]
        assert any("no quality values" in warning for warning in result.warnings)


def test_nothing_usable_is_an_error(tmp_path) -> None:
    for text in ("", "\n\n", "@a\nACGT\n+\nII\n", "not fastq at all\n"):
        with pytest.raises(SequenceFileError):
            read_traces(_write(tmp_path, text, "bad.fastq"))


def test_empty_reads_are_left_out(tmp_path) -> None:
    result = read_traces(_write(tmp_path, "@e\n\n+\n\n@a\nACGT\n+\nII#I\n"))
    assert [trace.name for trace in result.traces] == ["a"]
    assert any("1 reads without bases" in warning for warning in result.warnings)


def test_a_missing_name_gets_a_number(tmp_path) -> None:
    result = read_traces(_write(tmp_path, "@\nACGT\n+\nII#I\n"))
    assert result.traces[0].name == "read1"


# ---------------------------------------------------- what the qualities are used for


def test_a_fastq_read_is_trimmed_and_aligned_with_its_qualities(sample_tools, tmp_path) -> None:
    rng = random.Random(3)
    reference = "".join(rng.choice("ACGT") for _ in range(600))
    # 30 bad bases, 150 good ones from the reference, 30 bad ones.
    junk = "".join(rng.choice("ACGT") for _ in range(30))
    bases = junk + reference[200:350] + junk[::-1]
    qualities = [4] * 30 + [38] * 150 + [4] * 30
    path = _write(tmp_path, f"@clone\n{bases}\n+\n{_phred33(qualities)}\n")
    (trace,) = read_traces(path).traces
    alignment = align_read(trace, reference, circular=False)
    assert alignment.differences == ()
    first, last = alignment.trimmed
    assert 140 <= last - first <= 160


def test_the_sample_tool_writes_files_that_read_back(sample_tools, tmp_path) -> None:
    template = "".join(random.Random(5).choice("ACGT") for _ in range(2000))
    read = sample_tools.sanger_read(
        template, template[100:120], random.Random(2), name="x_F", well="A01"
    )
    path = _write(tmp_path, sample_tools.fastq([read]))
    (trace,) = read_traces(path).traces
    assert trace.name == "x_F"
    assert trace.bases == read.calls and list(trace.qualities) == read.qualities
