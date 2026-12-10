"""ABIF files as other instruments and editors leave them: parts missing, edited by hand.

The files are built here, after the published ABIF layout, with no help from ``core/``;
every case must give a warning and a read with less in it, never a crash.
"""

from __future__ import annotations

import math
import random
import struct
from pathlib import Path

import pytest

from core.io import SequenceFileError, read_file, read_traces

_RNG = random.Random(7)
BASES = "".join(_RNG.choice("ACGT") for _ in range(80))
QUALITIES = [_RNG.randint(25, 60) for _ in BASES]
SPACING = 12


def _peaks(count: int) -> list[int]:
    return [20 + SPACING * index for index in range(count)]


def _curves(bases: str, order: str = "GATC") -> dict[str, list[int]]:
    """Four curves, one Gaussian peak per base under its own channel."""
    size = 20 + SPACING * len(bases) + 20
    channels = {base: [0] * size for base in "ACGT"}
    for position, base in zip(_peaks(len(bases)), bases, strict=True):
        for scan in range(position - 6, position + 7):
            channels[base][scan] += int(1500 * math.exp(-((scan - position) ** 2) / 8))
    return {base: channels[base] for base in order}


Tag = tuple[str, int, int, bytes]


def tag_text(name: str, number: int, text: str) -> Tag:
    return (name, number, 2, text.encode("latin-1"))


def tag_bytes(name: str, number: int, values: list[int]) -> Tag:
    return (name, number, 2, bytes(values))


def tag_shorts(name: str, number: int, values: list[int]) -> Tag:
    return (name, number, 4, struct.pack(f">{len(values)}h", *values))


def standard_tags(
    bases: str = BASES, *, order: str = "GATC", copies: tuple[int, ...] = (1, 2)
) -> list[Tag]:
    tags: list[Tag] = []
    for copy in copies:
        tags += [
            tag_text("PBAS", copy, bases),
            tag_shorts("PLOC", copy, _peaks(len(bases))),
            tag_bytes("PCON", copy, QUALITIES[: len(bases)]),
        ]
    curves = _curves(bases, order)
    for number, base in enumerate(order, start=9):
        tags.append(tag_shorts("DATA", number, curves[base]))
    tags.append(tag_text("FWO_", 1, order))
    tags.append(("SMPL", 1, 18, bytes([4]) + b"test"))
    return tags


def build(tags: list[Tag]) -> bytes:
    """An ABIF file: header, data, directory."""
    blob = bytearray()
    directory = bytearray()
    for name, number, kind, data in tags:
        width = {2: 1, 4: 2, 18: 1}[kind]
        if len(data) <= 4:
            field = data.ljust(4, b"\0")
        else:
            field = struct.pack(">i", 128 + len(blob))
            blob += data
        directory += struct.pack(
            ">4sIhhiii4si".replace("4si", "i"),
            name.encode("ascii"),
            number,
            kind,
            width,
            len(data) // width,
            len(data),
            int.from_bytes(field, "big", signed=True),
            0,
        )
    header = b"ABIF" + struct.pack(
        ">h4sIhhiiii", 101, b"tdir", 1, 1023, 28, len(tags), len(directory), 128 + len(blob), 0
    )
    return header.ljust(128, b"\0") + bytes(blob) + bytes(directory)


def read(tmp_path: Path, tags: list[Tag], name: str = "r.ab1"):
    path = tmp_path / name
    path.write_bytes(build(tags))
    return read_traces(path)


def without(tags: list[Tag], *names: str) -> list[Tag]:
    return [tag for tag in tags if f"{tag[0]}{tag[1]}" not in names]


def replaced(tags: list[Tag], new: Tag) -> list[Tag]:
    return [new if tag[:2] == new[:2] else tag for tag in tags]


def warned(result, text: str) -> bool:
    return any(text in warning for warning in result.warnings)


# ------------------------------------------------------------------- the baseline


def test_the_built_file_reads_clean(tmp_path) -> None:
    result = read(tmp_path, standard_tags())
    assert result.warnings == ()
    (trace,) = result.traces
    assert trace.bases == BASES and list(trace.qualities) == QUALITIES
    assert trace.name == "test" and trace.has_curves


# ------------------------------------------------------------------ base calls


def test_only_the_edited_calls_PBAS1(tmp_path) -> None:
    tags = without(standard_tags(), "PBAS2", "PLOC2", "PCON2")
    result = read(tmp_path, tags)
    (trace,) = result.traces
    assert trace.bases == BASES and trace.has_curves and trace.has_qualities
    assert result.warnings == ()
    # Opened as a record, too (Biopython's own parser fails without PBAS2).
    path = tmp_path / "r.ab1"
    assert read_file(path).records[0].sequence == BASES


def test_only_the_basecallers_calls_PBAS2(tmp_path) -> None:
    result = read(tmp_path, standard_tags(copies=(2,)))
    assert result.warnings == ()
    assert result.traces[0].bases == BASES and result.traces[0].has_curves


def test_hand_edited_bases_are_shown_and_reported(tmp_path) -> None:
    edited = BASES[:10] + ("A" if BASES[10] != "A" else "C") + BASES[11:]
    tags = replaced(standard_tags(), tag_text("PBAS", 1, edited))
    result = read(tmp_path, tags)
    assert result.traces[0].bases == edited
    assert result.traces[0].has_curves and result.traces[0].has_qualities
    assert warned(result, "edited after the basecaller")


def test_a_deleted_base_without_new_peaks_and_qualities_drops_both(tmp_path) -> None:
    edited = BASES[:30] + BASES[31:]
    tags = replaced(standard_tags(), tag_text("PBAS", 1, edited))
    result = read(tmp_path, tags)
    (trace,) = result.traces
    assert trace.bases == edited
    assert not trace.has_curves and not trace.has_qualities
    assert warned(result, "80 quality values for 79 bases")
    assert warned(result, "peak positions for 79 bases")
    assert warned(result, "not trimmed")


def test_an_empty_edited_copy_falls_back_to_the_basecaller(tmp_path) -> None:
    tags = replaced(standard_tags(), tag_text("PBAS", 1, ""))
    result = read(tmp_path, tags)
    assert result.traces[0].bases == BASES
    assert warned(result, "edited base calls are empty")


def test_padding_and_odd_characters_in_the_calls(tmp_path) -> None:
    padded = BASES.lower() + "\0\0 "
    tags = replaced(standard_tags(), tag_text("PBAS", 1, padded))
    tags = replaced(tags, tag_text("PBAS", 2, padded))
    result = read(tmp_path, tags)
    assert result.traces[0].bases == BASES and result.traces[0].has_curves
    odd = BASES[:5] + "#" + BASES[6:]
    result = read(tmp_path, replaced(standard_tags(), tag_text("PBAS", 1, odd)), "odd.ab1")
    assert result.traces[0].bases == BASES[:5] + "N" + BASES[6:]
    assert warned(result, "no nucleotide codes")


def test_no_base_calls_is_an_error_with_a_reason(tmp_path) -> None:
    tags = without(standard_tags(), "PBAS1", "PBAS2")
    with pytest.raises(SequenceFileError, match="no base calls"):
        read(tmp_path, tags)
    raw = [t for t in tags if t[0] == "DATA"]
    raw = [("DATA", number - 8, kind, data) for _, number, kind, data in raw]
    with pytest.raises(SequenceFileError, match="not been base called"):
        read(tmp_path, raw, "raw.ab1")


# ------------------------------------------------------------------- qualities


def test_no_qualities_at_all(tmp_path) -> None:
    result = read(tmp_path, without(standard_tags(), "PCON1", "PCON2"))
    assert not result.traces[0].has_qualities and result.traces[0].has_curves
    assert warned(result, "no quality values")


def test_qualities_of_the_basecaller_stand_in_for_missing_edited_ones(tmp_path) -> None:
    result = read(tmp_path, without(standard_tags(), "PCON1"))
    assert list(result.traces[0].qualities) == QUALITIES
    assert result.warnings == ()


def test_the_basecallers_qualities_are_not_used_for_other_bases(tmp_path) -> None:
    edited = BASES[:10] + ("A" if BASES[10] != "A" else "C") + BASES[11:]
    tags = without(replaced(standard_tags(), tag_text("PBAS", 1, edited)), "PCON1")
    result = read(tmp_path, tags)
    # Same length, other bases: index i is the same base position, so this is allowed;
    # a different length is not.
    shorter = replaced(tags, tag_text("PBAS", 1, BASES[:-1]))
    result_short = read(tmp_path, shorter, "short.ab1")
    assert not result_short.traces[0].has_qualities
    assert result.traces[0].bases == edited


def test_quality_values_above_127(tmp_path) -> None:
    high = [200 + index % 50 for index in range(len(BASES))]
    tags = replaced(standard_tags(), tag_bytes("PCON", 1, high))
    result = read(tmp_path, tags)
    assert list(result.traces[0].qualities) == high


# ----------------------------------------------------------------- peak positions


def test_peak_positions_of_the_basecaller_stand_in(tmp_path) -> None:
    result = read(tmp_path, without(standard_tags(), "PLOC1"))
    assert result.traces[0].has_curves and result.warnings == ()


def test_no_peak_positions_gives_no_curves(tmp_path) -> None:
    result = read(tmp_path, without(standard_tags(), "PLOC1", "PLOC2"))
    (trace,) = result.traces
    assert not trace.has_curves and trace.has_qualities and trace.bases == BASES
    assert warned(result, "no peak positions")


def test_peak_positions_of_the_wrong_number(tmp_path) -> None:
    tags = replaced(standard_tags(), tag_shorts("PLOC", 1, _peaks(len(BASES) - 3)))
    # The basecaller's positions fit the same bases and stand in, with a warning.
    result = read(tmp_path, tags)
    assert result.traces[0].has_curves and warned(result, "77 peak positions for 80 bases")
    tags = replaced(without(tags, "PLOC2"), tag_shorts("PLOC", 1, _peaks(len(BASES) - 3)))
    result = read(tmp_path, tags, "both.ab1")
    assert not result.traces[0].has_curves
    assert warned(result, "77 peak positions for 80 bases")


def test_peak_positions_outside_the_curves(tmp_path) -> None:
    peaks = _peaks(len(BASES))
    peaks[-1] = 30_000
    tags = replaced(
        replaced(standard_tags(), tag_shorts("PLOC", 1, peaks)), tag_shorts("PLOC", 2, peaks)
    )
    result = read(tmp_path, tags)
    assert not result.traces[0].has_curves and warned(result, "outside the curves")


def test_peak_positions_out_of_order(tmp_path) -> None:
    peaks = _peaks(len(BASES))
    peaks[10], peaks[11] = peaks[11], peaks[10]
    tags = replaced(
        replaced(standard_tags(), tag_shorts("PLOC", 1, peaks)), tag_shorts("PLOC", 2, peaks)
    )
    result = read(tmp_path, tags)
    assert not result.traces[0].has_curves and warned(result, "not in order")


# ----------------------------------------------------------------- curve order


@pytest.mark.parametrize("order", ["GATC", "ACGT", "TGCA"])
def test_the_stated_order_of_the_curves_is_used(tmp_path, order) -> None:
    result = read(tmp_path, standard_tags(order=order))
    (trace,) = result.traces
    assert result.warnings == ()
    for index in range(len(BASES)):
        heights = [curve[trace.peaks[index]] for curve in trace.curves]
        assert "ACGT"[heights.index(max(heights))] == BASES[index]


@pytest.mark.parametrize("stated", [None, "", "GGTC", "GAT", "xxxx"])
def test_a_missing_or_broken_order_is_read_from_the_peaks(tmp_path, stated) -> None:
    tags = standard_tags(order="TGCA")
    tags = without(tags, "FWO_1") if stated is None else replaced(tags, tag_text("FWO_", 1, stated))
    result = read(tmp_path, tags)
    (trace,) = result.traces
    assert warned(result, "order of the curves is not given; it is TGCA")
    for index in range(len(BASES)):
        heights = [curve[trace.peaks[index]] for curve in trace.curves]
        assert "ACGT"[heights.index(max(heights))] == BASES[index]


def test_an_order_that_the_peaks_do_not_show_gives_no_curves(tmp_path) -> None:
    short = BASES[:12]
    tags = without(standard_tags(short), "FWO_1")
    result = read(tmp_path, tags)
    assert not result.traces[0].has_curves
    assert warned(result, "cannot be read from the peaks")
    # Curves flat everywhere: nothing to read the order from.
    flat = [("DATA", n, 4, struct.pack(">200h", *([5] * 200))) for n in range(9, 13)]
    tags = without(standard_tags(), "FWO_1", "DATA9", "DATA10", "DATA11", "DATA12") + flat
    result = read(tmp_path, tags, "flat.ab1")
    assert not result.traces[0].has_curves


# ------------------------------------------------------------------ curves


def test_raw_data_only_gives_no_curves(tmp_path) -> None:
    tags = [t for t in standard_tags() if t[0] != "DATA"]
    raw = _curves(BASES)
    tags += [
        ("DATA", n, 4, struct.pack(f">{len(c)}h", *c))
        for n, c in zip(range(1, 5), raw.values(), strict=True)
    ]
    result = read(tmp_path, tags)
    (trace,) = result.traces
    assert not trace.has_curves and trace.bases == BASES and trace.has_qualities
    assert warned(result, "raw data only")


def test_no_signal_data_at_all(tmp_path) -> None:
    result = read(tmp_path, [t for t in standard_tags() if t[0] != "DATA"])
    assert not result.traces[0].has_curves and warned(result, "no curves")


def test_some_of_the_four_curves_missing(tmp_path) -> None:
    result = read(tmp_path, without(standard_tags(), "DATA11"))
    assert not result.traces[0].has_curves and warned(result, "only 3 of the four")


def test_curves_of_different_lengths(tmp_path) -> None:
    tags = replaced(standard_tags(), tag_shorts("DATA", 9, [1] * 50))
    result = read(tmp_path, tags)
    assert not result.traces[0].has_curves and warned(result, "differ in length")


# --------------------------------------------------------- damaged files


def test_a_tag_whose_data_lie_outside_the_file_is_left_out(tmp_path) -> None:
    data = bytearray(build(standard_tags()))
    # Point the data offset of the first PLOC entry far beyond the end of the file.
    directory = struct.unpack_from(">i", data, 6 + 20)[0]
    count = struct.unpack_from(">i", data, 6 + 12)[0]
    for index in range(count):
        entry = directory + 28 * index
        if bytes(data[entry : entry + 4]) == b"PLOC" and data[entry + 7] == 1:
            struct.pack_into(">i", data, entry + 20, 10_000_000)
    path = tmp_path / "damaged.ab1"
    path.write_bytes(bytes(data))
    result = read_traces(path)
    assert warned(result, "the tag PLOC1 could not be read")
    # PLOC2 stands in: same bases.
    assert result.traces[0].has_curves


def test_a_truncated_directory_is_reported(tmp_path) -> None:
    data = build(standard_tags())
    path = tmp_path / "cut.ab1"
    path.write_bytes(data[: len(data) - 28 * 5 - 10])
    result = read_traces(path)
    assert warned(result, "directory is cut off")
    assert result.traces[0].bases == BASES


@pytest.mark.parametrize(
    "data", [b"", b"ABIF", b"ABIF" + b"\0" * 20, b"ABIF" + b"\xff" * 200, b"NOTABIF" * 30]
)
def test_files_that_are_no_abif_are_errors_not_crashes(tmp_path, data) -> None:
    path = tmp_path / "bad.ab1"
    path.write_bytes(data)
    with pytest.raises(SequenceFileError):
        read_traces(path)


def test_a_curve_with_too_few_votes_gives_no_curves(tmp_path) -> None:
    # Plenty of clearly called bases in all, but only two Ts: the T curve would be placed
    # on two bases. Two noisy curves could be swapped that way, so nothing is guessed.
    few_t = "ACG" * 10 + "TT"
    result = read(tmp_path, without(standard_tags(few_t), "FWO_1"))
    assert not result.traces[0].has_curves
    assert warned(result, "cannot be read from the peaks")
    # With five Ts the order is read.
    enough = "ACG" * 10 + "TTTTT"
    result = read(tmp_path, without(standard_tags(enough, order="TGCA"), "FWO_1"), "ok.ab1")
    assert result.traces[0].has_curves
    assert warned(result, "it is TGCA")


def test_opening_a_chromatogram_as_a_sequence_names_what_happened_to_the_bases(tmp_path) -> None:
    edited = "X" + BASES[1:]
    tags = replaced(standard_tags(), tag_text("PBAS", 1, edited))
    path = tmp_path / "edited.ab1"
    path.write_bytes(build(tags))
    result = read_file(path)
    assert result.records[0].sequence == "N" + BASES[1:]
    assert any("no nucleotide codes" in w for w in result.warnings)
    assert any("edited after the basecaller" in w for w in result.warnings)
    # What concerns curves and qualities is not about the record and is left out.
    assert not any("trimmed" in w or "curves" in w for w in result.warnings)


def test_a_chromatogram_opened_as_a_sequence_is_named_after_its_file(tmp_path) -> None:
    # The read keeps its sample name (SMPL1, here "test") in the sequencing window; the
    # record, like the tab that shows it, is named after the file.
    path = tmp_path / "clone7_M13F.ab1"
    path.write_bytes(build(standard_tags()))
    assert read_traces(path).traces[0].name == "test"
    assert read_file(path).records[0].name == "clone7_M13F"
