"""The GC content along a sequence, against values worked out by hand and a second path.

Every expected value comes from one of these:

- windows counted by hand on a short sequence written into the test;
- ``core.analysis.composition.gc_content`` and ``base_counts`` over the same slice of
  bases, which count with ``str.count`` instead of the prefix sums of ``gc_profile``;
- the same record rotated, so that a window which crosses the origin sits in the middle
  of a sequence where nothing has to wrap.
"""

from __future__ import annotations

import pytest

from core.analysis.composition import base_counts, gc_content
from core.analysis.gc import GcProfile, default_step, default_window, gc_profile
from core.io.reader import read_file

# AAAACCCCGGGGTTTT: four blocks of four, so every window is countable by eye.
BLOCKS = "AAAACCCCGGGGTTTT"


def _record(reference_dir, name: str):
    (record,) = read_file(reference_dir / name).records
    return record


def _window_bases(sequence: str, profile: GcProfile, index: int) -> str:
    """The bases of one window, read from the sequence itself, across the origin if need be."""
    start = profile.start(index)
    bases = sequence[start : start + profile.window]
    if len(bases) < profile.window:
        bases += sequence[: profile.window - len(bases)]
    return bases


def _rotated(sequence: str, by: int) -> str:
    return sequence[by:] + sequence[:by]


# --- windows counted by hand -----------------------------------------------------------


def test_linear_windows_counted_by_hand() -> None:
    profile = gc_profile(BLOCKS, circular=False, window=4, step=4)
    # AAAA CCCC GGGG TTTT
    assert profile.fractions == (0.0, 1.0, 1.0, 0.0)
    assert [profile.start(i) for i in range(4)] == [0, 4, 8, 12]
    assert [profile.center(i) for i in range(4)] == [2, 6, 10, 14]


def test_overlapping_windows_counted_by_hand() -> None:
    profile = gc_profile(BLOCKS, circular=False, window=8, step=4)
    # AAAACCCC, CCCCGGGG, GGGGTTTT
    assert profile.fractions == (0.5, 1.0, 0.5)
    assert [profile.start(i) for i in range(3)] == [0, 4, 8]


def test_circular_windows_counted_by_hand() -> None:
    profile = gc_profile(BLOCKS, circular=True, window=4, step=4)
    # Centred on 0, 4, 8, 12, so the windows are TTAA, AACC, CCGG, GGTT.
    assert profile.fractions == (0.0, 0.5, 1.0, 0.5)
    assert [profile.center(i) for i in range(4)] == [0, 4, 8, 12]
    assert [profile.start(i) for i in range(4)] == [14, 2, 6, 10]
    assert _window_bases(BLOCKS, profile, 0) == "TTAA"


def test_circular_profile_is_the_rotated_profile_rotated() -> None:
    """A window across the origin is the same window as in the rotated sequence, where it
    lies in the middle and nothing wraps."""
    profile = gc_profile(BLOCKS, circular=True, window=4, step=4)
    rotated = gc_profile(_rotated(BLOCKS, 8), circular=True, window=4, step=4)
    assert rotated.fractions == profile.fractions[2:] + profile.fractions[:2]
    # The window that crossed the origin now sits in the middle, read straight out.
    assert _window_bases(_rotated(BLOCKS, 8), rotated, 2) == "TTAA"


# --- the ends of a linear molecule -------------------------------------------------------


def test_partial_windows_at_the_ends_are_left_out() -> None:
    profile = gc_profile(BLOCKS, circular=False, window=6, step=5)
    # Starts 0, 5, 10; a window at 15 would hold one base and is left out.
    assert [profile.start(i) for i in range(len(profile.fractions))] == [0, 5, 10]
    assert all(len(_window_bases(BLOCKS, profile, i)) == 6 for i in range(3))


def test_every_point_covers_a_whole_window(reference_dir) -> None:
    record = _record(reference_dir, "pUC19_L09137.2.gb")
    for circular in (False, True):
        profile = gc_profile(record.sequence, circular=circular, window=120, step=37)
        bases = [_window_bases(record.sequence, profile, i) for i in range(len(profile.fractions))]
        assert bases and all(len(window) == profile.window for window in bases)


def test_a_linear_molecule_shorter_than_the_window_has_no_profile() -> None:
    with pytest.raises(ValueError, match="window"):
        gc_profile("ACGT", circular=False, window=8, step=1)


# --- against a second path ----------------------------------------------------------------


@pytest.mark.parametrize("file_name", ["pUC19_L09137.2.gb", "pBR322_J01749.1.gb"])
@pytest.mark.parametrize(("window", "step"), [(50, 10), (120, 37), (1000, 500)])
def test_every_window_agrees_with_gc_content_of_its_bases(
    reference_dir, file_name, window, step
) -> None:
    record = _record(reference_dir, file_name)
    profile = gc_profile(record.sequence, circular=record.is_circular, window=window, step=step)
    assert profile.fractions
    for index, fraction in enumerate(profile.fractions):
        bases = _window_bases(record.sequence, profile, index)
        assert fraction == pytest.approx(gc_content(bases).fraction)


def test_one_window_agrees_with_base_counts(reference_dir) -> None:
    """The same number once more, counted from the base counts of that stretch."""
    record = _record(reference_dir, "pUC19_L09137.2.gb")
    profile = gc_profile(record.sequence, circular=True, window=100, step=100)
    bases = _window_bases(record.sequence, profile, 7)
    counts = base_counts(bases)
    expected = (counts["G"] + counts["C"]) / 100
    assert profile.fractions[7] == pytest.approx(expected)


def test_the_overall_fraction_is_the_gc_content_of_the_whole_record(reference_dir) -> None:
    record = _record(reference_dir, "pBR322_J01749.1.gb")
    profile = gc_profile(record.sequence, circular=True, window=500, step=100)
    assert profile.overall == pytest.approx(gc_content(record.sequence).fraction)
    assert profile.ignored == 0


def test_profile_of_the_reference_construct(reference_sequence) -> None:
    profile = gc_profile(reference_sequence, circular=False, window=30, step=30)
    for index, fraction in enumerate(profile.fractions):
        bases = reference_sequence[index * 30 : index * 30 + 30]
        assert fraction == pytest.approx(gc_content(bases).fraction)


# --- codes that cannot be counted -----------------------------------------------------------


def test_a_window_of_only_n_has_no_value() -> None:
    sequence = "GGGGGGGGGG" + "N" * 10 + "AAAAAAAAAA"
    profile = gc_profile(sequence, circular=False, window=10, step=10)
    assert profile.fractions == (1.0, None, 0.0)
    assert profile.ignored == 10


def test_ambiguous_codes_leave_the_denominator() -> None:
    # GGNNA: two countable bases, one of them G.
    profile = gc_profile("GGNNA", circular=False, window=5, step=5)
    assert profile.fractions == (pytest.approx(2 / 3),)
    assert gc_content("GGNNA").counted == 3


def test_s_and_w_count_like_the_rest_of_the_program() -> None:
    profile = gc_profile("SSWW", circular=False, window=4, step=4)
    assert profile.fractions == (0.5,)


# --- the defaults ------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("length", "window"),
    [
        (300, 50),  # a short insert: the smallest window that still means something
        (2686, 50),  # pUC19
        (5000, 50),
        (5001, 100),
        (10_000, 100),
        (20_000, 200),
        (50_000, 500),
        (200_000, 1000),  # a BAC: the largest window the default goes to
        (10, 10),  # never longer than the molecule
    ],
)
def test_default_window(length, window) -> None:
    assert default_window(length) == window


def test_default_step_is_a_fifth_of_the_window() -> None:
    assert default_step(50) == 10
    assert default_step(1000) == 200
    assert default_step(4) == 1  # never zero


@pytest.mark.parametrize("length", [300, 2686, 10_000, 200_000])
def test_the_defaults_give_a_readable_number_of_points(length) -> None:
    sequence = "ACGT" * (length // 4 + 1)
    window = default_window(length)
    profile = gc_profile(sequence[:length], circular=True, window=window, step=default_step(window))
    # Enough points for a curve, few enough to draw: a 300 bp insert holds no more.
    assert 20 <= len(profile.fractions) <= 1500


# --- what callers may not ask for ------------------------------------------------------------


@pytest.mark.parametrize(("window", "step"), [(0, 1), (-1, 1), (10, 0), (10, -2), (10, 11)])
def test_impossible_windows_are_refused(window, step) -> None:
    with pytest.raises(ValueError):
        gc_profile(BLOCKS, circular=True, window=window, step=step)


def test_a_window_longer_than_a_circle_is_refused() -> None:
    with pytest.raises(ValueError, match="window"):
        gc_profile(BLOCKS, circular=True, window=17, step=1)
