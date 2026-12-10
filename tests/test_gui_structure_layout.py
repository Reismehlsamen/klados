"""The loop drawing of a secondary structure, computed without Qt."""

from __future__ import annotations

import math
import random

import pytest

from core.analysis.structure import fold
from gui.structure_layout import StructureLayout, layout_structure, transformed

# These tests fold through ViennaRNA, which Klados does not bring (test_structure_optional.py covers
# its absence).
pytest.importorskip("RNA")

README_DNA = "GGGAGGTCGTTACATCTGGGTAACACCGGTACTGATCCGGTGACCTCCC"


def _distance(a: tuple[float, float], b: tuple[float, float]) -> float:
    return math.hypot(a[0] - b[0], a[1] - b[1])


def _flat(points) -> list[float]:
    return [value for point in points for value in point]


def _readme_layout() -> StructureLayout:
    result = fold(README_DNA, is_rna=False)
    return layout_structure(result.length, result.pairs)


def _random_fold_layout(length: int, seed: int) -> StructureLayout:
    sequence = "".join(random.Random(seed).choices("ACGU", k=length))
    result = fold(sequence, is_rna=True)
    assert result.pairs, "the test needs a folded sequence"
    return layout_structure(result.length, result.pairs)


def test_every_base_has_a_position_and_a_label_direction() -> None:
    layout = _readme_layout()
    assert len(layout.positions) == len(layout.outward) == len(README_DNA)


def test_neighbours_and_partners_are_one_unit_apart() -> None:
    """Inside stems and loops; along the outer line the backbone may stretch, to keep
    neighbouring domains apart."""
    for layout in (_readme_layout(), _random_fold_layout(300, 1)):
        positions = layout.positions
        for k in range(len(positions) - 1):
            gap = _distance(positions[k], positions[k + 1])
            enclosed = any(i <= k and k + 1 <= j for i, j in layout.pairs)
            if enclosed:
                assert gap == pytest.approx(1.0, abs=1e-6), k
            else:
                assert gap >= 1.0 - 1e-6, k
        for i, j in layout.pairs:
            assert _distance(positions[i], positions[j]) == pytest.approx(1.0, abs=1e-6)


def test_neighbouring_outer_domains_do_not_overlap() -> None:
    # Two hairpins side by side on the outer line, with large loops.
    pairs = [(0, 15), (1, 14), (16, 31), (17, 30)]
    layout = layout_structure(32, pairs)
    first = [layout.positions[k] for k in range(16)]
    second = [layout.positions[k] for k in range(16, 32)]
    assert max(x for x, _ in first) < min(x for x, _ in second)


def test_hairpin_loop_bases_lie_on_one_circle() -> None:
    # ((((...)))): the closing pair 3-7 and the loop 4, 5, 6.
    layout = layout_structure(11, [(0, 10), (1, 9), (2, 8), (3, 7)])
    loop = [layout.positions[k] for k in range(3, 8)]
    cx = sum(x for x, _ in loop) / len(loop)
    cy = sum(y for _, y in loop) / len(loop)
    radii = [_distance(p, (cx, cy)) for p in loop]
    assert max(radii) - min(radii) < 1e-6


def test_readme_example_has_no_overlapping_bases() -> None:
    positions = _readme_layout().positions
    for i in range(len(positions)):
        for j in range(i + 2, len(positions)):
            assert _distance(positions[i], positions[j]) > 0.5, (i, j)


def test_without_pairs_the_bases_form_a_straight_line() -> None:
    layout = layout_structure(5, [])
    assert [y for _, y in layout.positions] == pytest.approx([0.0] * 5)
    assert [x for x, _ in layout.positions] == pytest.approx([0.0, 1.0, 2.0, 3.0, 4.0])


def test_label_directions_are_unit_vectors() -> None:
    for dx, dy in _readme_layout().outward:
        assert math.hypot(dx, dy) == pytest.approx(1.0)


def test_label_direction_of_a_loop_base_points_away_from_the_loop() -> None:
    layout = layout_structure(11, [(0, 10), (1, 9), (2, 8), (3, 7)])
    loop = [layout.positions[k] for k in range(3, 8)]
    centre = (sum(x for x, _ in loop) / 5, sum(y for _, y in loop) / 5)
    x, y = layout.positions[5]
    dx, dy = layout.outward[5]
    assert _distance((x + dx, y + dy), centre) > _distance((x, y), centre)


def test_bounds_enclose_all_bases() -> None:
    layout = _readme_layout()
    left, top, right, bottom = layout.bounds()
    assert all(left <= x <= right and top <= y <= bottom for x, y in layout.positions)


def test_four_quarter_turns_and_two_mirrors_change_nothing() -> None:
    layout = _readme_layout()
    turned = transformed(layout, 4, mirrored=False)
    assert _flat(turned.positions) == pytest.approx(_flat(layout.positions))
    mirrored = transformed(transformed(layout, 0, mirrored=True), 0, mirrored=True)
    assert _flat(mirrored.positions) == pytest.approx(_flat(layout.positions))
    assert transformed(layout, 0, mirrored=False) == layout


def test_a_quarter_turn_is_counter_clockwise() -> None:
    layout = layout_structure(3, [])
    turned = transformed(layout, 1, mirrored=False)
    for (x, y), (tx, ty) in zip(layout.positions, turned.positions, strict=True):
        assert (tx, ty) == pytest.approx((-y, x))
    for (dx, dy), (tx, ty) in zip(layout.outward, turned.outward, strict=True):
        assert (tx, ty) == pytest.approx((-dy, dx))


def test_mirroring_flips_left_and_right() -> None:
    layout = _readme_layout()
    mirrored = transformed(layout, 0, mirrored=True)
    for (x, y), (mx, my) in zip(layout.positions, mirrored.positions, strict=True):
        assert (mx, my) == pytest.approx((-x, y))
    assert mirrored.pairs == layout.pairs


TRNA = "GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCACCA"


def test_loose_ends_keep_clear_of_the_structure() -> None:
    """A free 5' or 3' end runs along the outer line unless it would run into a branch;
    then it hangs down instead (the yeast tRNA-Phe sequence, whose 3' end ACCA ran into
    a stem)."""
    result = fold(TRNA, is_rna=True)
    layout = layout_structure(result.length, result.pairs)
    first = min(i for i, _ in result.pairs)
    last = max(j for _, j in result.pairs)
    ends = [*range(first), *range(last + 1, result.length)]
    for k in ends:
        for m in range(result.length):
            if abs(k - m) > 1:
                assert _distance(layout.positions[k], layout.positions[m]) > 0.8, (k, m)
