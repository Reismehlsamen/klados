"""Size ladders: the ones that come with the program, and the user's own.

Reference values: the fragment sizes of the classic digest markers as they are given in
the literature. They follow from the published sequences (lambda: Sanger et al. 1982,
J. Mol. Biol. 162, 729-773; phiX174: Sanger et al. 1978, J. Mol. Biol. 125, 225-246;
pBR322: Watson 1988, Gene 70, 399-403; pUC19: Yanisch-Perron et al. 1985, Gene 33,
103-119) and are printed in laboratory manuals and on the data sheets of everyone who
sells these markers. The lists below were typed in from such tables, not computed.

The program's own values are computed from GenBank records by
``tools/build_ladder_data.py`` (see tests/reference/README.md).

The ladders of New England Biolabs cannot be computed. Their bands are typed into that
script from the product pages; here only what the pages say in words is checked: the
range of each ladder, its number of bands and which band is the bright reference band.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from core.analysis import (
    Ladder,
    LadderDefaults,
    LadderError,
    parse_sizes,
    read_ladders,
    standard_ladders,
    write_ladders,
)
from core.analysis.ladder import ladders_from_json, ladders_to_json

# fmt: off
PBR322_MSPI = [
    622, 527, 404, 307, 242, 238, 217, 201, 190, 180, 160, 160, 147, 147, 123, 110,
    90, 76, 67, 34, 34, 26, 26, 15, 9, 9,
]
# fmt: on
PUBLISHED = {
    "λ DNA / HindIII": (48502, [23130, 9416, 6557, 4361, 2322, 2027, 564, 125]),
    "λ DNA / EcoRI": (48502, [21226, 7421, 5804, 5643, 4878, 3530]),
    "λ DNA / EcoRI + HindIII": (
        48502,
        [21226, 5148, 4973, 4268, 3530, 2027, 1904, 1584, 1375, 947, 831, 564, 125],
    ),
    "ΦX174 DNA / HaeIII": (5386, [1353, 1078, 872, 603, 310, 281, 271, 234, 194, 118, 72]),
    "pBR322 DNA / MspI": (4361, PBR322_MSPI),
    "pUC19 DNA / MspI": (2686, [501, 489, 404, 331, 242, 190, 147, 111, 110, 67, 34, 34, 26]),
}
# Genome lengths of the ladders without a published table to compare with: their sizes
# must at least add up. The build script checks all ladders against Biopython.
LENGTHS = {
    "λ DNA / BstEII": 48502,
    "λ DNA / PstI": 48502,
    "pBR322 DNA / HaeIII": 4361,
    "pBR322 DNA / BstNI": 4361,
}
# New England Biolabs: number of fragments, smallest, largest, and the reference bands
# that the product pages describe as brighter than their neighbours.
NEB = {
    "NEB 1 kb Plus DNA Ladder": (20, 100, 10002, [3001, 1000, 517, 500]),
    "NEB 1 kb DNA Ladder": (11, 500, 10002, [3001]),
    "NEB 100 bp DNA Ladder": (13, 100, 1517, [1000, 517, 500]),
    "NEB 50 bp DNA Ladder": (17, 50, 1350, [200]),
    "NEB Low Molecular Weight DNA Ladder": (11, 25, 766, [200]),
    "NEB Ultra Low Range DNA Ladder": (13, 10, 700, [10]),
    "NEB 1 kb Extend DNA Ladder": (15, 500, 48502, [3001]),
    "NEB Fast DNA Ladder": (11, 50, 10002, [1000]),
    "NEB PCR Marker": (5, 50, 766, []),
    "NEB λ DNA-Mono Cut Mix": (10, 1503, 48502, []),
}


def _ladder(name: str) -> Ladder:
    return next(ladder for ladder in standard_ladders() if ladder.name == name)


@pytest.mark.parametrize("name", PUBLISHED)
def test_ladders_have_the_published_sizes(name: str) -> None:
    length, sizes = PUBLISHED[name]
    assert sum(sizes) == length  # the published sizes are consistent in themselves
    assert list(_ladder(name).sizes) == sizes


def test_every_digest_is_complete() -> None:
    names = [ladder.name for ladder in standard_ladders()]
    assert set(names) == set(PUBLISHED) | set(LENGTHS) | set(NEB)
    for ladder in standard_ladders():
        if ladder.name in NEB:
            continue
        length = PUBLISHED[ladder.name][0] if ladder.name in PUBLISHED else LENGTHS[ladder.name]
        assert sum(ladder.sizes) == length, ladder.name
        assert list(ladder.sizes) == sorted(ladder.sizes, reverse=True)
        assert ladder.equimolar and not ladder.masses
        assert "GenBank" in ladder.description


@pytest.mark.parametrize("name", NEB)
def test_ladders_of_new_england_biolabs(name: str) -> None:
    count, smallest, largest, reference_bands = NEB[name]
    ladder = _ladder(name)
    assert (len(ladder.sizes), ladder.sizes[-1], ladder.sizes[0]) == (count, smallest, largest)
    assert len(ladder.masses) == count and not ladder.equimolar
    assert "New England Biolabs" in ladder.description and "www.neb.com" in ladder.description
    # A reference band holds more DNA than the bands next to it. Fragments that run as
    # one band (500 and 517 bp) share its mass.
    mass_of_band: dict[int, float] = {}
    for size, mass in zip(ladder.sizes, ladder.masses, strict=True):
        band = (
            500 if size == 517 and 500 in ladder.sizes and name != "NEB 1 kb DNA Ladder" else size
        )
        mass_of_band[band] = mass_of_band.get(band, 0.0) + mass
    bands = sorted(mass_of_band, reverse=True)
    for reference in reference_bands:
        reference = 500 if reference == 517 else reference
        index = bands.index(reference)
        neighbours = [bands[i] for i in (index - 1, index + 1) if 0 <= i < len(bands)]
        assert all(mass_of_band[reference] > mass_of_band[n] for n in neighbours), reference


def test_the_ladders_used_most_come_first() -> None:
    names = [ladder.name for ladder in standard_ladders()]
    assert names[:3] == ["NEB 1 kb Plus DNA Ladder", "NEB 1 kb DNA Ladder", "NEB 100 bp DNA Ladder"]
    assert names.index("λ DNA / HindIII") == len(NEB)


def test_the_digests_new_england_biolabs_sells_are_named() -> None:
    for name, product in (
        ("λ DNA / HindIII", "N3012"),
        ("λ DNA / BstEII", "N3014"),
        ("ΦX174 DNA / HaeIII", "N3026"),
        ("pBR322 DNA / BstNI", "N3031"),
        ("pBR322 DNA / MspI", "N3032"),
    ):
        assert product in _ladder(name).description
    # Computed, and one base off the product page at both ends of lambda; see the script.
    assert _ladder("λ DNA / BstEII").sizes[0] == 8453
    assert 5687 in _ladder("λ DNA / BstEII").sizes


def test_lambda_ladders_come_from_the_strain_that_is_sold() -> None:
    # Wild-type lambda lacks the HindIII site that the ind1 mutation makes at 37584; it
    # would give one fragment of 6682 bp instead of 6557 and 125.
    sizes = _ladder("λ DNA / HindIII").sizes
    assert 6557 in sizes and 125 in sizes and 6682 not in sizes
    assert "cI857 ind1 Sam7" in _ladder("λ DNA / HindIII").description


def test_band_amounts() -> None:
    digest_ladder = Ladder("digest", (4000, 2000, 1000), equimolar=True)
    assert digest_ladder.amounts() == (1.0, 0.5, 0.25)
    assert Ladder("mixed", (4000, 2000, 1000)).amounts() == (1.0, 1.0, 1.0)
    # Given masses win, and stay with their fragments when the ladder is sorted.
    weighed = Ladder("weighed", (1000, 3000, 2000), masses=(20, 100, 50), equimolar=True)
    assert weighed.sizes == (3000, 2000, 1000)
    assert weighed.masses == (100.0, 50.0, 20.0)
    assert weighed.amounts() == (1.0, 0.5, 0.2)
    for masses in ((1, 2), (1, 2, 0)):
        with pytest.raises(LadderError):
            Ladder("x", (300, 200, 100), masses=masses)


def test_default_ladders_by_fragment_size() -> None:
    defaults = LadderDefaults(small="100 bp", large="1 kb", boundary=1000)
    assert defaults.ladders_for([4000, 2500]) == ["1 kb"]
    assert defaults.ladders_for([800, 150]) == ["100 bp"]
    assert defaults.ladders_for([4000, 800]) == ["1 kb", "100 bp"]
    # The boundary itself counts as large.
    assert defaults.ladders_for([1000]) == ["1 kb"]
    assert defaults.ladders_for([999]) == ["100 bp"]
    # Nothing on the gel: the ladder for large fragments.
    assert defaults.ladders_for([]) == ["1 kb"]

    assert LadderDefaults("same", "same").ladders_for([4000, 800]) == ["same"]
    assert LadderDefaults(None, "1 kb").ladders_for([4000, 800]) == ["1 kb"]
    assert LadderDefaults(None, "1 kb").ladders_for([800]) == []
    assert LadderDefaults().ladders_for([4000, 800]) == []
    with pytest.raises(LadderError):
        LadderDefaults(boundary=0)


def test_a_ladder_is_sorted_and_checked() -> None:
    ladder = Ladder("  Mine ", (500, 3000, 1000, 1000))
    assert (ladder.name, ladder.sizes) == ("Mine", (3000, 1000, 1000, 500))
    for name, sizes in ((" ", (100,)), ("x", ()), ("x", (100, 0)), ("x", ("a",))):
        with pytest.raises(LadderError):
            Ladder(name, sizes)  # type: ignore[arg-type]


@pytest.mark.parametrize(
    ("text", "sizes"),
    [
        ("10000 8000 6000", (10000, 8000, 6000)),
        ("500\n1000\n1500", (1500, 1000, 500)),
        ("100, 200; 300", (300, 200, 100)),
        ("1.5 kb, 1 kb, 500 bp", (1500, 1000, 500)),
        ("1,5 kb 0.1kb 250BP", (1500, 250, 100)),
    ],
)
def test_sizes_as_typed(text: str, sizes: tuple[int, ...]) -> None:
    assert parse_sizes(text) == sizes


@pytest.mark.parametrize("text", ["", "abc", "0", "1.5", "1,500", "10.000", "1000,500", "12 x"])
def test_sizes_that_are_refused(text: str) -> None:
    # A thousands separator is never guessed at: 1,500 could be 1500 or 1 and 500.
    with pytest.raises(LadderError):
        parse_sizes(text)


def test_ladder_files_round_trip(tmp_path: Path) -> None:
    path = tmp_path / "Ladders.json"
    assert read_ladders(path) == []
    ladders = [
        Ladder("1 kb", (10000, 3000, 1000, 500), "from the fridge"),
        Ladder("Digest", (700, 300), equimolar=True),
        Ladder("Weighed", (700, 300), masses=(40.0, 60.0)),
    ]
    write_ladders(ladders, path)
    assert read_ladders(path) == ladders
    assert ladders_from_json(ladders_to_json(ladders)) == tuple(ladders)


def test_invalid_ladder_files(tmp_path: Path) -> None:
    with pytest.raises(LadderError):
        write_ladders([Ladder("A", (1,)), Ladder("a", (2,))], tmp_path / "x.json")
    for content in (
        "not json",
        "[]",
        '{"format": "something else"}',
        '{"format": "klados-ladders", "version": 99, "ladders": []}',
        '{"format": "klados-ladders", "version": 1, "ladders": [{"name": "x"}]}',
        '{"format": "klados-ladders", "version": 1, "ladders": [{"name": "x", "sizes": []}]}',
    ):
        damaged = tmp_path / "damaged.json"
        damaged.write_text(content, encoding="utf-8")
        with pytest.raises(LadderError):
            read_ladders(damaged)
