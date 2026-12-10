"""Primers checked on the whole template, batch design and sequencing primers along a
construct (core/analysis/primer_check.py, primer_plan.py, sequencing_primers.py, and
design_primer_candidates in primer.py).

Expected values and their sources (see tests/reference/README.md):

- pBR322 (NCBI J01749.1): the tet gene runs 86..1276, so primers on its first and last
  20 bases make a product of 1191 bp, worked out by hand (as in tests/test_primer.py).
- Off-target sites and products: templates built from pBR322 with a known copy of a
  stretch (direct or inverted) at a known place, so that the extra sites and product
  sizes follow by hand; and the pattern search (core/analysis/search.py) as an
  independent implementation for perfectly matching primers, with products worked out
  from its matches by brute force in the test.
- Coverage of a walk: a brute-force count of every base of the region against the read
  model of the module header, independent of the interval arithmetic in the module.
"""

from __future__ import annotations

import itertools
import random
from pathlib import Path

import pytest

from core.analysis.primer import (
    BindingRules,
    DesignSettings,
    design_pcr_primers,
    design_primer_candidates,
    find_binding_sites,
    melting_temperature,
)
from core.analysis.primer_check import (
    PrimerChecker,
    check_pair,
    check_pairs,
    check_primers,
    find_products,
)
from core.analysis.primer_plan import (
    DesignTarget,
    design_batch,
    design_checked_pcr_primers,
    target_for,
)
from core.analysis.search import find_matches
from core.analysis.sequencing_primers import (
    WalkSettings,
    design_sequencing_primers,
)
from core.io import read_file
from core.model import Primer, SequenceRecord, Strand, Topology
from core.model.alphabet import reverse_complement
from core.model.location import Location, Segment


@pytest.fixture(scope="module")
def pbr322(reference_dir: Path) -> str:
    return read_file(reference_dir / "pBR322_J01749.1.gb").records[0].sequence


def _record(template: str, circular: bool) -> SequenceRecord:
    return SequenceRecord("t", template, Topology.CIRCULAR if circular else Topology.LINEAR)


# --- Candidates for single primers ----------------------------------------------------


@pytest.mark.parametrize("strand", [Strand.FORWARD, Strand.REVERSE])
@pytest.mark.parametrize(("earliest", "latest"), [(1000, 1100), (-60, 40), (4301, 4401)])
def test_candidates_have_their_three_prime_end_in_the_window(
    pbr322: str, strand: Strand, earliest: int, latest: int
) -> None:
    length = len(pbr322)
    settings = DesignSettings(min_tm=50, opt_tm=55, max_tm=62, min_gc=10)
    candidates = design_primer_candidates(
        pbr322, strand, earliest, latest, circular=True, settings=settings
    )
    assert candidates
    record = _record(pbr322, circular=True)
    penalties = [c.penalty for c in candidates]
    assert penalties == sorted(penalties)
    for candidate in candidates:
        assert record.extract(candidate.location) == candidate.sequence
        assert candidate.location.segments[0].strand is strand
        assert settings.min_tm <= candidate.tm <= settings.max_tm
        assert candidate.tm == pytest.approx(melting_temperature(candidate.sequence), abs=0.01)
        # The binding-site search puts its 3' end in the window too.
        site = next(
            s
            for s in find_binding_sites(pbr322, candidate.sequence, circular=True)
            if s.location == candidate.location
        )
        assert any(
            earliest <= site.three_prime_end + turn * length <= latest for turn in (-1, 0, 1)
        )


def test_candidates_off_a_linear_template_are_none(pbr322: str) -> None:
    assert design_primer_candidates(pbr322, Strand.FORWARD, -200, 10) == []
    length = len(pbr322)
    assert design_primer_candidates(pbr322, Strand.REVERSE, length - 5, length + 200) == []
    with pytest.raises(ValueError):
        design_primer_candidates(pbr322, Strand.FORWARD, 200, 100)


# --- Off-target sites and products ----------------------------------------------------


TET_F = 85, 105  # first 20 bases of tet (86..105)
TET_R = 1256, 1276  # last 20 bases of tet (1257..1276), primer on the bottom strand


def _tet_primers(template: str) -> tuple[str, str]:
    return template[slice(*TET_F)], reverse_complement(template[slice(*TET_R)])


def test_tet_primers_make_one_product_of_1191_bp(pbr322: str) -> None:
    forward, reverse = _tet_primers(pbr322)
    check = check_pair(pbr322, forward, reverse, circular=True)
    assert check.is_specific
    assert [product.size for product in check.products] == [1191]
    assert check.products[0].location == Location.simple(85, 1276)
    assert check.forward.intended.location == Location.simple(*TET_F)
    assert check.reverse.intended.location == Location.simple(*TET_R, Strand.REVERSE)


def test_a_direct_copy_gives_off_target_sites_and_products(pbr322: str) -> None:
    # pBR322 (linear here) followed by 50 A and a copy of 1..1400: each tet primer binds
    # twice, and three products appear: the intended one, the same in the copy, and
    # one from the first forward site to the second reverse site.
    copy_at = len(pbr322) + 50
    template = pbr322 + "A" * 50 + pbr322[:1400]
    forward, reverse = _tet_primers(pbr322)
    intended = (Location.simple(*TET_F), Location.simple(*TET_R, Strand.REVERSE))
    check = check_pair(template, forward, reverse, intended=intended)
    assert not check.is_specific
    assert [s.location for s in check.forward.off_targets] == [
        Location.simple(copy_at + 85, copy_at + 105)
    ]
    assert [s.location for s in check.reverse.off_targets] == [
        Location.simple(copy_at + 1256, copy_at + 1276, Strand.REVERSE)
    ]
    sizes = sorted(p.size for p in check.products)
    assert sizes == sorted([1191, 1191, copy_at + 1276 - 85])
    assert check.unintended_count == 2
    # Too long for ordinary PCR: not counted.
    shorter = check_pair(template, forward, reverse, intended=intended, max_product=5000)
    assert shorter.unintended_count == 1


def test_an_inverted_copy_lets_one_primer_make_a_product(pbr322: str) -> None:
    # The reverse complement of the forward primer's stretch at a known place downstream:
    # the forward primer now also binds the bottom strand and primes towards itself.
    template = pbr322[:2000] + reverse_complement(pbr322[60:120]) + pbr322[2000:]
    forward, reverse = _tet_primers(pbr322)
    check = check_pair(template, forward, reverse)
    self_products = [p for p in check.unintended if p.forward == 0 and p.reverse == 0]
    # From the forward site at 86..105 to the copy, whose primer site ends where the
    # copied stretch 61..120 reads base 86 on the bottom strand: 2000 + (120 - 85).
    assert [p.size for p in self_products] == [2000 + 120 - 85 - 85]
    record = _record(template, circular=False)
    product = record.extract(self_products[0].location)
    assert product.startswith(forward)
    assert product.endswith(reverse_complement(forward))


def test_products_across_the_origin_of_a_ring(pbr322: str) -> None:
    length = len(pbr322)
    forward = pbr322[length - 300 : length - 280]
    reverse = reverse_complement(pbr322[200:220])
    check = check_pair(pbr322, forward, reverse, circular=True)
    assert [p.size for p in check.products] == [300 + 220]
    location = check.products[0].location
    assert location.segments == (Segment(length - 300, length), Segment(0, 220))
    # Linear, the same primers point away from each other: no product.
    assert check_pair(pbr322, forward, reverse).products == ()


def test_products_agree_with_the_pattern_search(pbr322: str) -> None:
    """Random perfect primers, some planted twice: products from the sites against
    products worked out from the matches of the pattern search."""
    rng = random.Random(7)
    for _ in range(20):
        template = list(pbr322[:3000])
        primers = []
        for _ in range(3):
            start = rng.randrange(0, 2950)
            primer = "".join(template[start : start + 22])
            if rng.random() < 0.5:
                primer = reverse_complement(primer)
            primers.append(primer)
            if rng.random() < 0.5:  # a second copy, either way round
                at = rng.randrange(0, 2950)
                planted = primer if rng.random() < 0.5 else reverse_complement(primer)
                template[at : at + 22] = planted
        text = "".join(template)
        rules = BindingRules(three_prime_matches=22, min_annealed=22, max_mismatches=0)
        checks = check_primers(text, primers, rules=rules)
        products = find_products([c.sites for c in checks], primers, len(text))
        expected = []
        matches = [find_matches(text, p) for p in primers]
        for i, forward_matches in enumerate(matches):
            for j, reverse_matches in enumerate(matches):
                for f in forward_matches:
                    if f.location.strand is not Strand.FORWARD:
                        continue
                    for r in reverse_matches:
                        if r.location.strand is not Strand.REVERSE:
                            continue
                        if r.location.start >= f.location.end:
                            expected.append((i, j, r.location.end - f.location.start))
        got = sorted((p.forward, p.reverse, p.size) for p in products)
        assert got == sorted(expected)


def test_off_targets_are_ordered_strongest_first(pbr322: str) -> None:
    # A copy with one mismatch at primer position 9 (it pays to anneal past it: 8 more
    # pairs against a penalty of 3), and an exact copy.
    primer = pbr322[500:522]
    mutated = "T" if primer[8] != "T" else "A"
    one_off = primer[:8] + mutated + primer[9:]
    template = pbr322 + "A" * 30 + one_off + "A" * 30 + primer + "A" * 30
    [check] = check_primers(template, [primer], intended=[Location.simple(500, 522)])
    assert check.intended is not None
    assert [len(s.mismatches) for s in check.off_targets] == [0, 1]
    [unknown] = check_primers(template, [primer])
    assert unknown.intended.is_perfect and len(unknown.off_targets) == 2


def test_the_checker_agrees_with_check_primers(pbr322: str) -> None:
    rng = random.Random(3)
    checker = PrimerChecker(pbr322, circular=True, longest=30)
    for _ in range(30):
        start = rng.randrange(len(pbr322))
        primer = (pbr322 + pbr322)[start : start + rng.randrange(18, 30)]
        [expected] = check_primers(pbr322, [primer], circular=True)
        assert checker.check(primer) == expected
    with pytest.raises(ValueError):
        checker.check("A" * 31)


# --- Checked design and batch ---------------------------------------------------------


def test_checked_design_on_a_unique_template_is_all_specific(pbr322: str) -> None:
    design = design_checked_pcr_primers(pbr322, 1000, 1500, circular=True)
    assert len(design.pairs) == DesignSettings().pairs
    assert design.specific_count == len(design.pairs)
    for pair, check in zip(design.pairs, design.checks, strict=True):
        assert check.forward.intended.location == pair.forward.location
        assert check.reverse.intended.location == pair.reverse.location
        assert [p.size for p in check.products] == [pair.product_size]


def test_checked_design_puts_specific_pairs_first(pbr322: str) -> None:
    # A copy of 860..900, where primer3's favourite forward primers lie (871..890 and
    # 870..889 for this region), makes those bind twice.
    template = pbr322[:3000] + "A" * 40 + pbr322[860:900]
    plain = design_pcr_primers(template, 1000, 1500)
    assert plain.pairs[0].forward.location.start >= 860
    assert plain.pairs[0].forward.location.end <= 900
    design = design_checked_pcr_primers(template, 1000, 1500, settings=DesignSettings(pairs=10))
    flags = [check.is_specific for check in design.checks]
    assert flags[0]
    assert flags == sorted(flags, reverse=True)
    for pair, check in zip(design.pairs, design.checks, strict=True):
        location = pair.forward.location
        if location.start >= 860 and location.end <= 900:
            assert not check.forward.is_specific
            assert len(check.forward.off_targets) == 1
        elif location.end < 860 or location.start > 925:
            assert check.forward.is_specific


def test_targets_from_locations() -> None:
    across = Location((Segment(4300, 4361), Segment(0, 100)))
    assert target_for("ori", across, circular=True) == DesignTarget("ori", 4300, 100)
    assert target_for("bla", Location.simple(10, 20, Strand.REVERSE), False) == DesignTarget(
        "bla", 10, 20
    )


def test_a_batch_designs_each_target_and_reports_failures(pbr322: str) -> None:
    targets = [
        DesignTarget("a", 1000, 1500),
        DesignTarget("bad", 3000, 2000),
        DesignTarget("b", 2000, 2400),
    ]
    entries = design_batch(pbr322, targets, settings=DesignSettings(pairs=2))
    assert [e.target.name for e in entries] == ["a", "bad", "b"]
    assert entries[1].design is None and entries[1].error
    for entry in (entries[0], entries[2]):
        pair, check = entry.best
        assert pair.forward.location.end <= entry.target.start
        assert pair.reverse.location.start >= entry.target.end
        assert check.is_specific
    seen = []
    stopped = design_batch(
        pbr322, targets, progress=lambda done, total: seen.append(done) or done < 1
    )
    assert len(stopped) == 1 and seen == [0, 1]


# --- Sequencing primers ---------------------------------------------------------------


def _covered(plan, settings: WalkSettings, length: int, circular: bool) -> dict[Strand, set[int]]:
    """Every template base a read covers, by brute force over the read model."""
    covered: dict[Strand, set[int]] = {Strand.FORWARD: set(), Strand.REVERSE: set()}
    for primer in plan.primers:
        end = primer.three_prime_end
        if primer.strand is Strand.FORWARD:
            positions = range(end + settings.skip, end + settings.skip + settings.read_length)
        else:
            positions = range(end - settings.skip - settings.read_length, end - settings.skip)
        for position in positions:
            if circular:
                covered[primer.strand].add(position % length)
            elif 0 <= position < length:
                covered[primer.strand].add(position)
    return covered


def _positions(locations) -> set[int]:
    return {p for location in locations for s in location.segments for p in range(s.start, s.end)}


@pytest.mark.parametrize(
    ("start", "end", "circular"),
    [(0, 0, True), (3500, 1200, True), (0, 4361, False), (1000, 3000, False)],
)
def test_a_walk_covers_the_region(pbr322: str, start: int, end: int, circular: bool) -> None:
    settings = WalkSettings()
    plan = design_sequencing_primers(pbr322, start, end, circular=circular, settings=settings)
    length = len(pbr322)
    region = _positions([plan.region])
    covered = _covered(plan, settings, length, circular)
    either = covered[Strand.FORWARD] | covered[Strand.REVERSE]
    both = covered[Strand.FORWARD] & covered[Strand.REVERSE]
    assert _positions(plan.gaps) == region - either
    assert _positions(plan.single_strand) == (region & either) - both
    if circular or start > 0:
        assert plan.is_complete and not plan.single_strand
    else:  # nothing can prime before the first base of a linear molecule
        assert plan.is_complete
        assert 0 in _positions(plan.single_strand)
    record = _record(pbr322, circular)
    for primer in plan.primers:
        assert record.extract(primer.primer.location) == primer.primer.sequence
        assert primer.check.is_specific
    # Neighbouring primers on one strand lie min_spacing to max_spacing apart.
    for strand in (Strand.FORWARD, Strand.REVERSE):
        ends = [p.three_prime_end for p in plan.primers if p.strand is strand]
        steps = [abs(b - a) for a, b in itertools.pairwise(ends)]
        if circular:
            steps = [min(s % length, length - s % length) for s in steps]
        assert all(settings.min_spacing <= s <= settings.max_spacing for s in steps)


def test_a_walk_on_one_strand(pbr322: str) -> None:
    settings = WalkSettings(reverse=False, min_spacing=300, max_spacing=400, read_length=500)
    plan = design_sequencing_primers(pbr322, 1000, 3000, settings=settings)
    assert {p.strand for p in plan.primers} == {Strand.FORWARD}
    assert plan.is_complete and plan.single_strand == ()
    assert len(plan.primers) >= 2000 // 400


@pytest.mark.parametrize(
    ("start", "end", "circular"),
    [(1000, 2000, False), (1000, 2400, False), (3500, 1200, True), (0, 0, True)],
)
def test_the_strands_can_share_a_region(pbr322: str, start: int, end: int, circular: bool) -> None:
    shared = WalkSettings(overlap=100)
    plan = design_sequencing_primers(pbr322, start, end, circular=circular, settings=shared)
    length = len(pbr322)
    region = _positions([plan.region])
    covered = _covered(plan, shared, length, circular)
    forward, reverse = (covered[s] & region for s in (Strand.FORWARD, Strand.REVERSE))
    assert plan.is_complete and forward | reverse == region
    assert len(forward & reverse) >= 100  # they meet in the middle
    assert plan.single_strand == ()  # one strand is the plan, not a flaw
    # Forward reads take the start, reverse reads the end.
    first, last = (
        min(region, key=lambda p: (p - start) % length),
        max(region, key=lambda p: (p - start) % length),
    )
    if len(region) < length:  # on the whole ring they also meet at the origin
        assert first in forward - reverse and last in reverse - forward
    full = design_sequencing_primers(pbr322, start, end, circular=circular)
    assert len(plan.primers) < len(full.primers)
    if len(region) <= 1000:
        assert sorted(p.strand.value for p in plan.primers) == sorted(
            s.value for s in (Strand.FORWARD, Strand.REVERSE)
        )


def test_a_walk_avoids_primers_that_bind_twice(pbr322: str) -> None:
    # A copy of 401..500 at the end. Without the check the walk would take a primer
    # from that stretch; with it, every primer binds once.
    copy = pbr322[400:500]
    template = pbr322 + "A" * 30 + copy
    plan = design_sequencing_primers(template, 0, 0, circular=True)
    assert plan.is_complete
    assert plan.nonspecific == ()
    record = _record(template, circular=True)
    assert all(p.primer.sequence not in copy for p in plan.primers)
    assert all(record.extract(p.primer.location) == p.primer.sequence for p in plan.primers)
    # Where the copy is far longer than a window, no specific primer exists there; the
    # walk takes one anyway and says so.
    template = pbr322 + "A" * 30 + pbr322[300:1300]
    plan = design_sequencing_primers(template, 0, 0, circular=True)
    assert plan.nonspecific
    assert all(len(p.check.off_targets) >= 1 for p in plan.nonspecific)


def test_a_walk_reports_where_no_primer_fits(pbr322: str) -> None:
    # 2000 bases of AT repeats in the middle: no primer can lie there, and reads from
    # either side do not reach across, so a gap stays.
    template = pbr322[:1500] + "AT" * 1000 + pbr322[1500:3000]
    plan = design_sequencing_primers(template, 0, len(template))
    assert plan.missing
    assert not plan.is_complete
    gap = _positions(plan.gaps)
    assert gap and gap <= set(range(1500, 3500))
    assert all(m.earliest >= 1500 - 50 and m.latest <= 3500 + 50 for m in plan.missing)


def test_a_walk_can_be_stopped(pbr322: str) -> None:
    calls = []
    plan = design_sequencing_primers(
        pbr322,
        0,
        0,
        circular=True,
        progress=lambda done, total: calls.append(done) or len(calls) < 3,
    )
    assert len(calls) == 3
    assert len(plan.primers) == 2
    assert not plan.is_complete


def test_walk_settings_refuse_nonsense() -> None:
    with pytest.raises(ValueError):
        WalkSettings(min_spacing=700, max_spacing=500)
    with pytest.raises(ValueError):
        WalkSettings(max_spacing=900, read_length=800)
    with pytest.raises(ValueError):
        WalkSettings(forward=False, reverse=False)
    with pytest.raises(ValueError):
        WalkSettings(skip=-1)
    with pytest.raises(ValueError):
        WalkSettings(overlap=-1)


def test_several_pairs_are_checked_as_each_alone(pbr322: str) -> None:
    pairs = [_tet_primers(pbr322), (pbr322[3000:3020], reverse_complement(pbr322[3400:3420]))]
    together = check_pairs(pbr322, pairs, circular=True)
    assert together == [check_pair(pbr322, *pair, circular=True) for pair in pairs]


def test_a_region_shorter_than_a_primer_gets_a_pair(pbr322: str) -> None:
    # A site of four bases (an echinomycin binding site, 80..83 in J01749.1): the
    # product must still contain it, and is at least as long as a primer.
    design = design_checked_pcr_primers(pbr322, 79, 83)
    assert design.pairs
    for pair in design.pairs:
        assert pair.forward.location.end <= 79
        assert pair.reverse.location.start >= 83


# --- Sequencing primers from the lab's list -------------------------------------------


def _forward(pbr322: str, three_prime: int, length: int = 20, tail: str = "") -> Primer:
    return Primer(f"fwd{three_prime}", tail + pbr322[three_prime - length : three_prime])


def _reverse(pbr322: str, three_prime: int, length: int = 20) -> Primer:
    return Primer(
        f"rev{three_prime}", reverse_complement(pbr322[three_prime : three_prime + length])
    )


def test_a_primer_of_the_list_is_taken_where_it_fits(pbr322: str) -> None:
    # Forward walk over 1000..3000: the first 3' end lies in 750..950, and each next one
    # 500 to 700 further. The primer of the list ends at 900.
    settings = WalkSettings(reverse=False)
    stock = _forward(pbr322, 900)
    plain = design_sequencing_primers(pbr322, 1000, 3000, settings=settings)
    plan = design_sequencing_primers(pbr322, 1000, 3000, settings=settings, existing=[stock])
    first = plan.primers[0]
    assert first.existing == stock
    assert first.three_prime_end == 900
    assert first.primer.sequence == stock.sequence
    assert first.primer.location == Location.simple(880, 900)
    assert first.read == Location.simple(950, 1750)
    assert plan.from_list == (first,)
    assert plan.to_order == plan.primers[1:]
    assert all(p.existing is None for p in plan.to_order)
    # The walk goes on from the primer taken: 1400..1600.
    assert 1400 <= plan.primers[1].three_prime_end <= 1600
    assert plan.is_complete
    assert len(plan.to_order) <= len(plain.primers)


def test_the_farthest_primer_of_the_window_wins(pbr322: str) -> None:
    # (A primer ending at 940 would fold, hairpin 77 °C, and is not taken.)
    stock = [_forward(pbr322, 800), _forward(pbr322, 930), _forward(pbr322, 900)]
    plan = design_sequencing_primers(
        pbr322, 1000, 3000, settings=WalkSettings(reverse=False), existing=stock
    )
    assert plan.primers[0].existing == stock[1]


def test_a_reverse_primer_of_the_list(pbr322: str) -> None:
    # Reverse walk over 1000..3000: the first 3' end lies in 3050..3250.
    stock = _reverse(pbr322, 3200)
    plan = design_sequencing_primers(
        pbr322, 1000, 3000, settings=WalkSettings(forward=False), existing=[stock]
    )
    first = plan.primers[0]
    assert first.existing == stock
    assert first.three_prime_end == 3200
    assert first.strand is Strand.REVERSE
    assert first.read == Location.simple(2350, 3150, Strand.REVERSE)
    assert 2500 <= plan.primers[1].three_prime_end <= 2700


def test_a_primer_with_a_tail_is_used_by_its_3_prime_end(pbr322: str) -> None:
    # A tail that does not fold (GGATC... would give a hairpin over 47 °C).
    tail = "AAGTT" + ("A" if pbr322[879] != "A" else "C")  # its last base does not pair
    stock = _forward(pbr322, 900, tail=tail)
    plan = design_sequencing_primers(
        pbr322, 1000, 3000, settings=WalkSettings(reverse=False), existing=[stock]
    )
    first = plan.primers[0]
    assert first.existing == stock and first.three_prime_end == 900
    assert first.primer.sequence == stock.sequence  # the whole primer, tail included
    assert first.primer.location == Location.simple(880, 900)  # the annealed part


def test_a_primer_across_the_origin_is_found(pbr322: str) -> None:
    length = len(pbr322)
    settings = WalkSettings(reverse=False)
    # Whole ring: the first 3' end lies at 4111..4311, here at 4251.
    stock = Primer("before", pbr322[length - 130 : length - 110])
    plan = design_sequencing_primers(
        pbr322, 0, 0, circular=True, settings=settings, existing=[stock]
    )
    assert plan.primers[0].existing == stock
    assert plan.primers[0].three_prime_end == length - 110
    # Region from 200: the first window is -50..150 and holds a primer that spans the
    # origin, with its 3' end at 10.
    spanning = Primer("spans", pbr322[length - 10 :] + pbr322[:10])
    plan = design_sequencing_primers(
        pbr322, 200, 1000, circular=True, settings=settings, existing=[spanning]
    )
    assert plan.primers[0].existing == spanning
    assert plan.primers[0].three_prime_end == 10
    assert plan.primers[0].primer.location.segments[0].start == length - 10


def test_unfit_primers_of_the_list_are_not_taken(pbr322: str) -> None:
    settings = WalkSettings(reverse=False)
    good = pbr322[880:900]
    flipped = good[:3] + ("A" if good[3] != "A" else "C") + good[4:]  # one mismatch inside
    unfit = {
        "binds nowhere": Primer("none", "ACGT" * 5),
        "too short": Primer("short", good[-16:]),
        "mismatch": Primer("mismatch", flipped),
        "degenerate": Primer("degenerate", good[:-1] + "N"),
    }
    for reason, primer in unfit.items():
        plan = design_sequencing_primers(pbr322, 1000, 3000, settings=settings, existing=[primer])
        assert plan.from_list == (), reason
        assert plan.is_complete, reason


def test_a_primer_of_the_list_too_weak_to_anneal_is_not_taken() -> None:
    # A 17-mer of A and T pairs perfectly once, but its Tm (about 30 °C after SantaLucia at
    # primer3's defaults) is far below any sequencing anneal: designing is the better choice.
    import random

    from core.analysis.primer import analyze_primer
    from core.analysis.sequencing_primers import EXISTING_MIN_TM

    rng = random.Random(1)
    weak = "ATTATAAATTTATTAAT"
    template = "".join(rng.choice("ACGT") for _ in range(3000))
    template = template[:600] + weak + template[617:]
    assert analyze_primer(weak).tm < EXISTING_MIN_TM
    plan = design_sequencing_primers(
        template,
        0,
        len(template),
        settings=WalkSettings(reverse=False),
        existing=[Primer("weak", weak), Primer("tailed", "G" * 30 + weak)],
    )
    assert plan.from_list == ()
    assert all(p.primer.tm >= 57.0 for p in plan.primers)


def test_common_universal_primers_stay_above_the_bound() -> None:
    # The bound must not throw out the primers labs sequence with every day.
    from core.analysis.primer import analyze_primer
    from core.analysis.sequencing_primers import EXISTING_MIN_TM

    universal = {
        "M13 -20 forward": "GTAAAACGACGGCCAGT",
        "M13 reverse (-27)": "CAGGAAACAGCTATGAC",
        "T7 promoter": "TAATACGACTCACTATAGGG",
        "SP6": "ATTTAGGTGACACTATAG",
        "T7 terminator": "GCTAGTTATTGCTCAGCGG",
    }
    for name, sequence in universal.items():
        assert analyze_primer(sequence).tm >= EXISTING_MIN_TM, name


def test_a_primer_of_the_list_with_a_strong_hairpin_is_not_taken(pbr322: str) -> None:
    # A 5' tail that folds back onto the primer makes a hairpin over the structure limit.
    from core.analysis.primer import analyze_primer
    from core.analysis.sequencing_primers import _has_critical_structure

    annealed = pbr322[880:900]
    folding = Primer("folds", reverse_complement(annealed[-12:]) + "TTTT" + annealed)
    assert _has_critical_structure(folding.sequence, None)
    assert analyze_primer(annealed).tm >= 44.0
    plan = design_sequencing_primers(
        pbr322, 1000, 3000, settings=WalkSettings(reverse=False), existing=[folding]
    )
    assert plan.from_list == ()


def test_a_primer_that_binds_twice_is_not_taken(pbr322: str) -> None:
    twice = pbr322[880:900]
    template = pbr322[:3500] + "A" * 30 + twice + pbr322[3500:]
    plan = design_sequencing_primers(
        template,
        1000,
        3000,
        settings=WalkSettings(reverse=False),
        existing=[Primer("twice", twice)],
    )
    assert plan.from_list == ()


def test_a_primer_outside_every_window_is_not_taken(pbr322: str) -> None:
    # 3' end at 1100 is neither in the first window (750..950) nor the second one
    # (1400..1600 after a primer at 900), so it can only be taken if it fits a window of
    # the walk; the walk starts by designing at 950 or before, and 1100 is never in reach.
    plan = design_sequencing_primers(
        pbr322,
        1000,
        3000,
        settings=WalkSettings(reverse=False),
        existing=[_forward(pbr322, 1100)],
    )
    assert all(p.three_prime_end != 1100 for p in plan.primers)
    assert plan.from_list == ()


def test_the_list_is_cheaper_than_designing(pbr322: str, monkeypatch) -> None:
    import core.analysis.sequencing_primers as module

    calls = []
    original = module.design_primer_candidates

    def counting(*args, **kwargs):
        calls.append(args[2:4])
        return original(*args, **kwargs)

    monkeypatch.setattr(module, "design_primer_candidates", counting)
    settings = WalkSettings(reverse=False)
    plain = design_sequencing_primers(pbr322, 1000, 3000, settings=settings)
    designed = len(calls)
    calls.clear()
    # Every primer of the plain walk is in the list: nothing is left to ask primer3.
    stock = [Primer(f"p{i}", p.primer.sequence) for i, p in enumerate(plain.primers)]
    plan = design_sequencing_primers(pbr322, 1000, 3000, settings=settings, existing=stock)
    assert designed > 0 and calls == []
    assert plan.to_order == () and len(plan.from_list) == len(plain.primers)
    assert [p.three_prime_end for p in plan.primers] == [p.three_prime_end for p in plain.primers]
    assert [p.existing.name for p in plan.primers] == [s.name for s in stock]


def test_equal_primers_of_the_list_count_once(pbr322: str) -> None:
    first, second = _forward(pbr322, 900), _forward(pbr322, 900)
    second = Primer("copy", second.sequence)
    plan = design_sequencing_primers(
        pbr322, 1000, 3000, settings=WalkSettings(reverse=False), existing=[first, second]
    )
    assert plan.primers[0].existing == first
