"""Primer tools (core/analysis/primer.py) against published values and independent code.

Expected values and their sources (see tests/reference/README.md):

- Biopython's documentation of ``Bio.SeqUtils.MeltingTemp`` (docstring of the module,
  checked by Biopython's own doctests): CGTTCCAAAGATGTGGGCATGAGCTTAC has Tm 60.32 °C at
  50 mM Na+ and 25 nM of each strand, 60.79 °C with 10 mM Tris in addition (which counts
  as 5 mM monovalent cations), 67.39 °C with 1.5 mM Mg2+ on top.
- SantaLucia (1998, PNAS 95, 1460), worked example: the duplex CGTTGA/TCAACG has
  ΔG°37 = -5.35 kcal/mol in 1 M NaCl.
- Biopython ``Tm_NN`` with the SantaLucia 1998 table (``DNA_NN3``) and its salt
  correction (``saltcorr=5``) on random primers under random conditions.
- Binding sites: sites worked out by hand on pBR322 (NCBI J01749.1) and on constructed
  sequences, and the pattern search (core/analysis/search.py) as an independent
  implementation for perfectly matching primers.
"""

from __future__ import annotations

import random
from pathlib import Path

import pytest
from Bio.SeqUtils import MeltingTemp

from core.analysis.primer import (
    LONGEST_STRUCTURE_OLIGO,
    STRUCTURE_TM_LIMIT,
    BindingRules,
    Conditions,
    DesignSettings,
    StructureKind,
    analyze_primer,
    design_pcr_primers,
    dimer,
    find_binding_sites,
    gc_percent,
    hairpin,
    is_degenerate,
    melting_temperature,
    pair_structures,
    three_prime_dimer,
)
from core.analysis.search import find_matches
from core.io import read_file
from core.model import Strand
from core.model.alphabet import reverse_complement
from core.model.location import Location, Segment

BIOPYTHON_EXAMPLE = "CGTTCCAAAGATGTGGGCATGAGCTTAC"
NO_MAGNESIUM = Conditions(oligo_nm=50, monovalent_mm=50, divalent_mm=0, dntp_mm=0)


@pytest.fixture(scope="module")
def pbr322(reference_dir: Path) -> str:
    return read_file(reference_dir / "pBR322_J01749.1.gb").records[0].sequence


# --- Tm -------------------------------------------------------------------------------


def test_tm_matches_the_values_printed_in_biopythons_documentation() -> None:
    # 25 nM of each strand is primer3's 50 nM (C / 4 = 12.5 nM either way).
    assert melting_temperature(BIOPYTHON_EXAMPLE, NO_MAGNESIUM) == pytest.approx(60.32, abs=0.005)
    tris = Conditions(oligo_nm=50, monovalent_mm=55, divalent_mm=0, dntp_mm=0)
    assert melting_temperature(BIOPYTHON_EXAMPLE, tris) == pytest.approx(60.79, abs=0.005)
    magnesium = Conditions(oligo_nm=50, monovalent_mm=55, divalent_mm=1.5, dntp_mm=0)
    assert melting_temperature(BIOPYTHON_EXAMPLE, magnesium) == pytest.approx(67.39, abs=0.005)


def test_duplex_free_energy_matches_the_worked_example_of_santalucia_1998() -> None:
    one_molar = Conditions(monovalent_mm=1000, divalent_mm=0, dntp_mm=0)
    duplex = dimer("CGTTGA", "TCAACG", one_molar)
    # The paper sums ΔG values; primer3 works from ΔH and ΔS, which round differently.
    assert duplex.delta_g == pytest.approx(-5.35, abs=0.1)


def _biopython_tm(sequence: str, conditions: Conditions) -> float:
    self_complementary = sequence == reverse_complement(sequence)
    if self_complementary:
        strands = {"dnac1": conditions.oligo_nm, "dnac2": 0, "selfcomp": True}
    else:
        strands = {"dnac1": conditions.oligo_nm / 2, "dnac2": conditions.oligo_nm / 2}
    return MeltingTemp.Tm_NN(
        sequence,
        nn_table=MeltingTemp.DNA_NN3,
        Na=conditions.monovalent_mm,
        Mg=conditions.divalent_mm,
        dNTPs=conditions.dntp_mm,
        saltcorr=5,
        **strands,
    )


def test_tm_agrees_with_biopython_on_random_primers_and_conditions() -> None:
    rng = random.Random(1998)
    for _ in range(300):
        length = rng.randint(12, 90)
        sequence = "".join(rng.choice("ACGT") for _ in range(length))
        conditions = Conditions(
            oligo_nm=rng.choice([25, 50, 200, 500, 1000]),
            monovalent_mm=rng.choice([10, 50, 100, 150]),
            divalent_mm=rng.choice([0, 1.5, 2.0, 3.0]),
            dntp_mm=rng.choice([0, 0.2, 0.6, 0.8]),
        )
        expected = _biopython_tm(sequence, conditions)
        assert melting_temperature(sequence, conditions) == pytest.approx(expected, abs=0.01)


def test_tm_of_self_complementary_oligos_uses_the_whole_concentration() -> None:
    sequence = "GCGCATGCGC"
    assert melting_temperature(sequence, NO_MAGNESIUM) == pytest.approx(
        _biopython_tm(sequence, NO_MAGNESIUM), abs=0.01
    )


def test_default_conditions_are_those_of_primer3() -> None:
    assert Conditions() == Conditions(oligo_nm=50, monovalent_mm=50, divalent_mm=1.5, dntp_mm=0.6)


def test_more_salt_and_more_primer_raise_the_tm() -> None:
    base = melting_temperature(BIOPYTHON_EXAMPLE)
    assert melting_temperature(BIOPYTHON_EXAMPLE, Conditions(monovalent_mm=100)) > base
    assert melting_temperature(BIOPYTHON_EXAMPLE, Conditions(divalent_mm=3)) > base
    assert melting_temperature(BIOPYTHON_EXAMPLE, Conditions(oligo_nm=500)) > base
    # dNTPs bind magnesium and take it away.
    assert melting_temperature(BIOPYTHON_EXAMPLE, Conditions(dntp_mm=1.2)) < base


def test_tm_accepts_lower_case_rna_and_blanks() -> None:
    assert melting_temperature("cgtt ccaa") == melting_temperature("CGTTCCAA")
    assert melting_temperature("CGUUCCAA") == melting_temperature("CGTTCCAA")


@pytest.mark.parametrize("sequence", ["", "ACGTX", "ACGTNACGT", "RACGTACGT"])
def test_tm_refuses_what_has_no_single_value(sequence: str) -> None:
    with pytest.raises(ValueError):
        melting_temperature(sequence)


def test_degenerate_primers_have_no_tm_but_a_report() -> None:
    assert is_degenerate("ACGTRACGT")
    report = analyze_primer("GAYTTYGGNAARGG")
    assert report.tm is None
    assert report.structures == ()
    assert report.length == 14


@pytest.mark.parametrize(
    "conditions",
    [
        {"oligo_nm": 0},
        {"monovalent_mm": -1},
        {"divalent_mm": float("nan")},
        {"monovalent_mm": 0, "divalent_mm": 0.5, "dntp_mm": 0.6},
    ],
)
def test_conditions_refuse_nonsense(conditions: dict) -> None:
    with pytest.raises(ValueError):
        Conditions(**conditions)


def test_gc_percent() -> None:
    assert gc_percent("GGCCAATT") == 50
    assert gc_percent("SSAN") == 50


# --- Structures -----------------------------------------------------------------------


def test_a_strong_stem_is_found_as_a_hairpin_that_is_a_concern() -> None:
    # GCCGGC ... GCCGGC: a six-pair G·C stem around a loop of five.
    structure = hairpin("GCCGGCATCACCGGCGCC")
    assert structure.kind is StructureKind.HAIRPIN
    assert structure.found
    assert structure.delta_g < 0
    assert structure.tm > STRUCTURE_TM_LIMIT
    assert structure.is_concern
    assert structure.drawing


def test_a_primer_that_cannot_pair_with_itself_has_no_structures() -> None:
    report = analyze_primer("AAAAACAAAAACAAAAACAA")
    assert all(not s.found for s in report.structures)
    assert report.concerns == ()


def test_complementary_3_prime_ends_make_a_3_prime_dimer() -> None:
    # The last eight bases of each primer pair with each other.
    first = "TTTTTTTTTTTTGCGCGCGC"
    report = analyze_primer(first)
    by_kind = {s.kind: s for s in report.structures}
    assert by_kind[StructureKind.SELF_DIMER_3_PRIME].found
    # Complementarity at the 5' ends only cannot be extended: much weaker at the 3' end.
    five_prime = "GCGCGCGCTTTTTTTTTTTT"
    assert (
        three_prime_dimer(five_prime).delta_g
        > by_kind[StructureKind.SELF_DIMER_3_PRIME].delta_g + 3
    )


def test_a_primer_and_its_complement_form_a_heterodimer_near_the_primer_tm() -> None:
    primer = "AGCGGATAACAATTTCACACAGGA"
    structures = pair_structures(primer, reverse_complement(primer))
    assert [s.kind for s in structures] == [
        StructureKind.HETERODIMER,
        StructureKind.HETERODIMER_3_PRIME,
        StructureKind.HETERODIMER_3_PRIME,
    ]
    # ntthal also counts dangling ends and uses the 2004 parameters: close, not equal.
    assert structures[0].tm == pytest.approx(melting_temperature(primer), abs=3)
    assert pair_structures(primer, "ACGTN") == ()


def test_a_primer_too_long_to_fold_keeps_its_tm_but_gets_no_structures() -> None:
    long_primer = "ACGTTGCAAG" * 6 + "A"
    assert len(long_primer) == LONGEST_STRUCTURE_OLIGO + 1
    report = analyze_primer(long_primer)
    assert report.tm is not None
    assert report.gc_percent > 0
    # Empty means not computed: no value from a part of the primer (see the module head).
    assert report.structures == ()
    assert report.concerns == ()
    for call in (hairpin, dimer, three_prime_dimer):
        with pytest.raises(ValueError, match="at most 60 bases"):
            call(long_primer)
    assert len(analyze_primer(long_primer[:-1]).structures) == 3


def test_a_dimer_needs_only_one_primer_short_enough() -> None:
    long_primer = "ACGTTGCAAG" * 6 + "A"
    short = reverse_complement(long_primer[-20:])
    assert len(pair_structures(long_primer, short)) == 3
    assert pair_structures(long_primer, short)[0].found
    assert pair_structures(long_primer, long_primer) == ()


# --- Binding sites --------------------------------------------------------------------


def test_a_primer_taken_from_the_top_strand_binds_there(pbr322: str) -> None:
    # The start of tet, 86..105 in GenBank coordinates.
    primer = pbr322[85:105]
    sites = find_binding_sites(pbr322, primer, circular=True)
    assert len(sites) == 1
    site = sites[0]
    assert site.location == Location.simple(85, 105)
    assert site.strand is Strand.FORWARD
    assert site.three_prime_end == 105
    assert site.is_perfect
    assert site.annealed == primer
    assert site.annealed_tm() == melting_temperature(primer)


def test_a_reverse_primer_binds_the_top_strand_and_points_left(pbr322: str) -> None:
    # The end of tet (..1276), read on the bottom strand.
    primer = reverse_complement(pbr322[1256:1276])
    (site,) = find_binding_sites(pbr322, primer, circular=True)
    assert site.location == Location.simple(1256, 1276, Strand.REVERSE)
    assert site.three_prime_end == 1256


def test_a_5_prime_tail_hangs_over(pbr322: str) -> None:
    tail = "TTTTGGATCC"  # BamHI site with a clamp; does not pair before 86
    annealed = pbr322[85:105]
    assert pbr322[84] != "C"  # the tail's last base must not pair by chance
    (site,) = find_binding_sites(pbr322, tail + annealed, circular=True)
    assert site.tail == tail
    assert site.annealed == annealed
    assert site.location == Location.simple(85, 105)
    assert not site.is_perfect


def test_mismatches_inside_are_allowed_up_to_the_limit(pbr322: str) -> None:
    primer = list(pbr322[85:115])
    for position in (8, 14):
        primer[position] = "A" if primer[position] != "A" else "C"
    (site,) = find_binding_sites(pbr322, "".join(primer), circular=True)
    assert site.mismatches == (8, 14)
    assert site.location == Location.simple(85, 115)
    strict = BindingRules(max_mismatches=1)
    # One mismatch is allowed, the second ends the annealed part after base 9.
    (site,) = find_binding_sites(pbr322, "".join(primer), circular=True, rules=strict)
    assert site.annealed == "".join(primer)[9:]
    assert site.tail == "".join(primer)[:9]
    assert site.mismatches == (5,)


def test_a_mismatch_close_to_the_5_prime_end_is_not_worth_pairing(pbr322: str) -> None:
    # Two pairing bases do not make up for a mismatch (penalty 3): they become tail.
    primer = list(pbr322[85:110])
    primer[2] = "A" if primer[2] != "A" else "C"
    (site,) = find_binding_sites(pbr322, "".join(primer), circular=True)
    assert site.mismatches == ()
    assert site.tail == "".join(primer)[:3]


def test_a_mismatch_near_the_3_prime_end_prevents_binding(pbr322: str) -> None:
    primer = list(pbr322[85:110])
    primer[-3] = "A" if primer[-3] != "A" else "C"
    primer = "".join(primer)
    assert find_binding_sites(pbr322, primer, circular=True) == []
    loose = BindingRules(three_prime_matches=2, min_annealed=15)
    (site,) = find_binding_sites(pbr322, primer, circular=True, rules=loose)
    assert site.mismatches == (22,)


def test_too_short_an_annealed_part_does_not_count(pbr322: str) -> None:
    primer = "A" * 20 + pbr322[85:99]  # 14 bases pair, 15 are needed
    assert find_binding_sites(pbr322, primer, circular=True) == []
    rules = BindingRules(three_prime_matches=12, min_annealed=12)
    assert len(find_binding_sites(pbr322, primer, circular=True, rules=rules)) == 1


def test_sites_across_the_origin_on_both_strands(pbr322: str) -> None:
    length = len(pbr322)
    across = pbr322[-10:] + pbr322[:12]
    (forward,) = find_binding_sites(pbr322, across, circular=True)
    assert forward.location == Location((Segment(length - 10, length), Segment(0, 12)))
    assert forward.three_prime_end == 12
    (reverse,) = find_binding_sites(pbr322, reverse_complement(across), circular=True)
    assert reverse.location == Location(
        (Segment(0, 12, Strand.REVERSE), Segment(length - 10, length, Strand.REVERSE))
    )
    assert reverse.three_prime_end == length - 10
    # On a linear molecule there is no origin to cross.
    assert find_binding_sites(pbr322, across, circular=False) == []


def test_on_a_linear_template_the_part_beyond_the_end_becomes_tail(pbr322: str) -> None:
    template = pbr322[:500]
    primer = "GATC" + template[:20]
    (site,) = find_binding_sites(template, primer)
    assert site.tail == "GATC"
    assert site.location == Location.simple(0, 20)
    reverse = reverse_complement(template[-20:]) + ""
    (site,) = find_binding_sites(template, "CCCC" + reverse)
    assert site.location == Location.simple(480, 500, Strand.REVERSE)
    assert site.three_prime_end == 480
    assert site.tail == "CCCC"


def test_degenerate_primer_codes_bind_any_of_their_bases(pbr322: str) -> None:
    primer = list(pbr322[85:105])
    primer[0] = {"A": "R", "G": "R", "C": "Y", "T": "Y"}[primer[0]]
    primer[-1] = "N"
    (site,) = find_binding_sites(pbr322, "".join(primer), circular=True)
    assert site.mismatches == ()
    assert site.location == Location.simple(85, 105)
    assert site.annealed_tm() is None


def test_an_unknown_template_base_does_not_pair() -> None:
    template = "ACGT" * 5 + "GATTACAGATTACAGATTACAGG" + "TTTT" * 5
    primer = "GATTACAGATTACAGATTACAGG"
    assert len(find_binding_sites(template, primer)) == 1
    masked = template[:-25] + "N" + template[-24:]  # the primer's 3' base
    assert find_binding_sites(masked, primer) == []


def test_perfect_sites_agree_with_the_pattern_search() -> None:
    rng = random.Random(461)
    for _ in range(60):
        unit = "".join(rng.choice("ACGT") for _ in range(rng.randint(200, 600)))
        # Repeats and an inverted copy give several sites per primer.
        template = unit + reverse_complement(unit[50:150]) + unit[:120]
        circular = rng.random() < 0.5
        start = rng.randrange(len(template))
        length = rng.randint(18, 30)
        doubled = template + template
        primer = doubled[start : start + length]
        if not circular and start + length > len(template):
            primer = template[start - length : start]
        expected = find_matches(template, primer, circular=circular)
        sites = [s for s in find_binding_sites(template, primer, circular=circular) if s.is_perfect]
        assert sorted(s.location.to_insdc() for s in sites) == sorted(
            m.location.to_insdc() for m in expected
        )


def test_binding_rules_refuse_nonsense() -> None:
    with pytest.raises(ValueError):
        BindingRules(three_prime_matches=0)
    with pytest.raises(ValueError):
        BindingRules(three_prime_matches=15, min_annealed=12)
    with pytest.raises(ValueError):
        BindingRules(max_mismatches=-1)


# --- Design ---------------------------------------------------------------------------


def _check_pair(template: str, pair, circular: bool) -> None:
    from core.model import SequenceRecord, Topology

    record = SequenceRecord("t", template, Topology.CIRCULAR if circular else Topology.LINEAR)
    assert record.extract(pair.forward.location) == pair.forward.sequence
    assert record.extract(pair.reverse.location) == pair.reverse.sequence
    assert pair.product.length == pair.product_size
    # The Tm primer3 aims for is the one this module shows.
    assert pair.forward.tm == pytest.approx(melting_temperature(pair.forward.sequence), abs=0.01)
    assert pair.reverse.tm == pytest.approx(melting_temperature(pair.reverse.sequence), abs=0.01)
    # The product runs from the 5' end of one primer to the 5' end of the other.
    product = record.extract(pair.product)
    assert product.startswith(pair.forward.sequence)
    assert product.endswith(reverse_complement(pair.reverse.sequence))


def test_designed_primers_flank_the_region(pbr322: str) -> None:
    settings = DesignSettings()
    result = design_pcr_primers(pbr322, 1000, 1500, settings=settings)
    assert len(result.pairs) == settings.pairs
    assert result.explanation
    for pair in result.pairs:
        _check_pair(pbr322, pair, circular=False)
        assert pair.forward.location.end <= 1000
        assert pair.reverse.location.start >= 1500
        assert settings.min_tm <= pair.forward.tm <= settings.max_tm
        assert settings.min_length <= len(pair.forward.sequence) <= settings.max_length
        assert pair.product_size <= 500 + 2 * settings.flank
    penalties = [pair.penalty for pair in result.pairs]
    assert penalties == sorted(penalties)


def test_designed_primers_bind_where_they_were_designed(pbr322: str) -> None:
    pair = design_pcr_primers(pbr322, 1000, 1500).pairs[0]
    forward = find_binding_sites(pbr322, pair.forward.sequence, circular=True)
    reverse = find_binding_sites(pbr322, pair.reverse.sequence, circular=True)
    assert pair.forward.location in [s.location for s in forward]
    assert pair.reverse.location in [s.location for s in reverse]


def test_design_across_the_origin_of_a_ring(pbr322: str) -> None:
    length = len(pbr322)
    result = design_pcr_primers(pbr322, length - 100, 100, circular=True)
    assert result.pairs
    for pair in result.pairs:
        _check_pair(pbr322, pair, circular=True)
        assert pair.product.is_compound  # the product runs across the origin


def test_exact_ends_put_the_primers_on_the_ends_of_the_region(pbr322: str) -> None:
    # tet, 86..1276: forward primer from the ATG, reverse primer from the stop codon.
    result = design_pcr_primers(pbr322, 85, 1276, exact_ends=True)
    assert result.pairs
    for pair in result.pairs:
        _check_pair(pbr322, pair, circular=False)
        assert pair.forward.location.start == 85
        assert pair.reverse.location.end == 1276
        assert pair.product_size == 1191
    assert pair.forward.sequence.startswith("ATG")
    # Primers at fixed places may break the rules; they come with what they break.
    best = result.pairs[0]
    for primer in (best.forward, best.reverse):
        if not DesignSettings().min_tm <= primer.tm <= DesignSettings().max_tm:
            assert primer.problems


def test_design_reports_why_nothing_was_found() -> None:
    template = "AT" * 400
    result = design_pcr_primers(template, 300, 500)
    assert result.pairs == ()
    assert any("Forward" in line for line in result.explanation)


@pytest.mark.parametrize(
    ("start", "end", "circular"),
    [(-1, 100, False), (100, 100, False), (200, 100, False), (0, 5000, False)],
)
def test_design_refuses_regions_that_are_not_there(
    pbr322: str, start: int, end: int, circular: bool
) -> None:
    with pytest.raises(ValueError):
        design_pcr_primers(pbr322, start, end, circular=circular)


def test_design_settings_refuse_nonsense() -> None:
    with pytest.raises(ValueError):
        DesignSettings(min_length=25, opt_length=20)
    with pytest.raises(ValueError):
        DesignSettings(min_tm=65)
    with pytest.raises(ValueError):
        DesignSettings(pairs=0)


def test_the_search_stops_after_the_limit() -> None:
    template = "ACGT" * 2000
    sites = find_binding_sites(template, "N" * 20, limit=50)
    assert len(sites) == 51


def test_a_site_becomes_a_primer_bind_feature(pbr322: str) -> None:
    from core.analysis.primer import binding_feature

    primer = list("TTTTGGATCC" + pbr322[85:115])
    primer[18] = "A" if primer[18] != "A" else "C"
    (site,) = find_binding_sites(pbr322, "".join(primer), circular=True)
    feature = binding_feature("tet-F", site)
    assert feature.type == "primer_bind"
    assert feature.location == site.location
    assert feature.label == "tet-F"
    tail = "".join(primer)[:10]
    assert feature.qualifier_values("note") == (
        f"5'-{tail.lower()}{''.join(primer)[10:]}-3'",
        "mismatches at primer positions 19",
    )


def test_primer_lists_are_fasta(tmp_path: Path) -> None:
    from core.io.primers import read_primer_list, write_primer_list
    from core.model import Primer

    path = tmp_path / "list" / "Primers.fasta"
    assert read_primer_list(path).primers == ()
    primers = [Primer("M13-fwd", "GTAAAACGACGGCCAGT", "universal"), Primer("long", "ACGT" * 30)]
    write_primer_list(path, primers)
    text = path.read_text(encoding="utf-8")
    assert text.startswith(">M13-fwd universal\nGTAAAACGACGGCCAGT\n>long\n")
    assert max(len(line) for line in text.splitlines()) == 70
    assert read_primer_list(path).primers == tuple(primers)


def test_primer_lists_leave_out_what_is_not_a_primer(tmp_path: Path) -> None:
    from core.io.primers import read_primer_list

    path = tmp_path / "Primers.fasta"
    path.write_text(
        "stray\n>ok first\nacgt acgt\nACGT\n>bad\nACGTXX\n>empty\n>rna\nACGU\n>\nACGT\n",
        encoding="utf-8",
    )
    result = read_primer_list(path)
    assert [(p.name, p.sequence, p.description) for p in result.primers] == [
        ("ok", "ACGTACGTACGT", "first")
    ]
    assert len(result.warnings) == 5


def test_many_primers_at_once_give_the_same_sites_as_one_at_a_time() -> None:
    from core.analysis.primer import find_all_binding_sites

    rng = random.Random(77)
    unit = "".join(rng.choice("ACGT") for _ in range(3000))
    template = unit + reverse_complement(unit[100:400]) + unit[2900:] + unit[:50]
    primers = []
    for _ in range(40):
        start = rng.randrange(len(template) - 40)
        primer = list(template[start : start + rng.randint(18, 35)])
        if rng.random() < 0.3:
            primer[rng.randrange(len(primer) - 12)] = rng.choice("ACGTRYN")
        if rng.random() < 0.3:
            primer = list("GGATCC") + primer
        if rng.random() < 0.5:
            primer = list(reverse_complement("".join(primer)))
        primers.append("".join(primer))
    primers.append("ACGTNNNNACGTACGTRY")
    for circular in (False, True):
        together = find_all_binding_sites(template, primers, circular=circular)
        for primer, sites in zip(primers, together, strict=True):
            assert sites == find_binding_sites(template, primer, circular=circular)


def test_primer_lists_round_trip_through_csv(tmp_path: Path) -> None:
    from core.io.primers import read_primer_csv, write_primer_csv
    from core.model import Primer

    path = tmp_path / "list" / "Primers.csv"
    primers = [Primer("M13-fwd", "GTAAAACGACGGCCAGT", "universal, 5' of lacZ"), Primer("t", "ACGT")]
    write_primer_csv(path, primers)
    text = path.read_text(encoding="utf-8-sig")
    assert text.splitlines()[0] == "name,sequence,description"
    assert path.read_bytes().startswith(b"\xef\xbb\xbf")  # so Excel reads umlauts
    assert read_primer_csv(path).primers == tuple(primers)


def test_csv_columns_are_found_by_their_header_in_any_order(tmp_path: Path) -> None:
    from core.io.primers import read_primer_csv

    path = tmp_path / "from excel.csv"
    path.write_text("Sequence;Length;NAME\nacgt acgt;8;ok\n\n", encoding="utf-8")
    result = read_primer_csv(path)
    assert [(p.name, p.sequence, p.description) for p in result.primers] == [("ok", "ACGTACGT", "")]
    assert result.warnings == ()


def test_csv_rows_that_are_no_primer_are_left_out_with_a_warning(tmp_path: Path) -> None:
    from core.io.primers import read_primer_csv

    path = tmp_path / "Primers.csv"
    path.write_text(
        "name,sequence,description\n"
        "ok,ACGTACGT,fine\n"
        "empty,,\n"
        "bad,ACGTXX,\n"
        ",ACGTACGT,no name\n"
        "rna,ACGU,\n",
        encoding="utf-8",
    )
    result = read_primer_csv(path)
    assert [p.name for p in result.primers] == ["ok"]
    assert len(result.warnings) == 4
    assert "row 3" in result.warnings[0] and "row 6" in result.warnings[3]


def test_a_csv_without_a_header_row_is_refused(tmp_path: Path) -> None:
    from core.io.primers import read_primer_csv

    path = tmp_path / "Primers.csv"
    path.write_text("M13-fwd,GTAAAACGACGGCCAGT\nM13-rev,CAGGAAACAGCTATGAC\n", encoding="utf-8")
    result = read_primer_csv(path)
    assert result.primers == ()
    assert [warning.code for warning in result.warnings] == ["primers.csv_no_header"]
