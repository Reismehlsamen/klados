"""Dam and Dcm methylation of restriction sites (core/analysis/methylation.py).

Expected results come from REBASE: the statuses in msbuffmoretabs.txt (pinned by
tools/build_methylation_data.py) and, where that file has a gap, the REBASE test records
named in the build script's REVIEWED table (BclI MS#399, DpnII MS#844, DpnI MS#845/846).
Those three were checked against the literature on 2026-11-24:

- BclI: plasmid DNA from a dam+ strain is not cut, from a dam- strain it is (Tao et al.
  2009, Mol. Biol. (Mosk) 43, 542-546, PMID 19548540).
- DpnII cuts GATC only when it is not methylated, DpnI only Gm6ATC (Lacks et al. 1986,
  doi:10.1016/0092-8674(86)90698-7); plasmids that carry the DpnII methylase resist DpnII
  (Lacks & Springhorn 1984, doi:10.1128/jb.157.3.934-936.1984).
- DpnI cuts Gm6ATC methylated on both strands much better than hemimethylated, which it
  still cuts at high concentration (Siwek et al. 2012, doi:10.1093/nar/gks428).

Of the enzymes that only cut modified DNA, TagI was sourced on 2026-11-27: it takes 5mC and
5hmC but not g5hmC and cuts in several sequence contexts (Kisiala et al. 2018,
doi:10.1093/nar/gky781). The same source puts its cuts at /RY and RYN/RY sites, so the
REBASE cut (ACGT, blunt) that Klados draws stays unproven. Its requirement stays
unmodelled, so no prediction follows from it.
BmeDI, EcoO157SI, Pfl8569I and YkrI are still unsourced and their notes say so.

The positions of the methylated bases follow from the motifs: Dam methylates the A of
GATC, Dcm the inner C of CCWGG, both on both strands. The textbook case that a plain
overlap test gets wrong: BamHI (GGATCC) contains GATC but is not blocked by Dam.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

from core.analysis import digest, rebase_enzymes
from core.analysis.methylation import (
    Effect,
    MethylatedBase,
    methylases_from,
    methylated_bases,
    rebase_methylation,
)
from core.analysis.restriction import cut_counts, find_cut_sites
from core.model import Strand

BOTH = {"Dam", "Dcm"}
FLANK = "AAAAAAAAAA"


def _enzyme(name: str):
    return rebase_enzymes().get(name)


def _effect(name: str, core: str, methylation=BOTH, *, circular=False) -> Effect:
    """The effect on the one site of ``name`` in ``core`` between plain A flanks."""
    sequence = core if circular else FLANK + core + FLANK
    cuts = find_cut_sites(sequence, [_enzyme(name)], circular=circular, methylation=methylation)
    assert cuts, f"{name} does not cut {sequence}"
    effects = {cut.methylation.effect for cut in cuts}
    assert len(effects) == 1
    return effects.pop()


def test_methylated_bases_lie_where_dam_and_dcm_put_them() -> None:
    # GATC at 2: m6A at top 3 and on the bottom strand opposite top 4.
    assert methylated_bases("AAGATCAA", dcm=False) == [
        MethylatedBase(3, Strand.FORWARD, "Dam"),
        MethylatedBase(4, Strand.REVERSE, "Dam"),
    ]
    # CCAGG at 1: m5C at top 2 and on the bottom strand opposite top 4; outer Cs untouched.
    assert methylated_bases("ACCAGGA", dam=False) == [
        MethylatedBase(2, Strand.FORWARD, "Dcm"),
        MethylatedBase(4, Strand.REVERSE, "Dcm"),
    ]
    # Across the origin of a circle, and never on an ambiguous base.
    # GATC at 6 runs across the origin: m6A at top 7, bottom opposite top 0 (8 mod 8).
    assert [b.position for b in methylated_bases("TCAAAAGA", circular=True)] == [0, 7]
    assert methylated_bases("TCAAAAGA", circular=False) == []
    assert methylated_bases("GANCAA") == []


@pytest.mark.parametrize(
    ("enzyme", "core", "expected"),
    [
        ("XbaI", "TCTAGATC", Effect.BLOCKED),  # GATC overlaps the end of the site
        ("XbaI", "TCTAGAAA", Effect.NONE),
        ("ClaI", "ATCGATC", Effect.BLOCKED),
        ("ClaI", "ATCGATAA", Effect.NONE),
        ("BamHI", "GGATCC", Effect.NONE),  # GATC inside, but BamHI cuts (REBASE Dam:cut)
        ("MboI", "GATC", Effect.BLOCKED),
        ("Sau3AI", "GATC", Effect.NONE),
        ("BclI", "TGATCA", Effect.BLOCKED),  # reviewed: MS#399
        ("DpnII", "GATC", Effect.BLOCKED),  # reviewed: MS#844
        ("EcoRII", "CCAGG", Effect.BLOCKED),
        ("PspGI", "CCTGG", Effect.BLOCKED),
        ("BstNI", "CCAGG", Effect.NONE),
        ("StuI", "AGGCCTGG", Effect.BLOCKED),
        ("ApaI", "GGGCCCAGG", Effect.MAY_BE_BLOCKED),  # REBASE: some blocked
        ("KpnI", "GGTACCAGG", Effect.NONE),
        ("Acc65I", "GGTACCAGG", Effect.MAY_BE_BLOCKED),
    ],
)
def test_rebase_statuses_decide_when_methylation_lies_in_the_site(
    enzyme: str, core: str, expected: Effect
) -> None:
    assert _effect(enzyme, core) is expected


def test_without_methylation_nothing_is_blocked() -> None:
    assert _effect("XbaI", "TCTAGATC", set()) is Effect.NONE
    assert _effect("XbaI", "TCTAGATC", None) is Effect.NONE
    # Only the methylase that is on counts.
    assert _effect("EcoRII", "CCAGG", {"Dam"}) is Effect.NONE
    assert _effect("MboI", "GATC", {"dcm"}) is Effect.NONE


def test_dpni_cuts_only_dam_methylated_dna() -> None:
    assert _effect("DpnI", "GATC", {"Dam"}) is Effect.NONE  # MS#845
    assert _effect("DpnI", "GATC", set()) is Effect.BLOCKED  # unmethylated, e.g. PCR product
    assert _effect("DpnI", "GATC", None) is Effect.NONE  # methylation not considered


def test_dpni_reason_does_not_rule_out_hemimethylated_dna() -> None:
    # Siwek et al. 2012: at high enzyme concentration DpnI cuts hemimethylated GATC too.
    def reason(methylation) -> str:
        sequence = FLANK + "GATC" + FLANK
        (cut,) = find_cut_sites(sequence, [_enzyme("DpnI")], methylation=methylation)
        return cut.methylation.reason

    assert "both strands" not in reason(set())
    assert "Dam methylation is off" in reason(set())
    assert "needs" not in reason({"Dam"})


def test_methylation_across_the_origin_of_a_circle() -> None:
    # TCTAGA at the end, TC at the start: TCTAGA|TC reads TCTAGATC around the origin.
    ring = "TC" + "A" * 20 + "TCTAGA"
    assert _effect("XbaI", ring, circular=True) is Effect.BLOCKED
    cuts = find_cut_sites(ring, [_enzyme("XbaI")], circular=False, methylation=BOTH)
    assert all(cut.methylation.effect is Effect.NONE for cut in cuts)


def test_blocked_sites_do_not_count_and_do_not_cut() -> None:
    xbai, ecori = _enzyme("XbaI"), _enzyme("EcoRI")
    # One XbaI site blocked (TCTAGATC), one free, and one EcoRI site.
    sequence = FLANK + "TCTAGATC" + FLANK + "TCTAGA" + FLANK + "GAATTC" + FLANK
    cuts = find_cut_sites(sequence, [xbai, ecori], methylation=BOTH)
    assert cut_counts([xbai, ecori], cuts) == {xbai: 1, ecori: 1}
    assert cut_counts([xbai, ecori], find_cut_sites(sequence, [xbai, ecori])) == {
        xbai: 2,
        ecori: 1,
    }
    result = digest(sequence, [xbai, ecori], methylation=BOTH)
    assert len(result.fragments) == 3  # two cuts in a linear molecule
    assert [cut.enzyme.name for cut in result.blocked] == ["XbaI"]
    assert "Dam" in result.blocked[0].methylation.reason
    assert sum(f.length for f in result.fragments) == len(sequence)
    unmethylated = digest(sequence, [xbai, ecori], methylation=set())
    assert len(unmethylated.fragments) == 4 and unmethylated.blocked == ()


def test_golden_gate_enzymes_are_not_affected() -> None:
    # REBASE has no Dam or Dcm entry for them, and no overlap is possible.
    data = rebase_methylation()
    for name in ("BsmBI", "Esp3I", "BbsI", "SapI", "PaqCI"):
        assert data.status(name, "Dam") is None and data.status(name, "Dcm") is None
        assert data.overlap(name, "Dam") == "" and data.overlap(name, "Dcm") == ""


def test_enzymes_for_modified_dna_are_marked_not_modelled() -> None:
    data = rebase_methylation()
    assert "MspJI" in data.needs_modified_dna
    # DpnI is missing from REBASE's file like the others, but it is modelled exactly.
    assert data.requirement("DpnI") == "Dam"


def test_tagi_names_its_source() -> None:
    # Kisiala et al. (2018), doi:10.1093/nar/gky781: TagI belongs to the SRA-HNH family of
    # modification-dependent enzymes, its SRA pockets take 5mC and 5hmC but not g5hmC, and
    # it cuts plasmids methylated by Dcm, M.Fnu4HI or M.HpyCH4IV.
    data = rebase_methylation()
    note = data.needs_modified_dna["TagI"]
    assert "doi:10.1093/nar/gky781" in note and "PMID 30202937" in note
    assert "5-methylcytosine" in note and "glucosyl-5-hydroxymethylcytosine" in note
    assert "to be confirmed" not in note
    # The source backs the need for modified DNA, not the drawn cut: it reports nicks and
    # breaks at /RY and RYN/RY sites, while REBASE gives ACGT cut blunt in the middle.
    assert "/RY and RYN/RY" in note and "the map draws is unproven" in note
    # The source says what TagI needs, not how Klados predicts it: the requirement stays
    # unmodelled, so no Dam or Dcm status and no prediction was gained here.
    assert data.requirement("TagI") is None
    assert data.status("TagI", "Dam") is None and data.status("TagI", "Dcm") is None


@pytest.mark.parametrize("enzyme", ["BmeDI", "EcoO157SI", "Pfl8569I", "YkrI"])
def test_enzymes_without_a_source_say_so(enzyme: str) -> None:
    # A PubMed search on 2026-11-27 found nothing about these four (see the build script).
    # Until a source turns up the note must say it is unproven rather than imply a value.
    data = rebase_methylation()
    note = data.needs_modified_dna[enzyme]
    assert "unproven, no source found (2026-11-27)" in note
    assert data.requirement(enzyme) is None


def test_the_data_name_their_source() -> None:
    data = rebase_methylation()
    assert data.file == "msbuffmoretabs.txt"
    assert data.sha256 == "d195db7fe8104820d9db78e748f621babb0eb72dc81176ccdf1c9c4a0927da18"
    assert "Roberts" in data.citation
    assert data.status("XbaI", "Dam") == "blocked"
    assert "MS#399" in data.note("BclI", "Dam")


@pytest.mark.parametrize(
    ("enzyme", "status", "record", "literature"),
    [
        ("BclI", "blocked", "MS#399", "PMID 19548540"),
        ("DpnII", "blocked", "MS#844", "doi:10.1016/0092-8674(86)90698-7"),
        ("DpnI", "requires", "MS#845", "doi:10.1093/nar/gks428"),
    ],
)
def test_reviewed_entries_name_record_and_literature(
    enzyme: str, status: str, record: str, literature: str
) -> None:
    data = rebase_methylation()
    assert data.status(enzyme, "Dam") == status
    note = data.note(enzyme, "Dam")
    assert record in note and literature in note
    assert "to be confirmed" not in note


def test_the_data_file_holds_the_reviewed_table_of_the_build_script(methylation_tool) -> None:
    data = rebase_methylation()
    table = {(name, m): (status, note) for name, m, status, note in methylation_tool.REVIEWED}
    written = {
        (name, m): (data.status(name, m), note)
        for name, notes in data.reviewed.items()
        for m, note in notes.items()
    }
    assert written == table
    assert dict(data.needs_modified_dna) == methylation_tool.NEEDS_MODIFIED_DNA


def test_unknown_methylases_are_refused() -> None:
    assert methylases_from(["dam", "DCM"]) == frozenset({"Dam", "Dcm"})
    with pytest.raises(ValueError, match="only Dam and Dcm"):
        methylases_from(["CpG"])


def test_the_build_script_reads_rebase_rows() -> None:
    sys.path.insert(0, str(Path(__file__).parent.parent / "tools"))
    try:
        from build_methylation_data import parse_table
    finally:
        sys.path.pop(0)
    text = (
        "enzyme name\tsite\t5'\t3'\tmethylation\ttype\tsuppliers\tbuffers\r\n"
        "XbaI\tTCTAGA\t-5\t-1\tDam:blocked\tII\tN\t1\r\n"
        "TaqII\tGACCGA\t11\t9\t\tII\t\t\r\n"
        "TaqII\t\t5\t3\t\tII\t\t\r\n"
        "ApaI\tGGGCCC\t-1\t-5\tDcm:some blocked,CpG:blocked\tII\tN\t1\r\n"
    )
    rows = parse_table(text)
    assert rows["XbaI"].statuses == {"Dam": "blocked"}
    assert rows["TaqII"].site == "GACCGA" and rows["TaqII"].statuses == {}
    assert rows["ApaI"].statuses == {"Dcm": "some blocked", "CpG": "blocked"}
    with pytest.raises(SystemExit):
        parse_table(text.replace("Dam:blocked", "Dam:sometimes"))
