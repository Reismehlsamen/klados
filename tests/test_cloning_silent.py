"""Silent mutagenesis: a restriction site put in or taken out of a coding stretch.

Expected values and their sources (see tests/reference/README.md, "Silent mutagenesis"):

- The recognition sites are those of REBASE (EcoRI GAATTC, BamHI GGATCC), checked
  themselves in tests/test_restriction.py.
- The genetic code is the standard one: Glu GAA/GAG, Phe TTT/TTC, Lys AAA/AAG, Gly GGN,
  Pro CCN, Trp TGG only. So Glu-Phe can read GAATTC and Lys-Gly cannot, whatever is done
  to it. The constructs below are written out by hand from that.
- Every solution is checked against an independent route: the changed record is built
  with core.model.replace_bases and its CDS translated again
  (core.analysis.translation.translate_feature), and the sites are counted again with
  the cut-site search (core.analysis.restriction.find_cut_sites) rather than with the
  counting inside the module under test.
- pBR322 (NCBI J01749.1) is the real-world case: its single BamHI site (GGATCC at
  375..380) lies inside the tet gene (86..1276), which is why cloning into it kills
  tetracycline resistance. Removing it silently must leave the Tet protein as it is.
- That a change is too wide for a pair of primers is checked the independent way too:
  the primers are designed and measured against LONGEST_STRUCTURE_OLIGO, instead of
  repeating the arithmetic of core.cloning.mutagenesis._carried_by_a_pair.
"""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import pytest

from core.analysis.primer import LONGEST_STRUCTURE_OLIGO, DesignSettings
from core.analysis.restriction import Enzyme, find_cut_sites, rebase_enzymes
from core.analysis.translation import synonymous_codons, translate_feature
from core.cloning.mutagenesis import (
    SilentChange,
    SilentGoal,
    design_mutagenesis_primers,
    silent_changes,
)
from core.io import read_file
from core.model import Feature, Location, Qualifier, SequenceRecord, Strand, replace_bases
from core.model.location import Segment
from core.model.record import Topology

# M  K   E   F   K   G   *
SET = "ATGAAAGAGTTTAAAGGGTAA"
# M  E   F   K   E   F   G   *
REMOVE = "ATGGAATTCAAAGAATTCGGGTAA"
TET = (85, 1276)  # the tet gene, 86..1276 in J01749.1


@pytest.fixture(scope="module")
def enzymes() -> dict[str, Enzyme]:
    return {enzyme.name: enzyme for enzyme in rebase_enzymes().enzymes}


@pytest.fixture(scope="module")
def pbr322(reference_dir: Path) -> SequenceRecord:
    return read_file(reference_dir / "pBR322_J01749.1.gb").records[0]


def _coding(sequence: str, *, reverse: bool = False, name: str = "gene") -> SequenceRecord:
    """A linear record that is one CDS over its whole length."""
    strand = Strand.REVERSE if reverse else Strand.FORWARD
    cds = Feature(
        "CDS",
        Location((Segment(0, len(sequence), strand),)),
        (Qualifier("gene", name),),
    )
    return SequenceRecord("test", sequence, Topology.LINEAR, features=(cds,))


def _applied(record: SequenceRecord, change: SilentChange) -> SequenceRecord:
    return replace_bases(record, change.start, change.end, change.replacement)


def _protein(record: SequenceRecord) -> str:
    cds = next(feature for feature in record.features if feature.type == "CDS")
    return translate_feature(record, cds).protein


def _sites(record: SequenceRecord, enzyme: Enzyme) -> list[int]:
    """Where the enzyme's site starts in the record, from the cut-site search."""
    cuts = find_cut_sites(record.sequence, [enzyme], circular=record.is_circular)
    return sorted({cut.site_start for cut in cuts})


# --- the genetic code ------------------------------------------------------------------


def test_synonymous_codons_are_the_standard_code() -> None:
    groups = synonymous_codons()
    assert groups["GAG"] == ("GAA", "GAG")  # Glu
    assert groups["TTT"] == ("TTT", "TTC")  # Phe
    assert groups["ATG"] == ("ATG",)  # Met, the only one
    assert groups["TGG"] == ("TGG",)  # Trp, the only one
    assert set(groups["TAA"]) == {"TAA", "TAG", "TGA"}  # the stops read alike
    assert len(groups["CTG"]) == 6  # Leu
    assert set(groups) == {
        codon
        for first in "ACGT"
        for second in "ACGT"
        for third in "ACGT"
        if (codon := first + second + third)
    }


# --- putting a site in -----------------------------------------------------------------


def test_adds_a_site_by_hand(enzymes) -> None:
    # GAG TTT (Glu Phe) at 7..12 becomes GAA TTC, which reads GAATTC: two bases change,
    # and only the last four of them differ, so that is the whole change.
    record = _coding(SET)
    changes = silent_changes(record, 6, 12, enzymes["EcoRI"], SilentGoal.ADD)
    assert changes == [SilentChange(8, 12, "ATTC", 2)]
    changed = _applied(record, changes[0])
    assert changed.sequence == "ATGAAAGAATTCAAAGGGTAA"
    assert _protein(changed) == _protein(record) == "MKEFKG*"
    assert _sites(record, enzymes["EcoRI"]) == []
    assert _sites(changed, enzymes["EcoRI"]) == [6]


def test_adds_a_site_in_a_gene_on_the_bottom_strand(enzymes) -> None:
    # The same gene read on the bottom strand: the codons GAG TTT lie at 10..15 of the
    # top strand as AAACTC, and GAATTC reads the same both ways.
    record = _coding("TTACCCTTTAAACTCTTTCAT", reverse=True)  # reverse complement of SET
    assert _protein(record) == "MKEFKG*"
    changes = silent_changes(record, 9, 15, enzymes["EcoRI"], SilentGoal.ADD)
    assert changes == [SilentChange(9, 13, "GAAT", 2)]
    changed = _applied(record, changes[0])
    assert _protein(changed) == "MKEFKG*"
    assert _sites(changed, enzymes["EcoRI"]) == [9]


def test_refuses_a_site_the_code_cannot_write(enzymes) -> None:
    # AAA GGG is Lys Gly: no synonym of either begins GAA, so GAATTC cannot be written
    # here, and the flanking bases do not help.
    record = _coding(SET)
    with pytest.raises(ValueError) as error:
        silent_changes(record, 12, 18, enzymes["EcoRI"], SilentGoal.ADD)
    assert error.value.args[0].code == "silent.cannot_add"


def test_refuses_to_add_a_site_that_is_there(enzymes) -> None:
    record = _coding(REMOVE)
    with pytest.raises(ValueError) as error:
        silent_changes(record, 3, 9, enzymes["EcoRI"], SilentGoal.ADD)
    assert error.value.args[0].code == "silent.already_there"


# --- taking a site out -----------------------------------------------------------------


def test_removes_every_site_of_the_stretch(enzymes) -> None:
    # Two EcoRI sites, at 4..9 and 13..18, each over two codons (Glu Phe). Each site can
    # be broken in its first codon (GAA -> GAG) or in its second (TTC -> TTT), so there
    # are two by two ways, each of two base changes.
    record = _coding(REMOVE)
    assert _sites(record, enzymes["EcoRI"]) == [3, 12]
    changes = silent_changes(record, 3, 18, enzymes["EcoRI"], SilentGoal.REMOVE)
    assert len(changes) == 4
    assert {change.changes for change in changes} == {2}
    assert [change.start for change in changes] == [5, 5, 8, 8]
    for change in changes:
        changed = _applied(record, change)
        assert _protein(changed) == _protein(record) == "MEFKEFG*"
        assert _sites(changed, enzymes["EcoRI"]) == []


def test_removes_only_the_sites_of_the_stretch(enzymes) -> None:
    # Only the first site is selected; the second one is none of its business.
    record = _coding(REMOVE)
    changes = silent_changes(record, 3, 9, enzymes["EcoRI"], SilentGoal.REMOVE)
    assert {change.changes for change in changes} == {1}
    for change in changes:
        changed = _applied(record, change)
        assert _protein(changed) == "MEFKEFG*"
        assert _sites(changed, enzymes["EcoRI"]) == [12]


def test_refuses_to_remove_a_site_that_is_not_there(enzymes) -> None:
    record = _coding(SET)
    with pytest.raises(ValueError) as error:
        silent_changes(record, 6, 12, enzymes["EcoRI"], SilentGoal.REMOVE)
    assert error.value.args[0].code == "silent.not_there"


def test_refuses_to_remove_a_site_the_code_holds_fast(enzymes) -> None:
    # MscI reads TGGCCA, which is Trp Pro. Over both codons the proline gives three ways
    # out (CCT, CCC, CCG); over the tryptophan alone the site reaches out of the stretch,
    # and Trp has no second codon, so nothing can be done to it.
    record = _coding("ATGTGGCCATGGCCAAAATAA")
    assert _protein(record) == "MWPWPK*"
    changes = silent_changes(record, 3, 9, enzymes["MscI"], SilentGoal.REMOVE)
    assert [change.changes for change in changes] == [1, 1, 1]
    with pytest.raises(ValueError) as error:
        silent_changes(record, 3, 6, enzymes["MscI"], SilentGoal.REMOVE)
    assert error.value.args[0].code == "silent.cannot_remove"


# --- sites too far apart for one pair of primers ---------------------------------------

# A plasmid with two EcoRI sites a set number of codons apart, worked out by hand:
# FILLER carries no EcoRI site, so with 96 bases of padding the first site starts at
# 3 + 96 = 99 and the second at 99 + 6 + spacer. Either site breaks in its first codon
# (GAA -> GAG, the third base of the site) or its second (TTC -> TTT, the sixth), so the
# four ways out of both start at 101 or 104 and end after 167 + spacer or 170 + spacer.
FILLER = "GCTACCGTTCAG"  # Ala Thr Val Gln


def _two_sites(spacer_codons: int) -> SequenceRecord:
    """A circular gene with two EcoRI sites, padded so primers have room to anneal."""
    pad = FILLER * 8  # 96 bases either side, far more than an annealed part needs
    spacer = (FILLER * 10)[: 3 * spacer_codons]
    bases = "ATG" + pad + "GAATTC" + spacer + "GAATTC" + pad + "TAA"
    return replace(_coding(bases), topology=Topology.CIRCULAR)


def test_removes_two_sites_a_pair_of_primers_can_reach(enzymes) -> None:
    # 60 bases apart: of the four ways out only 104..168 spans few enough bases (64) for
    # a pair of primers; 101..168 and 104..171 span 67 and 101..171 spans 70.
    record = _two_sites(20)
    assert _sites(record, enzymes["EcoRI"]) == [99, 165]
    changes = silent_changes(record, 0, len(record.sequence), enzymes["EcoRI"], SilentGoal.REMOVE)
    assert [(change.start, change.end, change.changes) for change in changes] == [(104, 168, 2)]
    changed = _applied(record, changes[0])
    assert _protein(changed) == _protein(record)
    assert _sites(changed, enzymes["EcoRI"]) == []
    # The independent route: design the primers and measure them, rather than trust the
    # arithmetic in the module under test. Empty structures mean primer3 was handed an
    # oligo it could not fold, which is what a change too long for a pair gives.
    pair = design_mutagenesis_primers(
        record.sequence, changes[0].start, changes[0].end, changes[0].replacement
    ).pair
    for primer in (pair.forward, pair.reverse):
        assert len(primer.sequence) <= LONGEST_STRUCTURE_OLIGO
        assert primer.structures


def test_refuses_two_sites_no_pair_of_primers_can_reach(enzymes) -> None:
    # Three bases further apart, so the shortest way out spans 67 bases: its longer half
    # (34) plus an annealed part of up to max_length (27) is 61, one more than the
    # longest oligo primer3 folds.
    record = _two_sites(21)
    assert _sites(record, enzymes["EcoRI"]) == [99, 168]
    with pytest.raises(ValueError) as error:
        silent_changes(record, 0, len(record.sequence), enzymes["EcoRI"], SilentGoal.REMOVE)
    assert error.value.args[0].code == "silent.too_far_apart"
    # Shorter annealed parts leave room for the same change, so it is the pair that
    # decides, not the stretch.
    changes = silent_changes(
        record,
        0,
        len(record.sequence),
        enzymes["EcoRI"],
        SilentGoal.REMOVE,
        settings=DesignSettings(max_length=20),
    )
    assert min(change.end - change.start for change in changes) == 67


# --- the reading frame -----------------------------------------------------------------


def test_refuses_a_stretch_outside_a_cds(enzymes) -> None:
    record = SequenceRecord("plain", SET, Topology.LINEAR)
    with pytest.raises(ValueError) as error:
        silent_changes(record, 6, 12, enzymes["EcoRI"], SilentGoal.ADD)
    assert error.value.args[0].code == "silent.no_cds"


def test_refuses_a_stretch_that_reaches_past_the_cds(enzymes) -> None:
    # The CDS is 4..21; the stretch starts one base in front of it.
    cds = Feature("CDS", Location.simple(3, 21))
    record = SequenceRecord("part", SET, Topology.LINEAR, features=(cds,))
    with pytest.raises(ValueError) as error:
        silent_changes(record, 2, 9, enzymes["EcoRI"], SilentGoal.ADD)
    assert error.value.args[0].code == "silent.cds_edge"


def test_refuses_a_stretch_in_two_reading_frames(enzymes) -> None:
    other = Feature("CDS", Location.simple(1, 19))
    record = _coding(SET)
    record = SequenceRecord(
        record.name, record.sequence, Topology.LINEAR, features=(*record.features, other)
    )
    with pytest.raises(ValueError) as error:
        silent_changes(record, 6, 12, enzymes["EcoRI"], SilentGoal.ADD)
    assert error.value.args[0].code == "silent.several_cds"


def test_refuses_when_the_codons_reach_into_a_second_cds(enzymes) -> None:
    # The stretch 8..11 stops in front of the second CDS, but the codons it touches are
    # 7..12 and reach one base into it, where a change would not be silent.
    other = Feature("CDS", Location.simple(11, 21))
    record = _coding(SET)
    record = SequenceRecord(
        record.name, record.sequence, Topology.LINEAR, features=(*record.features, other)
    )
    with pytest.raises(ValueError) as error:
        silent_changes(record, 7, 11, enzymes["EcoRI"], SilentGoal.ADD)
    assert error.value.args[0].code == "silent.several_cds"


def test_keeps_the_start_codon(enzymes) -> None:
    # NdeI CATATG over the start codon: the change would have to touch ATG, and Met has
    # no second codon.
    record = _coding("ATGCATATGAAATAA")
    with pytest.raises(ValueError) as error:
        silent_changes(record, 6, 9, enzymes["NdeI"], SilentGoal.REMOVE)
    assert error.value.args[0].code == "silent.cannot_remove"


def test_follows_codon_start(enzymes) -> None:
    # /codon_start=2: the first base is not part of a codon, so the codons GAG TTT lie
    # one base further along than in SET.
    cds = Feature("CDS", Location.simple(0, 22), (Qualifier("codon_start", "2"),))
    record = SequenceRecord("shifted", "C" + SET, Topology.LINEAR, features=(cds,))
    assert _protein(record) == "MKEFKG*"
    changes = silent_changes(record, 7, 13, enzymes["EcoRI"], SilentGoal.ADD)
    assert changes == [SilentChange(9, 13, "ATTC", 2)]
    assert _protein(_applied(record, changes[0])) == "MKEFKG*"


# --- pBR322: a site taken out of the tet gene -------------------------------------------


def test_removes_the_bamhi_site_of_pbr322(enzymes, pbr322: SequenceRecord) -> None:
    bamhi = enzymes["BamHI"]
    assert _sites(pbr322, bamhi) == [374]  # GGATCC at 375..380, inside tet
    tet = next(
        feature
        for feature in pbr322.features
        if feature.type == "CDS" and feature.location.segments[0].start == TET[0]
    )
    protein = translate_feature(pbr322, tet).protein
    changes = silent_changes(pbr322, 374, 380, bamhi, SilentGoal.REMOVE)
    assert changes[0].changes == 1  # one base is enough, and the cheapest comes first
    assert [change.changes for change in changes] == sorted(change.changes for change in changes)
    for change in changes:
        changed = replace_bases(pbr322, change.start, change.end, change.replacement)
        assert translate_feature(changed, tet).protein == protein
        assert _sites(changed, bamhi) == []


def test_primers_for_a_silent_change(enzymes, pbr322: SequenceRecord) -> None:
    change = silent_changes(pbr322, 374, 380, enzymes["BamHI"], SilentGoal.REMOVE)[0]
    design = design_mutagenesis_primers(
        pbr322.sequence, change.start, change.end, change.replacement, circular=True
    )
    assert (
        design.result
        == replace_bases(pbr322, change.start, change.end, change.replacement).sequence
    )
    assert len(design.result) == len(pbr322)
