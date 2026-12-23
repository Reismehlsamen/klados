"""Searching proteins of a library on the level of the protein (core/annotation/protein).

Expected values come from construction: the tests back-translate a library protein with
random codons, place the copy at a known position (either strand, across the origin) with
a known number of changed residues, and check that exactly that is found. The standard
protein library (Swiss-Prot) is cross-checked against the CDS of the standard DNA library,
which come from other submitters (GenBank).
"""

from __future__ import annotations

import random

import pytest

pytest.importorskip("pyopal")

from Bio.Data import CodonTable

from core.annotation import annotate, standard_library
from core.annotation.library import LibraryError
from core.annotation.protein import (
    ProteinEntry,
    ProteinLibrary,
    detect_proteins,
    library_from_json,
    standard_proteins,
)
from core.model import (
    Feature,
    Location,
    Segment,
    SequenceRecord,
    Strand,
    Topology,
    reverse_complement,
)

_CODONS: dict[str, list[str]] = {}
for _codon, _residue in CodonTable.standard_dna_table.forward_table.items():
    _CODONS.setdefault(_residue, []).append(_codon)


def _random(length: int, seed: int) -> str:
    generator = random.Random(seed)
    return "".join(generator.choice("ACGT") for _ in range(length))


def _back_translate(protein: str, seed: int) -> str:
    generator = random.Random(seed)
    return "".join(generator.choice(_CODONS[residue]) for residue in protein)


def _entry(name: str) -> ProteinEntry:
    return next(e for e in standard_proteins().entries if e.name == name)


def _detect(sequence: str, *entries: ProteinEntry, circular: bool = True, **kwargs):
    record = SequenceRecord("target", sequence, Topology.CIRCULAR if circular else Topology.LINEAR)
    return detect_proteins(record, [ProteinLibrary("Test", entries)], **kwargs)


GFP = _entry("GFP")
FLANK = _random(1500, seed=7)


def test_codon_changed_copy_is_found_on_the_top_strand():
    gene = _back_translate(GFP.sequence, seed=1)
    hits = _detect(FLANK + gene + FLANK, GFP)
    assert len(hits) == 1
    assert hits[0].location == Location.simple(1500, 1500 + 3 * len(GFP))
    assert hits[0].identity == 1.0
    assert hits[0].coverage == 1.0
    assert hits[0].is_exact


def test_copy_on_the_bottom_strand():
    gene = reverse_complement(_back_translate(GFP.sequence, seed=2))
    (hit,) = _detect(FLANK + gene + FLANK, GFP)
    assert hit.location == Location.simple(1500, 1500 + 3 * len(GFP)).on_strand(Strand.REVERSE)
    assert hit.identity == 1.0


def test_copy_across_the_origin_only_on_a_circle():
    gene = _back_translate(GFP.sequence, seed=3)
    cut = 300  # bases of the gene that end up at the start of the sequence
    sequence = gene[cut:] + FLANK + gene[:cut]
    total = len(sequence)
    (hit,) = _detect(sequence, GFP)
    assert hit.location == Location((Segment(total - cut, total), Segment(0, len(gene) - cut)))
    assert hit.identity == 1.0
    # on a linear molecule the two halves are no copy
    assert _detect(sequence, GFP, circular=False) == []


def test_substituted_residues_lower_the_identity():
    generator = random.Random(4)
    protein = list(GFP.sequence)
    positions = list(range(10, 230, 44))  # five residues, none next to another
    for position in positions:
        protein[position] = generator.choice(
            [r for r in "ACDEFGHIKLMNPQRSTVWY" if r != protein[position]]
        )
    gene = _back_translate("".join(protein), seed=5)
    (hit,) = _detect(FLANK + gene + FLANK, GFP)
    assert hit.identity == pytest.approx((len(GFP) - len(positions)) / len(GFP))
    assert hit.coverage == 1.0
    feature = hit.to_feature()
    assert "protein level" in feature.qualifier("note")


def test_a_shorter_copy_needs_a_lower_minimum_coverage():
    gene = _back_translate(GFP.sequence[: int(0.8 * len(GFP))], seed=6)
    sequence = FLANK + gene + FLANK
    assert _detect(sequence, GFP) == []
    (hit,) = _detect(sequence, GFP, min_coverage=0.75)
    # A partial hit may run a few residues past the true end where the neighbouring
    # sequence happens to resemble the entry, so only the lower bounds are fixed.
    assert hit.location.start == 1500
    assert hit.location.end >= 1500 + len(gene)
    assert hit.coverage >= 0.8
    assert hit.identity >= 0.9


def test_two_copies_in_the_same_frame_are_both_found():
    first = _back_translate(GFP.sequence, seed=8)
    second = _back_translate(GFP.sequence, seed=9)
    sequence = FLANK + first + "TAA" + second + FLANK
    hits = _detect(sequence, GFP)
    assert [hit.location.start for hit in hits] == [1500, 1500 + len(first) + 3]


def test_random_dna_gives_no_hits():
    sequence = _random(100_000, seed=10)
    assert (
        detect_proteins(SequenceRecord("r", sequence, Topology.CIRCULAR), [standard_proteins()])
        == []
    )


def test_annotating_adds_a_cds_and_marks_what_is_annotated_already():
    gene = _back_translate(GFP.sequence, seed=11)
    record = SequenceRecord("r", FLANK + gene + FLANK, Topology.CIRCULAR)
    hits = detect_proteins(record, [ProteinLibrary("Test", (GFP,))])
    assert not hits[0].already_annotated
    annotated = annotate(record, hits)
    (feature,) = annotated.features
    assert (feature.type, feature.label) == ("CDS", "GFP")
    again = detect_proteins(annotated, [ProteinLibrary("Test", (GFP,))])
    assert again[0].already_annotated
    other = SequenceRecord(
        "r", record.sequence, Topology.CIRCULAR, features=(Feature("gene", hits[0].location),)
    )
    assert detect_proteins(other, [ProteinLibrary("Test", (GFP,))])[0].already_annotated


# Name in the standard DNA library -> name in the standard protein library. Where the
# protein comes from Swiss-Prot, the two are an independent cross-check of each other; for
# the engineered fluorescent proteins both levels come from the same deposit of their
# authors, so there the test only keeps the two libraries in step.
_COUNTERPARTS = {
    "AmpR": "AmpR",
    "KanR (Tn903)": "KanR (Tn903)",
    "NeoR/KanR": "NeoR/KanR",
    "CmR": "CmR",
    "lacI": "lacI",
    "luc": "luc",
    "GFP": "GFP",
    "DsRed": "DsRed",
    "TcR": "TcR",
    "HygR": "HygR",
    "PuroR": "PuroR",
    "BleoR/ZeoR": "BleoR/ZeoR",
    "BlastR": "BlastR",
    "GST": "GST",
    "araC": "araC",
    "EGFP": "EGFP",
    "mRFP1": "mRFP1",
    "mCherry": "mCherry",
    "mOrange": "mOrange",
    "tdTomato": "tdTomato",
    "mTurquoise2": "mTurquoise2",
    "mNeonGreen": "mNeonGreen",
    "mKate2": "mKate2",
    "mScarlet": "mScarlet",
}


@pytest.mark.parametrize(("dna_name", "protein_name"), _COUNTERPARTS.items())
def test_standard_protein_finds_the_standard_dna_cds(dna_name, protein_name):
    dna = next(e for e in standard_library().entries if e.name == dna_name)
    protein = _entry(protein_name)
    record = SequenceRecord("r", FLANK + dna.sequence + FLANK, Topology.CIRCULAR)
    hits = detect_proteins(record, [ProteinLibrary("Test", (protein,))])
    assert len(hits) == 1, f"{dna_name}: {[(h.identity, h.coverage) for h in hits]}"
    hit = hits[0]
    expected = Location.simple(1500, 1500 + len(dna.sequence))
    shared = min(hit.location.end, expected.end) - max(hit.location.start, expected.start)
    # Swiss-Prot has no stop codon and may differ in the first residues; the copy is the
    # same gene, so the hit lies inside the CDS and covers nearly all of it.
    assert shared == hit.location.length
    assert hit.location.length >= 0.9 * (len(dna.sequence) - 3)
    assert hit.location.strand == Strand.FORWARD
    assert hit.identity >= 0.9


def test_standard_proteins_carry_their_source():
    library = standard_proteins()
    assert len(library.entries) == 34
    assert "CC BY 4.0" in library.attribution
    assert all(e.source.startswith(("UniProtKB/Swiss-Prot ", "GenBank ")) for e in library.entries)


def test_invalid_input_is_refused():
    record = SequenceRecord("r", FLANK, Topology.CIRCULAR)
    library = ProteinLibrary("Test", (GFP,))
    with pytest.raises(ValueError, match="identity"):
        detect_proteins(record, [library], min_identity=0.5)
    with pytest.raises(ValueError, match="coverage"):
        detect_proteins(record, [library], min_coverage=0)
    with pytest.raises(LibraryError, match="at least"):
        ProteinEntry("short", "MKV")
    with pytest.raises(LibraryError, match="not a protein"):
        ProteinEntry("stop", "M" * 40 + "*")
    with pytest.raises(LibraryError, match="klados-protein-library"):
        library_from_json('{"format": "other", "version": 1}', "test")
