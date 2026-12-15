"""Genes translated in their own reading frame, against proteins computed another way."""

from __future__ import annotations

import random
from dataclasses import replace
from pathlib import Path

import pytest

from core.analysis.gene_lines import gene_lines
from core.analysis.orf import find_orfs
from core.analysis.translation import FRAMES, translate_feature, translate_frame
from core.io import read_file
from core.model import (
    Feature,
    Location,
    Qualifier,
    Segment,
    SequenceRecord,
    Strand,
    Topology,
    reverse_complement,
)

REFERENCE = Path(__file__).parent / "reference"
PROTEIN = "ATGGCTGAAAAACGTTGGCATTTCCCGTAA"  # M A E K R W H F P *


def record(sequence: str, *features: Feature, circular: bool = False) -> SequenceRecord:
    topology = Topology.CIRCULAR if circular else Topology.LINEAR
    return SequenceRecord("test", sequence, topology=topology, features=features)


def cds(start: int, end: int, strand: Strand = Strand.FORWARD, **qualifiers: str) -> Feature:
    values = tuple(Qualifier(name, value) for name, value in qualifiers.items())
    return Feature("CDS", Location.simple(start, end, strand), values)


def text(line, length: int) -> str:
    return "".join(residue for _, residue in line.residues_between(0, length))


def test_forward_and_reverse_genes_share_a_line_in_their_own_frames() -> None:
    sequence = "CC" + PROTEIN + "CCCCC" + reverse_complement(PROTEIN) + "T"
    made = record(sequence, cds(2, 32), cds(37, 67, Strand.REVERSE))
    (line,) = gene_lines(made, ())
    assert text(line, len(sequence)) == "MAEKRWHFP*" + "*PFHWRKEAM"
    assert line.residues_between(0, 9) == [(3, "M"), (6, "A")]
    assert line.frames_between(0, 35) == (3,)
    assert line.frames_between(37, 68) == (-2,)
    assert line.frames_between(32, 37) == ()


@pytest.mark.parametrize("frame", FRAMES)
def test_residues_stand_where_the_frame_puts_them(frame: int) -> None:
    """The existing translation of a whole frame is the second opinion."""
    sequence = "".join(random.Random(7).choices("ACGT", k=301))
    whole = translate_frame(sequence, frame)
    offset, strand = abs(frame) - 1, Strand.FORWARD if frame > 0 else Strand.REVERSE
    span = (offset, 301) if frame > 0 else (0, 301 - offset)
    feature = Feature("CDS", Location.simple(*span, strand), ())
    (line,) = gene_lines(record(sequence, feature), ())
    inner = slice(1, None) if frame > 0 else slice(None, -1)  # the first may be read as M
    assert line.residues_between(0, 301)[inner] == whole.residues_between(0, 301)[inner]
    assert line.frames_between(0, 301) == whole.frames_between(0, 301) == (frame,)


def test_codon_start_and_genetic_code_count() -> None:
    made = record("GG" + PROTEIN[:-3] + "TGA", cds(0, 32, codon_start="3", transl_table="4"))
    (line,) = gene_lines(made, ())
    assert text(line, 32) == "MAEKRWHFPW"
    assert line.frames_between(0, 32) == (3,)


def test_joined_segments_and_the_origin() -> None:
    # An intron of five bases within the third codon.
    spliced = PROTEIN[:7] + "GTAAG" + PROTEIN[7:]
    parts = Location((Segment(0, 7), Segment(12, 35)))
    (line,) = gene_lines(record(spliced, Feature("CDS", parts, ())), ())
    assert text(line, 35) == "MAEKRWHFP*"
    assert line.residues_between(5, 18) == [(12, "E"), (15, "K")]

    # Over the origin of a ring whose length is no multiple of three.
    ring = PROTEIN[10:] + "CC" + PROTEIN[:10]
    over = Location((Segment(22, 32), Segment(0, 20)))
    (line,) = gene_lines(record(ring, Feature("CDS", over, ()), circular=True), ())
    by_position = dict(line.residues_between(0, 32))
    assert [by_position[p] for p in (23, 26, 29, 0, 3, 6, 9, 12, 15, 18)] == list("MAEKRWHFP*")


def test_annotation_wins_over_orfs() -> None:
    sequence = "A" + PROTEIN[:-3] + "TCTTAA" + "CCC"
    orfs = find_orfs(sequence, False, min_codons=10)
    assert len(orfs) == 1
    (alone,) = gene_lines(record(sequence), orfs)
    assert text(alone, len(sequence)) == "MAEKRWHFPS*"
    # the same gene annotated, or the end of it: the ORF does not come on top
    assert gene_lines(record(sequence, cds(1, 34)), orfs) == (alone,)
    (annotated,) = gene_lines(record(sequence, cds(10, 34)), orfs)
    assert text(annotated, len(sequence)) == "KRWHFPS*"
    # a gene on the other strand there
    (other,) = gene_lines(record(sequence, cds(1, 34, Strand.REVERSE)), orfs)
    assert other.frames_between(0, 37) == (-1,)


def test_an_orf_by_chance_makes_no_second_line() -> None:
    # pBR322: an ORF of 112 codons begins in the end of tet; only annotated genes and the
    # ORFs beside them are shown.
    made = read_file(REFERENCE / "pBR322_J01749.1.gb").records[0]
    orfs = find_orfs(made.sequence, True)
    assert any(orf.location.to_insdc() == "1180..1518" for orf in orfs)
    (line,) = gene_lines(made, orfs)
    assert line.frames_between(86, 1276) == (2,)
    assert line.frames_between(3292, 4153) == (-2,)


def test_overlapping_genes_get_lines_of_their_own() -> None:
    sequence = "".join(random.Random(3).choices("ACGT", k=120))
    made = record(sequence, cds(0, 60), cds(55, 115), cds(6, 30))
    lines = gene_lines(made, ())  # the third lies in the first, in its frame
    assert [line.frames_between(0, 120) for line in lines] == [(1,), (2,)]


def test_nothing_to_translate() -> None:
    assert gene_lines(record("ACGT" * 10), ()) == ()
    assert gene_lines(record(""), ()) == ()


@pytest.mark.parametrize("name", ["pUC19_M77789.2.gb", "pBR322_J01749.1.gb"])
def test_plasmids(name: str) -> None:
    """Every annotated CDS and every long ORF taken is read as translated on its own."""
    made = read_file(REFERENCE / name).records[0]
    for features in (made.features, ()):
        orfs = find_orfs(made.sequence, made.is_circular)
        lines = gene_lines(replace(made, features=features), orfs)
        shown = [text(line, len(made)) for line in lines]
        proteins = [translate_feature(made, f).protein for f in features if f.type == "CDS"]
        for protein in proteins:
            assert any(protein in line or protein[::-1] in line for line in shown)
        assert lines
        if not features:
            longest = max(orfs, key=lambda orf: orf.codons).protein
            assert any(longest in line or longest[::-1] in line for line in shown)
