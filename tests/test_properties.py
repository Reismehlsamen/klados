"""Guessing topology and molecule type of records from FASTA and bare sequence text."""

from __future__ import annotations

import dataclasses
from pathlib import Path

import pytest

from core.analysis.properties import (
    MAX_PLASMID_LENGTH,
    MIN_PLASMID_LENGTH,
    guess_properties,
)
from core.io import FileFormat, read_file
from core.model import SequenceRecord, Topology

CIRCULAR, LINEAR = Topology.CIRCULAR, Topology.LINEAR


def _record(length: int, name: str = "construct", description: str = "") -> SequenceRecord:
    """Nothing in the default name hints at a sequencing read (as "seq" would)."""
    return SequenceRecord(name, ("ACGT" * (length // 4 + 1))[:length], description=description)


@pytest.mark.parametrize("name", ["pUC19_L09137.2.gb", "pUC19_M77789.2.gb", "pBR322_J01749.1.gb"])
def test_plasmids_from_genbank_are_recognised_by_their_fasta_header(
    reference_dir: Path, name: str
) -> None:
    """The GenBank files say circular; read as FASTA, with the same name and
    description, the guess says so too."""
    (record,) = read_file(reference_dir / name).records
    assert record.topology is CIRCULAR
    as_fasta = dataclasses.replace(record, topology=LINEAR, features=())
    guess = guess_properties(as_fasta, name.replace(".gb", ".fasta"))
    assert guess.topology is CIRCULAR
    assert guess.topology_sure
    assert guess.sure
    assert "vector" in guess.topology_reason


@pytest.mark.parametrize(
    ("name", "description", "topology", "sure"),
    [
        # A plasmid name in the record name, the description or the file name.
        ("pET-28a", "", CIRCULAR, True),
        ("clone3", "pcDNA3.1 with insert", LINEAR, False),  # plasmid and insert
        ("pGEX-4T-1", "", CIRCULAR, True),
        ("construct", "E. coli plasmid", CIRCULAR, True),
        ("construct", "BAC clone", CIRCULAR, True),
        # Not plasmid names.
        ("p53", "", LINEAR, False),
        ("pre", "", LINEAR, False),
        # Linear pieces.
        ("GFP_PCR", "", LINEAR, True),
        ("construct", "amplicon of gene X", LINEAR, True),
        ("construct", "human cDNA", LINEAR, True),
        ("p53", "cDNA", LINEAR, True),
        # Said outright.
        ("construct", "circular construct", CIRCULAR, True),
        ("pUC19", "linearized with EcoRI", LINEAR, True),
        ("construct", "circular or linear", LINEAR, False),
        # No hint at all, in the size of a plasmid.
        ("construct_7", "", LINEAR, False),
    ],
)
def test_hints_in_the_name(name: str, description: str, topology: Topology, sure: bool) -> None:
    guess = guess_properties(_record(3000, name, description), "export.fasta")
    assert (guess.topology, guess.topology_sure) == (topology, sure)


@pytest.mark.parametrize(
    ("file_name", "found"),
    [
        # Plasmid names as people type file names: in lower case, with separators.
        ("puc19.fasta", "puc19"),
        ("pet-28a_gfp.fa", "pet-28a"),
        ("pacyc184.fa", "pacyc184"),
        ("pcdna3.1_hygro.fa", "pcdna3.1"),
        ("pbluescript_ks.fa", "pbluescript"),
        ("pegfp-n1.fa", "pegfp"),
        ("px330.fa", "px330"),
        ("p15A_backbone.fa", "p15A"),
        ("pET-28a.fa", "pET-28a"),
    ],
)
def test_plasmid_names_in_lower_case(file_name: str, found: str) -> None:
    guess = guess_properties(_record(3000, "unnamed"), file_name)
    assert (guess.topology, guess.topology_sure) == (CIRCULAR, True)
    assert guess.topology_reason == f"the name hints at a plasmid ({found})"


@pytest.mark.parametrize(
    "file_name",
    # Gene symbols are upper case; a family needs its number; plain words do not count.
    ["PRS1.fa", "PET100.fa", "pet.fa", "pre_mix.fa", "p16INK4a.fa", "pgl.fa", "pux1.fa"],
)
def test_words_that_are_no_plasmid_names(file_name: str) -> None:
    guess = guess_properties(_record(3000, "unnamed"), file_name)
    assert not guess.topology_sure


def test_the_file_name_counts(tmp_path: Path) -> None:
    record = _record(3000, "unnamed")
    assert guess_properties(record, "pUC19-mutant.fasta").topology is CIRCULAR
    assert not guess_properties(record, "construct.fasta").topology_sure


def test_the_size_decides_without_a_hint() -> None:
    small = guess_properties(_record(MIN_PLASMID_LENGTH - 1))
    assert (small.topology, small.topology_sure) == (LINEAR, True)
    for length in (MIN_PLASMID_LENGTH, MAX_PLASMID_LENGTH):
        guess = guess_properties(_record(length))
        assert (guess.topology, guess.topology_sure) == (LINEAR, False)
        assert guess.topology_reason == "the size of a plasmid, no hint in the name"
    large = guess_properties(_record(MAX_PLASMID_LENGTH + 1))
    assert (large.topology, large.topology_sure) == (LINEAR, True)
    # A hint outweighs the size: a BAC is large and circular.
    assert guess_properties(_record(150_000, "pBACe3.6")).topology is CIRCULAR
    # Below plasmid size a plasmid name does not make a ring; the word does.
    assert guess_properties(_record(500, "pUC19")).topology is LINEAR
    assert guess_properties(_record(500, "x", "circular")).topology is CIRCULAR


def test_primers_and_reads_are_linear_whatever_their_name() -> None:
    primer = guess_properties(_record(20, "pUC19_fwd"))
    assert (primer.topology, primer.topology_sure, primer.topology_reason) == (
        LINEAR,
        True,
        "a primer",
    )
    read = guess_properties(_record(1500, "pUC19_clone3_M13F"), "pUC19_clone3_M13F.seq")
    assert (read.topology, read.topology_sure, read.topology_reason) == (
        LINEAR,
        True,
        "a sequencing read",
    )


@pytest.mark.parametrize(
    ("bases", "molecule", "sure"),
    [
        ("ACGT", "DNA", True),
        ("ACGU", "RNA", True),
        ("ACGGCAN", "DNA", False),
        ("", "DNA", True),
    ],
)
def test_the_molecule_type(bases: str, molecule: str, sure: bool) -> None:
    rna = "U" in bases
    record = SequenceRecord("x", bases * 10, molecule_type="RNA" if rna else "DNA")
    guess = guess_properties(record)
    assert (guess.molecule_type, guess.molecule_sure) == (molecule, sure)


def test_which_formats_state_the_topology() -> None:
    stating = {fmt for fmt in FileFormat if fmt.states_topology}
    assert stating == {FileFormat.GENBANK, FileFormat.EMBL, FileFormat.SNAPGENE, FileFormat.ABI}
