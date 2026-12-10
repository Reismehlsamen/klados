"""A protein as FASTA text, for a prediction service."""

from __future__ import annotations

from core.io.writer import protein_fasta


def test_protein_fasta_wraps_at_70_and_drops_end_stop():
    protein = "M" + "A" * 79 + "*"
    assert protein_fasta("my gene", "from  pUC19", protein) == (
        ">my_gene from pUC19\n" + "M" + "A" * 69 + "\n" + "A" * 10 + "\n"
    )


def test_protein_fasta_keeps_inner_stop_and_needs_no_description():
    assert protein_fasta("x", "", "MK*L*") == ">x\nMK*L\n"


def test_protein_fasta_names_a_nameless_protein():
    assert protein_fasta("  ", "", "MK") == ">protein\nMK\n"
