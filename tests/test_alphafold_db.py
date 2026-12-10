"""Checksum, address and answer of the AlphaFold DB search, without the network."""

from __future__ import annotations

import json

import pytest

from core.io.alphafold_db import (
    AlphaFoldEntry,
    entries_from_response,
    protein_checksum,
    summary_url,
)

# GFP, UniProt P42212 (CC BY 4.0), and the checksum under which AlphaFold DB had it on
# 2026-12-09 (tests/reference/README.md).
GFP = (
    "MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTLVTTFSYGVQCFSRYPDHMKQ"
    "HDFFKSAMPEGYVQERTIFFKDDGNYKTRAEVKFEGDTLVNRIELKGIDFKEDGNILGHKLEYNYNSHNVYIMADKQKNG"
    "IKVNFKIRHNIEDGSVQLADHYQQNTPIGDGPVLLPDNHYLSTQSALSKDPNEKRDHMVLLEFVTAAGITHGMDELYK"
)
GFP_MD5 = "f4ab4243622ddcc76e0b9b6d249b172a"


def test_checksum_is_md5_of_the_capital_protein_without_end_stop():
    assert protein_checksum(GFP) == GFP_MD5
    assert protein_checksum(GFP.lower() + "*") == GFP_MD5


@pytest.mark.parametrize("protein", ["", "*", "MK*LV", "MK*LV*"])
def test_checksum_refuses_empty_protein_and_inner_stop(protein):
    with pytest.raises(ValueError):
        protein_checksum(protein)


def test_summary_url_asks_by_md5():
    assert summary_url(GFP_MD5) == (
        "https://alphafold.ebi.ac.uk/api/sequence/summary?id=" + GFP_MD5 + "&type=md5"
    )


def test_hit_lists_entries(reference_dir):
    text = (reference_dir / "alphafold_gfp_summary.json").read_text(encoding="utf-8")
    assert entries_from_response(200, text) == (
        AlphaFoldEntry(
            "AF-P42212-F1",
            "Green fluorescent protein",
            "https://alphafold.ebi.ac.uk/entry/AF-P42212-F1",
            96.62,
        ),
        AlphaFoldEntry(
            "AF-Q71RY9-F1",
            "Green fluorescence protein",
            "https://alphafold.ebi.ac.uk/entry/AF-Q71RY9-F1",
            96.56,
        ),
    )


def test_best_entry_comes_first_whatever_the_order_of_the_answer():
    def structure(identifier, state, score):
        summary = {
            "model_identifier": identifier,
            "model_page_url": "https://alphafold.ebi.ac.uk/entry/" + identifier,
            "oligomeric_state": state,
            "confidence_avg_local_score": score,
        }
        return {"summary": summary}

    structures = [
        structure("AF-0000000204792244", "HETERODIMER", 99.0),
        structure("AF-B-F1", "MONOMER", 94.1),
        structure("AF-C-F1", "MONOMER", 91.0),
        structure("AF-A-F1", "MONOMER", 94.1),
        structure("AF-D-F1", "MONOMER", None),
    ]
    for answer in (structures, structures[::-1]):
        entries = entries_from_response(200, json.dumps({"structures": answer}))
        assert [entry.identifier for entry in entries] == [
            "AF-A-F1",
            "AF-B-F1",
            "AF-C-F1",
            "AF-D-F1",
            "AF-0000000204792244",
        ]


def test_not_found_or_empty_means_no_prediction():
    # The answer of 2026-12-09 to a checksum of which AlphaFold DB has no protein.
    zeros = "0" * 32
    body = f'{{"message":"No results found for md5 : id={zeros}, checksum={zeros}"}}'
    assert entries_from_response(404, body) == ()
    assert entries_from_response(200, '{"structures": []}') == ()


def test_entry_without_confidence_or_entities():
    text = (
        '{"structures": [{"summary": {"model_identifier": "AF-X-F1",'
        ' "model_page_url": "https://alphafold.ebi.ac.uk/entry/AF-X-F1"}}]}'
    )
    assert entries_from_response(200, text) == (
        AlphaFoldEntry("AF-X-F1", "", "https://alphafold.ebi.ac.uk/entry/AF-X-F1", None),
    )


@pytest.mark.parametrize(
    ("status", "text"),
    [
        (500, ""),
        # The address is gone: that says nothing about the protein.
        (404, ""),
        (404, "<html>Not Found</html>"),
        (404, '{"detail": "Not Found"}'),
        (404, "[]"),
        (200, '{"structures": {}}'),
        (
            200,
            '{"structures": [{"summary": {"model_identifier": 7,'
            ' "model_page_url": "https://alphafold.ebi.ac.uk/entry/7"}}]}',
        ),
        (
            200,
            '{"structures": [{"summary": {"model_identifier": "X",'
            ' "model_page_url": "https://alphafold.ebi.ac.uk/entry/X",'
            ' "entities": [{"description": ["a", "b"]}]}}]}',
        ),
        (200, "not json"),
        (200, "[]"),
        (200, '{"structures": [{"summary": {}}]}'),
        # The address goes to the browser: no other program, no other site.
        (
            200,
            '{"structures": [{"summary": {"model_identifier": "X",'
            ' "model_page_url": "file:///C:/Windows/notepad.exe"}}]}',
        ),
    ],
)
def test_unreadable_answers_raise(status, text):
    with pytest.raises(ValueError):
        entries_from_response(status, text)
