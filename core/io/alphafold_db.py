"""Asking AlphaFold DB (EMBL-EBI) for the predicted structure of a protein.

AlphaFold DB finds a protein by the MD5 checksum of its sequence, so only the checksum
leaves the computer, never the sequence. It finds exactly this protein and no similar one:
a tag, a fusion or a mutation makes another checksum. This module makes the address to ask
and reads the answer; the request itself is made in ``gui/alphafold_lookup.py``.

API: https://alphafold.ebi.ac.uk/api-doc, ``/sequence/summary``.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass

_SITE = "https://alphafold.ebi.ac.uk/"
SUMMARY_URL = _SITE + "api/sequence/summary"


@dataclass(frozen=True, slots=True)
class AlphaFoldEntry:
    """One predicted structure. ``mean_plddt`` (0-100) says how sure AlphaFold is of it."""

    identifier: str
    description: str
    page_url: str
    mean_plddt: float | None


def protein_checksum(protein: str) -> str:
    """The MD5 under which AlphaFold DB knows ``protein``; a stop at the end is left out.

    Raises:
        ValueError: if the protein is empty or has a stop inside.
    """
    chain = protein.upper().rstrip("*")
    if not chain or "*" in chain:
        raise ValueError("a protein without a stop inside is needed")
    return hashlib.md5(chain.encode("ascii"), usedforsecurity=False).hexdigest()


def summary_url(checksum: str) -> str:
    """The address that answers which predictions there are for a checksum."""
    return f"{SUMMARY_URL}?id={checksum}&type=md5"


def entries_from_response(status: int, text: str) -> tuple[AlphaFoldEntry, ...]:
    """The predictions in an answer, the best first; empty if there is none.

    The answer lists them in an order that changes from one search to the next, with
    complexes in between, whose pLDDT is not that of the single chain.

    Raises:
        ValueError: for an answer that says neither.
    """
    if status not in (200, 404):
        raise ValueError(f"HTTP {status}")
    try:
        answer = json.loads(text)
        if status == 404:
            # An address that is gone is a 404 too, and says nothing about the protein.
            if answer["message"].startswith("No results found"):
                return ()
            raise ValueError("the address is gone")
        if not isinstance(answer["structures"], list):
            raise ValueError("no list of structures")
        summaries = [structure["summary"] for structure in answer["structures"]]
        return tuple(_entry(summary) for summary in sorted(summaries, key=_rank))
    except (KeyError, TypeError, AttributeError) as exc:
        raise ValueError("unexpected answer") from exc


def _rank(summary: dict) -> tuple[bool, float, str]:
    score = float(summary.get("confidence_avg_local_score") or 0)
    return summary.get("oligomeric_state") != "MONOMER", -score, summary["model_identifier"]


def _entry(summary: dict) -> AlphaFoldEntry:
    page_url = summary["model_page_url"]
    if not page_url.startswith(_SITE):
        raise ValueError("the entry is not on the site of AlphaFold DB")
    identifier = summary["model_identifier"]
    entities = summary.get("entities") or [{}]
    description = entities[0].get("description") or ""
    if not (isinstance(identifier, str) and isinstance(description, str)):
        raise ValueError("a name that is no text")
    score = summary.get("confidence_avg_local_score")
    return AlphaFoldEntry(
        identifier=identifier,
        description=description,
        page_url=page_url,
        mean_plddt=None if score is None else float(score),
    )
