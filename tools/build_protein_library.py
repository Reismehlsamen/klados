"""Build core/annotation/data/proteins.json from UniProtKB/Swiss-Prot.

Run from the project root:  python tools/build_protein_library.py

Fetches the FASTA entry of every accession in ``ENTRIES`` from the UniProt REST API,
checks that the protein name is the expected one, and writes the library. The data is
UniProt's (CC BY 4.0, https://www.uniprot.org/help/license): the file keeps the
attribution, and the program's info window has to cite UniProt when it ships the data.

Names follow the standard DNA library (``standard.json``), so that a gene that is
annotated there counts as "already annotated" for the same protein hit. The cross-check
against a second submitter is in ``tests/test_annotation_protein.py``: the CDS of the
standard library, translated, must be found with these proteins.
"""

from __future__ import annotations

import json
import re
import urllib.request
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
OUTPUT = PROJECT_ROOT / "core" / "annotation" / "data" / "proteins.json"
URL = "https://rest.uniprot.org/uniprotkb/{}.fasta"

# (accession, text that must be in the UniProt protein name, name in the library)
ENTRIES = [
    ("P62593", "Beta-lactamase TEM", "AmpR"),
    ("P00551", "Aminoglycoside 3'-phosphotransferase", "KanR (Tn903)"),
    ("P00552", "Aminoglycoside 3'-phosphotransferase", "NeoR/KanR"),
    ("P62577", "Chloramphenicol acetyltransferase", "CmR"),
    ("P00557", "Hygromycin-B 4-O-kinase", "HygR"),
    ("P13249", "Puromycin N-acetyltransferase", "PuroR"),
    ("P04483", "Tetracycline repressor protein class B", "tetR"),
    ("P03023", "Lactose operon repressor", "lacI"),
    ("P06956", "Recombinase cre", "Cre"),
    ("P42212", "Green fluorescent protein", "GFP"),
    ("P08659", "Luciferin 4-monooxygenase", "luc"),
]
ATTRIBUTION = (
    "UniProtKB/Swiss-Prot, The UniProt Consortium, licence CC BY 4.0 "
    "(https://creativecommons.org/licenses/by/4.0/)"
)
HEADER = re.compile(
    r">sp\|(?P<acc>\w+)\|\S+ (?P<product>.+?) OS=.*?(?: GN=(?P<gene>\S+))?"
    r" PE=\d SV=(?P<version>\d+)"
)


def fetch(accession: str) -> str:
    with urllib.request.urlopen(URL.format(accession), timeout=60) as response:
        return response.read().decode("utf-8")


def main() -> int:
    entries = []
    for accession, expected, name in ENTRIES:
        header, *lines = fetch(accession).splitlines()
        match = HEADER.match(header)
        if match is None or match["acc"] != accession or expected not in match["product"]:
            print(f"{accession}: unexpected header {header!r}")
            return 1
        qualifiers = [["product", match["product"]]]
        if match["gene"]:
            qualifiers.insert(0, ["gene", match["gene"]])
        if name == "lacI":
            # Its gene begins with GTG, which is M only with the bacterial code.
            qualifiers.append(["transl_table", "11"])
        entries.append(
            {
                "name": name,
                "type": "CDS",
                "sequence": "".join(lines),
                "qualifiers": qualifiers,
                "source": f"UniProtKB/Swiss-Prot {accession} (SV={match['version']})",
            }
        )
        print(
            f"{accession}  {name:14} {len(entries[-1]['sequence']):4} residues  {match['product']}"
        )
    library = {
        "format": "klados-protein-library",
        "version": 1,
        "name": "Standard proteins",
        "attribution": ATTRIBUTION,
        "entries": entries,
    }
    OUTPUT.write_text(json.dumps(library, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(f"\nWrote {len(entries)} entries to {OUTPUT.relative_to(PROJECT_ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
