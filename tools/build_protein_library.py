"""Build core/annotation/data/proteins.json from UniProtKB/Swiss-Prot and GenBank.

Run from the project root:  python tools/build_protein_library.py

Fetches the FASTA entry of every accession in ``ENTRIES`` from the UniProt REST API,
checks that the protein name is the expected one, and writes the library. The data is
UniProt's (CC BY 4.0, https://www.uniprot.org/help/license): the file keeps the
attribution, and the program's info window has to cite UniProt when it ships the data.

Names follow the standard DNA library (``standard.json``), so that a gene that is
annotated there counts as "already annotated" for the same protein hit. The cross-check
against a second submitter is in ``tests/test_annotation_protein.py``: the CDS of the
standard library, translated, must be found with these proteins.

Engineered proteins (the fluorescent protein variants) have no Swiss-Prot entry, because
Swiss-Prot holds the proteins of living things. For them ``GENBANK_ENTRIES`` takes the
translation of a CDS from the deposit of the authors who published the protein, the same
record the DNA entry comes from. The counterpart test then shows only that both levels
hold the same protein, not a second opinion on what the protein is.
"""

from __future__ import annotations

import json
import re
import urllib.request
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
OUTPUT = PROJECT_ROOT / "core" / "annotation" / "data" / "proteins.json"
URL = "https://rest.uniprot.org/uniprotkb/{}.fasta"
# Returns the translation of every CDS of the records, with product and location.
GENBANK_URL = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore"
    "&rettype=fasta_cds_aa&retmode=text&id={}"
)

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
    ("P02981", "Tetracycline resistance protein, class C", "TcR"),
    ("P17493", "Bleomycin resistance protein", "BleoR/ZeoR"),
    ("P0C2P0", "Blasticidin-S deaminase", "BlastR"),
    ("P0AEX9", "Maltose/maltodextrin-binding periplasmic protein", "MBP"),
    ("P08515", "Glutathione S-transferase", "GST"),
    ("Q12306", "Small ubiquitin-related modifier", "SUMO"),
    ("P62554", "Toxin CcdB", "ccdB"),
    ("P05655", "Levansucrase", "sacB"),
    ("P00722", "Beta-galactosidase", "lacZ"),
    ("P0A9E0", "Arabinose operon regulatory protein", "araC"),
    ("P03870", "Site-specific recombinase Flp", "FLP"),
    ("P00573", "T7 RNA polymerase", "T7 RNA polymerase"),
    ("Q9U6Y8", "Red fluorescent protein", "DsRed"),
    ("Q99ZW2", "CRISPR-associated endonuclease Cas9", "Cas9"),
]
# Proteins that Swiss-Prot does not hold because they were engineered: the deposit of
# their authors, which also carries the DNA entry of standard.json.
# (accession, CDS location in that record, text that must be in the product, name)
GENBANK_ENTRIES = [
    ("U55762.1", "679..1398", "enhanced green fluorescent protein", "EGFP"),
    ("AF506027.1", "1..678", "monomeric red fluorescent protein", "mRFP1"),
    ("AY678264.1", "1..711", "monomeric red fluorescent protein", "mCherry"),
    ("AY678265.1", "1..711", "monomeric orange fluorescent protein", "mOrange"),
    ("AY678269.1", "1..1431", "tandem-dimer red fluorescent protein", "tdTomato"),
    ("KM670033.1", "1..720", "mTurquoise2", "mTurquoise2"),
    ("KC295282.1", "1..711", "monomeric green fluorescent protein", "mNeonGreen"),
    ("EU383029.1", "1..702", "mKate-S158A", "mKate2"),
    ("KY021423.1", "1..>696", "mScarlet", "mScarlet"),
]
# Genes that begin with GTG, which is M only with the bacterial code.
NO_ATG = {"lacI", "lacZ"}
ATTRIBUTION = (
    "UniProtKB/Swiss-Prot, The UniProt Consortium, licence CC BY 4.0 "
    "(https://creativecommons.org/licenses/by/4.0/); the engineered proteins from the "
    "GenBank deposits of their authors (NCBI, no restrictions on use)"
)
HEADER = re.compile(
    r">sp\|(?P<acc>\w+)\|\S+ (?P<product>.+?) OS=.*?(?: GN=(?P<gene>\S+))?"
    r" PE=\d SV=(?P<version>\d+)"
)


def fetch(accession: str) -> str:
    with urllib.request.urlopen(URL.format(accession), timeout=60) as response:
        return response.read().decode("utf-8")


def genbank_proteins() -> dict[tuple[str, str], tuple[str, str]]:
    """The translation and product of every CDS of the records, by accession and place."""
    accessions = sorted({accession for accession, *_ in GENBANK_ENTRIES})
    with urllib.request.urlopen(GENBANK_URL.format(",".join(accessions)), timeout=60) as r:
        text = r.read().decode("utf-8")
    found = {}
    for block in text.split(">lcl|")[1:]:
        header, *lines = block.splitlines()
        accession = header.split("_prot_")[0]
        product = re.search(r"\[protein=(.+?)\]", header)
        location = re.search(r"\[location=(.+?)\]", header)
        if product and location:
            found[accession, location[1]] = (product[1], "".join(lines).rstrip("*"))
    return found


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
        if name in NO_ATG:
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
    translations = genbank_proteins()
    for accession, location, expected, name in GENBANK_ENTRIES:
        product, sequence = translations.get((accession, location), ("", ""))
        if expected not in product:
            print(f"{accession} {location}: no CDS with {expected!r}, but {product!r}")
            return 1
        entries.append(
            {
                "name": name,
                "type": "CDS",
                "sequence": sequence,
                "qualifiers": [["product", product]],
                "source": f"GenBank {accession} {location}, translated",
            }
        )
        print(f"{accession}  {name:14} {len(sequence):4} residues  {product}")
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
