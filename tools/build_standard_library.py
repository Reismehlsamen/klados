"""Build the standard feature library from public GenBank records.

    python tools/build_standard_library.py --fetch records.gb   download the records, then build
    python tools/build_standard_library.py records.gb           build from records fetched before

Every entry is cut out of a public NCBI record at a location its submitters annotated,
so each one can be traced back to an accession number (see ``source`` in the library).
NCBI places no restrictions on the use of GenBank data. Nothing comes from commercial
software.

Before the library is written, each entry is checked: coding sequences must translate
into one open reading frame that agrees with the ``/translation`` of the record. Then
the new library is run over all records, and features that *other* submitters annotated
in *other* records must be found at exactly their annotated place. These cross-checks
are the reference values; they come from the records, not from this program.

Writes ``core/annotation/data/standard.json``.
"""

from __future__ import annotations

import argparse
import sys
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from core.analysis import translate  # noqa: E402
from core.annotation import FeatureLibrary, LibraryEntry, detect_features  # noqa: E402
from core.annotation.library import library_to_json  # noqa: E402
from core.io import parse_location, read_file  # noqa: E402
from core.model import Qualifier, SequenceRecord  # noqa: E402

OUTPUT = PROJECT_ROOT / "core" / "annotation" / "data" / "standard.json"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
BACTERIAL_CODE = 11

ACCESSIONS = (
    "M77789.2",  # pUC19 (only used for checks)
    "J01749.1",  # pBR322
    "X06403.1",  # pACYC184
    "X52328.1",  # pBluescript II SK(+) (only used for checks)
    "U55762.1",  # pEGFP-N1
    "U55763.1",  # pEGFP-C1 (only used for checks)
    "U13853.1",  # pGEX-4T-1
    "U47295.2",  # pGL3-Basic
    "AY048742.1",  # pKD3
    "AY048743.1",  # pKD4
    "AY048746.1",  # pKD46
    "X06404.1",  # pUC4K
    "U03450.1",  # pRS416 (only used for checks)
    "X02513.1",  # M13mp18 (only used for checks)
    "J02400.1",  # SV40
    "V01146.1",  # bacteriophage T7
    "M15077.1",  # firefly luciferase gene
)


@dataclass(frozen=True)
class Pick:
    """One entry: where it is in which record, and what it is called.

    ``record_type`` is the feature type the record uses at that location; it is ``None``
    for an entry that is derived from an annotation rather than annotated itself, which
    ``derivation`` then explains.
    """

    accession: str
    location: str
    name: str
    type: str
    record_type: str | None
    qualifiers: dict[str, str] = field(default_factory=dict)
    derivation: str = ""


PICKS = (
    # pGL3-Basic. Its bla is the variant of the pUC-type vectors; the bla of pBR322
    # (J01749.1) differs from it at two bases.
    Pick(
        "U47295.2",
        "complement(3080..3940)",
        "AmpR",
        "CDS",
        "CDS",
        {"gene": "bla", "product": "beta-lactamase", "note": "ampicillin resistance"},
    ),
    # pBR322
    Pick(
        "J01749.1",
        "86..1276",
        "TcR",
        "CDS",
        "CDS",
        {
            "gene": "tet",
            "product": "tetracycline resistance protein",
            "note": "tetracycline efflux protein",
        },
    ),
    Pick(
        "J01749.1",
        "1915..2106",
        "rop",
        "CDS",
        "CDS",
        {
            "gene": "rop",
            "product": "ROP protein",
            "note": "lowers the copy number of ColE1-type plasmids",
            # Begins with GTG, which is M only with the bacterial code; so does lacI.
            "transl_table": str(BACTERIAL_CODE),
        },
    ),
    # pACYC184
    Pick(
        "X06403.1",
        "581..1493",
        "p15A ori",
        "rep_origin",
        "rep_origin",
        {"note": "p15A origin of replication, compatible with ColE1-type origins"},
    ),
    # pEGFP-N1
    Pick(
        "U55762.1",
        "679..1398",
        "EGFP",
        "CDS",
        "CDS",
        {"gene": "egfp", "product": "enhanced green fluorescent protein"},
    ),
    Pick(
        "U55762.1",
        "2629..3423",
        "NeoR/KanR",
        "CDS",
        "CDS",
        {
            "gene": "aph(3')-II",
            "product": "neomycin phosphotransferase",
            "note": "from Tn5; kanamycin resistance in bacteria, G418 resistance in "
            "eukaryotic cells",
        },
    ),
    # pGEX-4T-1
    Pick(
        "U13853.1",
        "183..211",
        "tac promoter",
        "promoter",
        "regulatory",
        {"note": "hybrid trp/lac promoter, inducible with IPTG"},
    ),
    Pick(
        "U13853.1",
        "217..237",
        "lac operator",
        "protein_bind",
        "protein_bind",
        {"bound_moiety": "lac repressor"},
    ),
    Pick(
        "U13853.1",
        "258..977",
        "GST",
        "CDS",
        "CDS",
        {
            "product": "glutathione S-transferase",
            "note": "Schistosoma japonicum GST as in pGEX-4T-1, up to the thrombin site and "
            "the cloning site",
        },
    ),
    Pick(
        "U13853.1",
        "918..935",
        "thrombin site",
        "misc_feature",
        "misc_feature",
        {"note": "encodes the thrombin cleavage site LVPRGS"},
    ),
    Pick(
        "U13853.1",
        "3318..4400",
        "lacI",
        "CDS",
        "CDS",
        {
            "gene": "lacI",
            "product": "lac repressor",
            "note": "annotated as lacIq in pGEX-4T-1; the Iq mutation lies in the promoter, "
            "outside this coding sequence",
            "transl_table": str(BACTERIAL_CODE),
        },
    ),
    # pGL3-Basic
    Pick(
        "U47295.2",
        "88..1740",
        "luc+",
        "CDS",
        "CDS",
        {
            "gene": "luc+",
            "product": "luciferase",
            "note": "modified firefly luciferase of the pGL3 vectors",
        },
    ),
    Pick(
        "U47295.2",
        "1772..1993",
        "SV40 late poly(A) signal",
        "polyA_signal",
        "regulatory",
    ),
    Pick(
        "U47295.2",
        "4072..4527",
        "f1 ori",
        "rep_origin",
        "rep_origin",
        {"note": "f1 phage origin for single-stranded DNA"},
    ),
    Pick(
        "U47295.2",
        "4658..4811",
        "upstream poly(A) signal (pGL3)",
        "polyA_signal",
        "regulatory",
        {"note": "stops transcription from reading into the cloning site"},
    ),
    Pick("U47295.2", "complement(89..111)", "GLprimer2", "primer_bind", "primer_bind"),
    Pick("U47295.2", "complement(2061..2080)", "RVprimer4", "primer_bind", "primer_bind"),
    Pick("U47295.2", "4760..4779", "RVprimer3", "primer_bind", "primer_bind"),
    # pKD3
    Pick(
        "AY048742.1",
        "complement(51..84)",
        "FRT (34 bp)",
        "misc_recomb",
        "misc_feature",
        {"note": "minimal FLP recognition target"},
    ),
    Pick(
        "AY048742.1",
        "complement(134..772)",
        "CmR",
        "CDS",
        "CDS",
        {
            "gene": "cat",
            "product": "chloramphenicol acetyltransferase",
            "note": "from Tn9; chloramphenicol resistance",
        },
    ),
    Pick(
        "AY048742.1",
        "1047..1446",
        "R6K gamma ori",
        "rep_origin",
        "rep_origin",
        {"note": "needs the pir gene product to replicate"},
    ),
    Pick("AY048742.1", "2523..2782", "rrnB terminator", "terminator", "regulatory"),
    Pick("AY048742.1", "31..50", "pKD priming site 1", "primer_bind", "misc_feature"),
    Pick("AY048742.1", "1044..1063", "pKD priming site 2", "primer_bind", "misc_feature"),
    Pick("AY048742.1", "245..264", "pKD3 priming site c1", "primer_bind", "misc_feature"),
    Pick("AY048742.1", "955..974", "pKD3 priming site c2", "primer_bind", "misc_feature"),
    # pKD4
    Pick(
        "AY048743.1",
        "complement(51..98)",
        "FRT",
        "misc_recomb",
        "misc_feature",
        {"note": "FLP recognition target"},
    ),
    Pick("AY048743.1", "529..548", "pKD4 priming site k1", "primer_bind", "misc_feature"),
    Pick("AY048743.1", "620..639", "pKD4 priming site k2", "primer_bind", "misc_feature"),
    Pick("AY048743.1", "1090..1109", "pKD4 priming site kt", "primer_bind", "misc_feature"),
    # pKD46
    Pick(
        "AY048746.1",
        "complement(11..889)",
        "araC",
        "CDS",
        "CDS",
        {"gene": "araC", "product": "AraC regulator"},
    ),
    Pick("AY048746.1", "complement(1040..1068)", "araC promoter", "promoter", "misc_feature"),
    Pick(
        "AY048746.1",
        "1165..1192",
        "araBAD promoter",
        "promoter",
        "misc_feature",
        {"note": "inducible with L-arabinose"},
    ),
    Pick(
        "AY048746.1",
        "1244..1660",
        "gam",
        "CDS",
        "CDS",
        {"gene": "gam", "product": "lambda Gam protein"},
    ),
    Pick(
        "AY048746.1",
        "1666..2451",
        "bet",
        "CDS",
        "CDS",
        {"gene": "bet", "product": "lambda Beta protein"},
    ),
    Pick(
        "AY048746.1",
        "2448..3128",
        "exo",
        "CDS",
        "CDS",
        {"gene": "exo", "product": "lambda exonuclease"},
    ),
    Pick("AY048746.1", "3118..3387", "lambda tL3 terminator", "terminator", "misc_feature"),
    Pick(
        "AY048746.1",
        "complement(3496..4446)",
        "repA101ts",
        "CDS",
        "CDS",
        {
            "gene": "repA101ts",
            "product": "replication protein",
            "note": "temperature-sensitive replication of the pSC101-derived origin",
        },
    ),
    Pick(
        "AY048746.1",
        "4450..5190",
        "oriR101",
        "rep_origin",
        "rep_origin",
        {"note": "pSC101-derived origin, used with repA101ts"},
    ),
    # pUC4K
    Pick(
        "X06404.1",
        "complement(720..1535)",
        "KanR (Tn903)",
        "CDS",
        "misc_feature",
        {
            "gene": "aph(3')-Ia",
            "product": "aminoglycoside 3'-phosphotransferase",
            "note": "from Tn903; kanamycin resistance",
        },
    ),
    # SV40
    Pick(
        "J02400.1",
        "join(5191..5243,1..31)",
        "SV40 ori (core)",
        "rep_origin",
        "rep_origin",
    ),
    Pick(
        "J02400.1",
        "complement(107..178)",
        "SV40 enhancer (72 bp repeat)",
        "enhancer",
        "repeat_region",
    ),
    # Firefly luciferase, spliced
    Pick(
        "M15077.1",
        "join(304..429,487..694,746..1079,1128..1448,1498..1852,1896..2061,2109..2251)",
        "luc",
        "CDS",
        "CDS",
        {"gene": "luc", "product": "firefly luciferase", "note": "Photinus pyralis"},
    ),
    # Bacteriophage T7
    Pick(
        "V01146.1",
        "22887..22909",
        "T7 promoter",
        "promoter",
        None,
        {"note": "promoter of T7 RNA polymerase"},
        derivation="phi10 promoter, -17 to +6 around the transcription start annotated at 22904",
    ),
)

# Features other submitters annotated in other records: (entry, accession, location).
CROSS_CHECKS = (
    ("AmpR", "U13853.1", "1377..2237"),
    ("AmpR", "J01749.1", "complement(3293..4153)"),
    ("AmpR", "AY048742.1", "complement(1516..2376)"),
    ("AmpR", "AY048743.1", "complement(1979..2839)"),
    ("AmpR", "AY048746.1", "complement(5338..6198)"),
    ("AmpR", "X06404.1", "complement(2854..3714)"),
    ("NeoR/KanR", "U55763.1", "2627..3421"),
    ("NeoR/KanR", "AY048743.1", "459..1253"),
    ("TcR", "X06403.1", "1581..2771"),
    # pEGFP-C1 fuses EGFP without its stop codon to the cloning site, so its CDS
    # 613..1410 runs on. The base after the last EGFP codon, T at 1330, happens to be the
    # first base of the TAA stop of pEGFP-N1, so the match ends there: 718 of 720 bases.
    ("EGFP", "U55763.1", "613..1330"),
    # Class III T7 promoters span -17 to +6 around the transcription starts that the T7
    # genome record annotates (phi6.5 at 18545, phi9 at 21865, phi13 at 27274, phi17 at
    # 34566, phiOR at 39229); the entry itself is cut out around phi10.
    ("T7 promoter", "V01146.1", "18528..18550"),
    ("T7 promoter", "V01146.1", "21848..21870"),
    ("T7 promoter", "V01146.1", "27257..27279"),
    ("T7 promoter", "V01146.1", "34549..34571"),
    ("T7 promoter", "V01146.1", "39212..39234"),
    ("rrnB terminator", "AY048743.1", "2986..3245"),
    ("pKD priming site 1", "AY048743.1", "31..50"),
    ("pKD priming site 2", "AY048743.1", "1507..1526"),
)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("records", type=Path, help="GenBank file with all records")
    parser.add_argument("--fetch", action="store_true", help="download the records first")
    arguments = parser.parse_args()

    if arguments.fetch:
        fetch(arguments.records)
    records = load(arguments.records)
    library = build(records)
    failures = cross_check(library, records)
    if failures:
        print(f"\n{failures} cross-check(s) failed; library not written.")
        return 1
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(library_to_json(library), encoding="utf-8", newline="\n")
    print(f"\nWrote {len(library)} entries to {OUTPUT.relative_to(PROJECT_ROOT)}")
    return 0


def fetch(path: Path) -> None:
    url = f"{EFETCH}?db=nuccore&rettype=gbwithparts&retmode=text&id={','.join(ACCESSIONS)}"
    with urllib.request.urlopen(url, timeout=60) as response:
        path.write_bytes(response.read())
    print(f"Downloaded {len(ACCESSIONS)} records to {path}")


def load(path: Path) -> dict[str, SequenceRecord]:
    records = {}
    for record in read_file(path).records:
        records[f"{record.metadata.accession}.{record.metadata.version}"] = record
    missing = set(ACCESSIONS) - set(records)
    if missing:
        raise SystemExit(f"{path} lacks {', '.join(sorted(missing))}")
    return records


def build(records: dict[str, SequenceRecord]) -> FeatureLibrary:
    entries = []
    problems = []
    for pick in PICKS:
        record = records[pick.accession]
        location = parse_location(pick.location, len(record), circular=record.is_circular)
        annotated = [
            feature
            for feature in record.features
            if feature.location == location and feature.type == pick.record_type
        ]
        if pick.record_type is not None and not annotated:
            problems.append(f"{pick.name}: no {pick.record_type} at {pick.location}")
            continue
        sequence = record.extract(location)
        if pick.type == "CDS":
            problems.extend(check_coding(pick, sequence, annotated))
        source = f"GenBank {pick.accession} {pick.location}"
        if pick.derivation:
            source += f" ({pick.derivation})"
        entries.append(
            LibraryEntry(
                name=pick.name,
                type=pick.type,
                sequence=sequence,
                qualifiers=tuple(Qualifier(key, value) for key, value in pick.qualifiers.items()),
                source=source,
            )
        )
    duplicates = {}
    for entry in entries:
        duplicates.setdefault(entry.sequence, []).append(entry.name)
    problems.extend(
        f"same bases in {', '.join(names)}" for names in duplicates.values() if len(names) > 1
    )
    if problems:
        raise SystemExit("Library not built:\n  " + "\n  ".join(problems))
    return FeatureLibrary(
        name="Standard",
        entries=tuple(entries),
        description=(
            "Common plasmid elements, cut out of public NCBI GenBank records at the place "
            "their submitters annotated. The source of each entry names the record. "
            "Built by tools/build_standard_library.py."
        ),
    )


def check_coding(pick: Pick, sequence: str, annotated) -> list[str]:
    protein = translate(sequence, BACTERIAL_CODE)
    problems = []
    if len(sequence) % 3:
        problems.append(f"{pick.name}: length {len(sequence)} is not a multiple of 3")
    if not protein.endswith("*") or protein.count("*") != 1:
        problems.append(f"{pick.name}: not one open reading frame ending in a stop codon")
    for feature in annotated:
        expected = feature.qualifier("translation")
        # The start codon is read as M whatever it is (GTG in lacI); compare the rest.
        if expected and protein[1:-1] != expected[1:]:
            problems.append(f"{pick.name}: translation differs from the record's")
    return problems


def cross_check(library: FeatureLibrary, records: dict[str, SequenceRecord]) -> int:
    print("Hits of the new library in each record:")
    found: dict[tuple[str, str], set[str]] = {}
    for accession in ACCESSIONS:
        record = records[accession]
        detections = detect_features(record, [library])
        print(f"\n{accession}  {record.description[:60]}")
        for detection in detections:
            where = detection.location.to_insdc()
            found.setdefault((detection.entry.name, accession), set()).add(where)
            print(
                f"  {detection.entry.name:30} {where:32} "
                f"{detection.identity:7.1%} {detection.coverage:7.1%}"
            )

    print("\nCross-checks against annotations of other submitters:")
    failures = 0
    for name, accession, location in CROSS_CHECKS:
        ok = location in found.get((name, accession), set())
        failures += not ok
        print(f"  {'ok  ' if ok else 'FAIL'} {name} in {accession} at {location}")
    return failures


if __name__ == "__main__":
    raise SystemExit(main())
