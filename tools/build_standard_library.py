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

An entry whose borders are derived (``derivation``) cannot be checked that way, because
no submitter drew them. It is checked against the sequence of vectors that carry the
element instead: ``PRESENCE_CHECKS`` says in which record it has to turn up somewhere.
Only the bases of those records are used, never their annotation.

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
    "NC_003298.1",  # bacteriophage T3
    "V00604.1",  # bacteriophage M13
    "J01566.1",  # ColE1 (only used for checks)
    "J01636.1",  # E. coli lac operon
    "M60321.1",  # human cytomegalovirus major immediate-early gene, 5' end
    "J04617.1",  # human EF-1-alpha gene
    "M14486.1",  # human U6 snRNA gene
    "M57764.1",  # bovine growth hormone gene
    "M10145.1",  # P1 genome fragment with loxP
    "K01193.1",  # plasmid pJR225: hygromycin B phosphotransferase
    "OQ753835.1",  # a hygromycin vector of today (only used for checks)
    "M25346.1",  # Streptomyces alboniger: puromycin N-acetyltransferase
    "X52869.1",  # Streptoalloteichus hindustanus: bleomycin binding protein
    "D83710.1",  # Aspergillus terreus: blasticidin S deaminase
    "X73149.1",  # Streptomyces noursei: nourseothricin acetyltransferase
    "X05822.1",  # Streptomyces hygroscopicus: bialaphos resistance
    "AF203818.1",  # class 1 integron with dhfrI and aadA
    "AJ009820.2",  # plasmid pSEM, an integron with aacC1 and aadA1a
    "AB109805.1",  # plasmid pMS260 with strA and strB
    "AB199789.1",  # class 2 integron with dfrI and aadA
    "AF030064.1",  # plasmid pTE15 with erm(B)
    "M62653.1",  # Aequorea victoria green fluorescent protein
    "AF168419.1",  # Discosoma sp. red fluorescent protein
    "KM670033.1",  # mTurquoise2
    "KC295282.1",  # mNeonGreen
    "EU383029.1",  # mKate2
    "KY021423.1",  # mScarlet
    "AF506027.1",  # mRFP1
    "AY678264.1",  # mCherry
    "AY678265.1",  # mOrange
    "AY678269.1",  # tdTomato
    # Vectors used for checks only, and only for their bases: that an entry turns up in
    # them is the evidence for borders no submitter drew (see PRESENCE_CHECKS).
    "OL989372.1",  # pET-28a backbone
    "PZ020851.1",  # pcDNA3.1 backbone
    "PX675712.1",  # pLKO.1 backbone
    "MG840310.1",  # pLenti-EF1a backbone
    "OR372646.1",  # pCAG with two loxP sites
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
    # The record's CDS runs into the end of the record, so the entry has no stop codon.
    partial: bool = False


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
    Pick(
        "V01146.1",
        "24170..24210",
        "T7 terminator",
        "terminator",
        None,
        {"note": "Tphi terminator of bacteriophage T7"},
        derivation="hairpin of the transcript and the T stretch after it, up to the "
        "transcription stop annotated at 24210",
    ),
    # Bacteriophage T3. Its record annotates each promoter as 23 bases; the last three
    # differ in the vectors, so the entry keeps the first 20.
    Pick(
        "NC_003298.1",
        "20733..20752",
        "T3 promoter",
        "promoter",
        None,
        {"note": "promoter of T3 RNA polymerase"},
        derivation="first 20 bases of the phi10 promoter annotated at 20733..20755",
    ),
    # Bacteriophage M13. Its origin is not annotated; the region is the one that matches
    # the f1 ori entry, cut where the lac insert of the M13mp vectors breaks it.
    Pick(
        "V00604.1",
        "5488..5868",
        "M13 ori",
        "rep_origin",
        None,
        {
            "note": "M13 origin for single-stranded DNA, as carried by the M13mp "
            "vectors; the origins of the phages f1 and fd differ from it in a few bases"
        },
        derivation="region matching the f1 ori entry, up to 5868, which is where the "
        "vectors of the M13mp series carry it in one piece",
    ),
    # pUC19. Neither pUC19 nor pBR322 annotates the region of its origin; ColE1
    # (J01566.1) annotates the start of RNA II at 641 and the replication origin at
    # 1197, and pBR322 annotates the same origin three bases away at 2535.
    Pick(
        "M77789.2",
        "1952..2506",
        "ori",
        "rep_origin",
        None,
        {
            "note": "ColE1/pMB1/pUC origin of replication: the RNA II region up to the "
            "start of leading strand synthesis"
        },
        derivation="region matching the RNA II transcript of ColE1, from its start "
        "annotated in J01566.1 at 641 to the replication origin annotated at 1197",
    ),
    # E. coli lac operon. The lac promoter itself is not annotated; it lies between the
    # annotated CAP binding site and the annotated operator.
    Pick(
        "J01636.1",
        "1..78",
        "lacI promoter",
        "promoter",
        None,
        {"note": "in lacIq vectors one base of this promoter is changed"},
        derivation="region before the lacI coding sequence annotated at 79..1161",
    ),
    Pick(
        "J01636.1",
        "1162..1199",
        "CAP binding site",
        "protein_bind",
        "regulatory",
        {"bound_moiety": "catabolite activator protein (CAP)"},
    ),
    Pick(
        "J01636.1",
        "1200..1245",
        "lac promoter",
        "promoter",
        None,
        {"note": "repressed by lacI, inducible with IPTG"},
        derivation="between the CAP binding site annotated at 1162..1199 and the lac "
        "operator annotated at 1246..1266",
    ),
    Pick(
        "J01636.1",
        "1300..1449",
        "lacZ-alpha",
        "misc_feature",
        None,
        {
            "gene": "lacZ",
            "note": "part of the alpha fragment of lacZ; the cloning site of the "
            "pUC-type vectors lies inside the gene, which leaves this part of it",
        },
        derivation="part of the lacZ coding sequence annotated at 1284..4358 that the "
        "cloning site leaves whole in pUC19, pBluescript II and M13mp18",
    ),
    # Human cytomegalovirus, major immediate-early gene
    Pick(
        "M60321.1",
        "534..1081",
        "CMV enhancer",
        "enhancer",
        "regulatory",
        {"note": "enhancer of the human cytomegalovirus immediate-early gene"},
    ),
    Pick(
        "M60321.1",
        "1082..1143",
        "CMV promoter",
        "promoter",
        None,
        {"note": "promoter of the human cytomegalovirus immediate-early gene"},
        derivation="from the CAAT signal annotated at 1082..1086 over the TATA box at "
        "1115..1120 to the base before exon 1, which the record annotates from 1144",
    ),
    # Human EF-1-alpha gene. The promoter of the vectors carries the first intron.
    Pick(
        "J04617.1",
        "546..1551",
        "EF-1-alpha promoter",
        "promoter",
        None,
        {"note": "promoter of the human EEF1A1 gene with its first intron"},
        derivation="from the TATA box annotated at 546..552 to the end of intron A, "
        "which the record annotates as 609..1551",
    ),
    # Human U6 snRNA gene, the promoter of shRNA vectors
    Pick(
        "M14486.1",
        "108..328",
        "U6 promoter",
        "promoter",
        None,
        {"note": "RNA polymerase III promoter of the human U6 snRNA gene"},
        derivation="from the octamer motif annotated at 108..115 over the PSE at "
        "263..282 and the TATA box at 298..306 to the base before the snRNA, which the "
        "record annotates from 329",
    ),
    # SV40, early promoter and the poly(A) signal of the early transcript
    Pick(
        "J02400.1",
        "complement(21..103)",
        "SV40 promoter",
        "promoter",
        None,
        {"note": "early promoter of SV40 with the 21 bp repeats"},
        derivation="from the 21 bp repeat annotated at complement(83..103) to the early "
        "promoter element annotated at complement(21..27)",
    ),
    Pick(
        "J02400.1",
        "complement(2595..2675)",
        "SV40 early poly(A) signal",
        "polyA_signal",
        None,
        derivation="the two polyadenylation signals of the early mRNA annotated at "
        "complement(2608..2613) and complement(2637..2642), with 15 bases on either side",
    ),
    # Bovine growth hormone gene, the poly(A) signal of the mammalian vectors
    Pick(
        "M57764.1",
        "2339..2439",
        "BGH poly(A) signal",
        "polyA_signal",
        None,
        {"note": "poly(A) signal of the bovine growth hormone gene"},
        derivation="untranslated part of exon 5: after the stop codon of the coding "
        "sequence annotated up to 2338, to the end of the exon annotated as 2138..2439",
    ),
    # Bacteriophage P1
    Pick(
        "M10145.1",
        "24..57",
        "loxP",
        "misc_recomb",
        None,
        {"note": "recognition site of Cre recombinase"},
        derivation="the inverted repeats annotated at 24..36 and 45..57 with the "
        "recombination site annotated at 37..44 between them",
    ),
    # Selection markers. The first six come from the deposit of the laboratory that
    # described the gene. For the resistances of bacterial plasmids, which are spread over
    # thousands of records, the record and the place are the ones NCBI's AMRFinderPlus
    # reference gene catalogue names for that gene; the catalogue is public domain, and its
    # coordinates are taken over only where the submitter annotated a CDS at that place.
    Pick(
        "K01193.1",
        "211..1236",
        "HygR",
        "CDS",
        "CDS",
        {"gene": "hph", "product": "hygromycin B phosphotransferase"},
    ),
    Pick(
        "M25346.1",
        "254..853",
        "PuroR",
        "CDS",
        "CDS",
        {"gene": "pac", "product": "puromycin N-acetyltransferase"},
    ),
    Pick(
        "X52869.1",
        "3..377",
        "BleoR/ZeoR",
        "CDS",
        "CDS",
        {
            "gene": "ble",
            "product": "bleomycin binding protein",
            "note": "binds bleomycin, phleomycin and zeocin",
        },
    ),
    Pick(
        "D83710.1",
        "50..442",
        "BlastR",
        "CDS",
        "CDS",
        {"gene": "BSD", "product": "blasticidin S deaminase"},
    ),
    Pick(
        "X73149.1",
        "179..748",
        "NatR",
        "CDS",
        "CDS",
        {
            "gene": "nat1",
            "product": "nourseothricin acetyltransferase",
            "note": "resistance to nourseothricin (clonNAT)",
        },
    ),
    Pick(
        "X05822.1",
        "160..711",
        "bar",
        "CDS",
        "CDS",
        {
            "gene": "bar",
            "product": "phosphinothricin N-acetyltransferase",
            "note": "resistance to bialaphos, phosphinothricin and glufosinate",
            "transl_table": "11",
        },
    ),
    Pick(
        "AF203818.1",
        "650..1441",
        "SpecR",
        "CDS",
        "CDS",
        {
            "gene": "aadA1",
            "product": "aminoglycoside adenylyltransferase",
            "note": "resistance to spectinomycin and streptomycin; the record calls the gene aadA",
        },
    ),
    Pick(
        "AJ009820.2",
        "930..1394",
        "GentR",
        "CDS",
        "CDS",
        {
            "gene": "aacC1",
            "product": "aminoglycoside 3-N-acetyltransferase",
            "note": "resistance to gentamicin",
        },
    ),
    Pick(
        "AB109805.1",
        "1871..2674",
        "strA",
        "CDS",
        "CDS",
        {
            "gene": "strA",
            "product": "aminoglycoside phosphotransferase",
            "note": "resistance to streptomycin, together with strB",
            "transl_table": "11",
        },
    ),
    Pick(
        "AB109805.1",
        "2674..3510",
        "strB",
        "CDS",
        "CDS",
        {
            "gene": "strB",
            "product": "aminoglycoside phosphotransferase",
            "note": "resistance to streptomycin, together with strA",
        },
    ),
    Pick(
        "AB199789.1",
        "122..595",
        "TrimR",
        "CDS",
        "CDS",
        {
            "gene": "dfrA1",
            "product": "dihydrofolate reductase type I",
            "note": "resistance to trimethoprim; the record calls the gene dfrI",
            "transl_table": "11",
        },
    ),
    Pick(
        "AF030064.1",
        "851..1597",
        "ErmR",
        "CDS",
        "CDS",
        {
            "gene": "ermB",
            "product": "rRNA adenine N-6-methyltransferase",
            "note": "resistance to erythromycin and other macrolides; the record calls it "
            "the erythromycin resistance determinant",
        },
    ),
    # The two wild types the laboratory variants below come from
    Pick(
        "M62653.1",
        "26..742",
        "GFP",
        "CDS",
        "CDS",
        {
            "gene": "GFP",
            "product": "green fluorescent protein",
            "note": "wild type of Aequorea victoria; EGFP and its variants differ in "
            "their codons as well as in their residues",
        },
    ),
    Pick(
        "AF168419.1",
        "93..770",
        "DsRed",
        "CDS",
        "CDS",
        {
            "product": "red fluorescent protein drFP583",
            "note": "wild type of Discosoma sp., the parent of mRFP1",
        },
    ),
    # Red fluorescent proteins, deposited by the laboratory that made them
    Pick(
        "AF506027.1",
        "1..678",
        "mRFP1",
        "CDS",
        "CDS",
        {"product": "monomeric red fluorescent protein", "note": "derived from DsRed"},
    ),
    Pick(
        "AY678264.1",
        "1..711",
        "mCherry",
        "CDS",
        "CDS",
        {"product": "monomeric red fluorescent protein", "note": "derived from mRFP1"},
    ),
    Pick(
        "AY678265.1",
        "1..711",
        "mOrange",
        "CDS",
        "CDS",
        {"product": "monomeric orange fluorescent protein", "note": "derived from mRFP1"},
    ),
    Pick(
        "AY678269.1",
        "1..1431",
        "tdTomato",
        "CDS",
        "CDS",
        {
            "product": "tandem-dimer red fluorescent protein",
            "note": "two copies of dTomato, which is derived from DsRed",
        },
    ),
    # The other variants in daily use, each from the deposit of its authors
    Pick(
        "KM670033.1",
        "1..720",
        "mTurquoise2",
        "CDS",
        "CDS",
        {"product": "mTurquoise2", "note": "cyan variant of GFP, derived from mTurquoise"},
    ),
    Pick(
        "KC295282.1",
        "1..711",
        "mNeonGreen",
        "CDS",
        "CDS",
        {
            "gene": "mNeonGreen",
            "product": "monomeric green fluorescent protein",
            "note": "derived from the yellow protein LanYFP of Branchiostoma lanceolatum, "
            "not from GFP",
        },
    ),
    Pick(
        "EU383029.1",
        "1..702",
        "mKate2",
        "CDS",
        "CDS",
        {
            "product": "far-red fluorescent protein mKate-S158A variant",
            "note": "the record names the variant by its mutation; its authors published "
            "it as mKate2",
        },
    ),
    Pick(
        "KY021423.1",
        "1..>696",
        "mScarlet",
        "CDS",
        "CDS",
        {"product": "mScarlet", "note": "red fluorescent protein, designed residue by residue"},
        partial=True,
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
    # The lac operon record annotates what pGEX-4T-1 carries of it.
    ("lacI", "J01636.1", "79..1161"),
    ("lac operator", "J01636.1", "1246..1266"),
    # Resistance genes of bacterial plasmids travel in integrons, so the same gene is
    # annotated in the records of other integrons by other submitters.
    ("SpecR", "AJ009820.2", "2436..3227"),
    ("SpecR", "AB199789.1", "1272..2060"),
    ("TrimR", "AF203818.1", "84..557"),
    # The other class III promoters of T3, at the first 20 bases of the places the T3
    # genome record annotates (phi6.5 at 17160..17182, phi13 at 25457..25479).
    ("T3 promoter", "NC_003298.1", "17160..17179"),
    ("T3 promoter", "NC_003298.1", "25457..25476"),
)

# An entry with a record whose bases have to contain it somewhere: (entry, accession).
# The annotation of these records is not used. This is the only check for borders that are
# derived rather than annotated, and it shows for the others that the entry turns up in a
# vector of today, not only in the record it was cut from.
PRESENCE_CHECKS = (
    ("ori", "J01566.1"),  # ColE1 itself, which the borders are derived from
    ("ori", "J01749.1"),
    ("ori", "PZ020851.1"),
    ("ori", "OL989372.1"),
    ("M13 ori", "X02513.1"),
    ("lacI promoter", "OL989372.1"),
    ("lacI promoter", "U13853.1"),
    ("lac promoter", "M77789.2"),
    ("lac promoter", "X02513.1"),
    ("lacZ-alpha", "M77789.2"),
    ("lacZ-alpha", "X52328.1"),
    ("lacZ-alpha", "X02513.1"),
    ("T3 promoter", "X52328.1"),
    ("T7 terminator", "OL989372.1"),
    ("CMV enhancer", "PZ020851.1"),
    ("CMV enhancer", "MG840310.1"),
    ("CMV promoter", "U55762.1"),
    ("EF-1-alpha promoter", "MG840310.1"),
    ("U6 promoter", "PX675712.1"),
    ("SV40 promoter", "PZ020851.1"),
    ("SV40 promoter", "U55762.1"),
    ("SV40 promoter", "PX675712.1"),
    ("SV40 early poly(A) signal", "U55762.1"),
    ("BGH poly(A) signal", "PZ020851.1"),
    ("HygR", "OQ753835.1"),
    ("PuroR", "PX675712.1"),
    ("BlastR", "MG840310.1"),
    ("BleoR/ZeoR", "MG840310.1"),
    ("loxP", "OR372646.1"),
    ("mCherry", "OR372646.1"),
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
    if pick.partial:
        if "*" in protein:
            problems.append(f"{pick.name}: a stop codon in a CDS the record cuts off")
    elif not protein.endswith("*") or protein.count("*") != 1:
        problems.append(f"{pick.name}: not one open reading frame ending in a stop codon")
    for feature in annotated:
        expected = feature.qualifier("translation")
        # The start codon is read as M whatever it is (GTG in lacI); compare the rest.
        if expected and protein.removesuffix("*")[1:] != expected[1:]:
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

    print("\nEntries in the bases of records that carry them:")
    for name, accession in PRESENCE_CHECKS:
        where = found.get((name, accession), set())
        failures += not where
        print(f"  {'ok  ' if where else 'FAIL'} {name} in {accession} {', '.join(sorted(where))}")
    return failures


if __name__ == "__main__":
    raise SystemExit(main())
