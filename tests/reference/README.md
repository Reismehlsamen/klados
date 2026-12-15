# Reference constructs

Files in this folder have **known expected values**. Tests compare what the program reads
or computes against these values; the values must come from somewhere other than the code
under test.

Rules:

- Expected values come from open sources only: worked out by hand, literature, REBASE,
  Biopython, EMBOSS, UGENE, or our own lab results. Never from commercial software.
- No proprietary files and no real, unpublished lab data. Only synthetic or public
  sequences.
- Every file is listed below with where it comes from and what is expected of it.
- Never regenerate a reference file with this program's own writer: that would only
  prove the program agrees with itself.

## synthetic_circular.gb / synthetic_circular.embl

Hand-written, 120 bp, circular. The sequence is the start of the *lacZ* alpha fragment
with the pUC multiple cloning site, in twelve blocks of ten bases (also spelled out in
`tests/conftest.py`):

```
  1 ATGACCATGA TTACGCCAAG CTTGCATGCC TGCAGGTCGA CTCTAGAGGA TCCCCGGGTA
 61 CCGAGCTCGA ATTCACTGGC CGTCGTTTTA CAACGTCGTG ACTGGGAAAA CCCTGGCGTT
```

Base composition: 26 A, 34 C, 32 G, 28 T.

Each feature exercises one way a location can be written. The expected sequence is the
feature read 5'→3' on its own strand, derived by hand.

| Feature | Location | Expected sequence | What it checks |
| --- | --- | --- | --- |
| forward block | `11..40` | `TTACGCCAAGCTTGCATGCCTGCAGGTCGA` | 1-based inclusive → 0-based half-open |
| revA | `complement(51..80)` | `GCCAGTGAATTCGAGCTCGGTACCCGGGGA` | reverse strand |
| spans origin | `join(111..120,1..10)` | `CCCTGGCGTTATGACCATGA` | feature across the origin |
| spans origin, reverse | `complement(join(115..120,1..6))` | `GGTCATAACGCC` | across the origin on the reverse strand |
| open start | `<5..25` | `CCATGATTACGCCAAGCTTGC` | open-ended position |
| lacZ-alpha (CDS) | `1..>120` | whole sequence | open-ended position; translation `MTMITPSLHACRSTLEDPRVPSSNSLAVVLQRRDWENPGV` |
| cut site | `60^61` | empty | site between two bases |
| single base | `90` | `A` | single position; note with quotes and line wrap |
| mixed strands | `join(complement(1..5),21..25)` | `GTCATCTTGC` | parts on different strands |
| ordered parts | `order(1..3,7..9)` | `ATGATG` | `order` instead of `join` |

The EMBL file holds the same construct with the first four features, to check that both
formats lead to identical locations.

## pBR322_J01749.1.gb, pUC19_L09137.2.gb, pUC19_M77789.2.gb

Unchanged NCBI GenBank records (no restrictions by NCBI), fetched with E-utilities on
2026-11-17. They serve as references for ORFs, GC content and molecular weight:

- pBR322 (J01749.1, 4,361 bp, circular): the annotated CDS of *tet* (86..1276, 396 aa) and
  *bla* (complement(3293..4153), 286 aa) are found as ORFs with the file's own
  `/translation`. *rop* is annotated from a GTG start (1915..2106); with ATG starts only the
  ORF begins at the ATG upstream (1882..2106, 74 aa). Composition A 983, C 1210, G 1134,
  T 1034, GC 2344/4361.
- pUC19 (L09137.2, 2,686 bp): the current version has only a source feature. *bla*
  (complement(1626..2486)) and *lacZ α* (complement(146..469), 107 aa) are checked by protein
  identity with pBR322 and with the *lacZ* N-terminus of J01636.1. GC 1360/2686.
- pUC19 (M77789.2) is the same plasmid as L09137.2, reverse-complemented and rotated by
  2002 bp. The ORF complement(join(1..127,2664..2686)) of M77789.2 gives the same protein as
  558..707 of L09137.2: an independent check of ORFs across the origin.

## two_fragments.fasta

Hand-written. `frag_A` is the first 80 bases of the construct above, wrapped over two
lines. `frag_B` is `ACGTNNNNRYSWKMACGT` written in lower case, to check case
normalisation and IUPAC ambiguity codes.

## Feature libraries

The standard feature library (`core/annotation/data/standard.json`) is cut out of public
NCBI GenBank records by `tools/build_standard_library.py`. Its reference values are the
annotations of *other* submitters in *other* records: before writing the library, the
script runs it over all 17 records and requires each of these hits at exactly the
annotated place.

| Entry | Taken from | Must be found in (as annotated there) |
| --- | --- | --- |
| AmpR | pGL3-Basic U47295.2 | pGEX-4T-1, pBR322, pKD3, pKD4, pKD46, pUC4K |
| NeoR/KanR | pEGFP-N1 U55762.1 | pEGFP-C1, pKD4 (99.7 %) |
| TcR | pBR322 J01749.1 | pACYC184 |
| EGFP | pEGFP-N1 U55762.1 | pEGFP-C1, as the fusion without stop codon: 613..1330 |
| rrnB terminator, pKD priming sites 1 and 2 | pKD3 AY048742.1 | pKD4 |
| T7 promoter | T7 genome V01146.1, phi10 | five further class III promoters of the T7 genome, at −17..+6 around their annotated transcription starts |

The records themselves are not in the repository; the script downloads them with
`--fetch`. `tests/test_annotation.py` checks the search with constructs built in the
test: copies of an entry placed at known positions, with a known number of changes.

## Restriction enzymes

`tests/test_restriction.py` checks the enzyme data (`core/analysis/data/enzymes.json`, built from
REBASE by `tools/build_enzyme_data.py`) and the cut-site search against:

| Reference | What it checks |
| --- | --- |
| Sites of well-known enzymes as written in REBASE and textbooks (EcoRI G^AATTC, KpnI GGTAC^C, BsaI GGTCTC(1/5), BaeI (10/15)ACNNNNGTAYC(12/7) ...) | data and notation |
| The multiple cloning site of the reference construct, cut positions worked out by hand (HindIII after 18, BamHI after 48, EcoRI after 69 ...) | positions, overhangs, ends |
| Constructed sequences: a BsaI site on either strand, an EcoRI site across the origin, a two-sided cutter, a cut beyond the end of a linear molecule | orientation and edge cases, by hand |
| Biopython `Bio.Restriction` on random sequences, for every enzyme Biopython defines the same way (over 500) | an independent implementation |

Two differences to Biopython are known and checked in the test: Biopython misses a bottom-strand
site that starts at the same base as a top-strand site, and on linear molecules it keeps cuts
whose bottom-strand cut lies beyond an end.

## Virtual digest

`tests/test_digest.py` checks the fragments of a digest (`core/analysis/digest.py`) against:

| Reference | What it checks |
| --- | --- |
| Fragment sizes of the reference construct, worked out by hand from the cut positions above: EcoRI alone opens the 120 bp circle; HindIII + EcoRI give 69 and 51 bp, with BamHI 69, 30 and 21 bp; AluI gives 75 and 45 bp; cut as a linear molecule HindIII + EcoRI give 51, 51 and 18 bp | sizes, order, circular and linear |
| Constructed sequences: a cut exactly at the origin, a two-sided cutter that releases its site, two BsaI sites that release an insert, cuts at the same place, overlapping sites | edge cases, by hand |
| Overhangs read on the strand that protrudes: BsaI in `GGTCTC A CGTA` leaves `CGTA` on one piece and `TACG` on the other; BglI in `GCC AGTC A GGC` leaves `GTC` and `GAC` | the ends of a fragment, by hand |
| Biopython `Bio.Restriction.catalyse` on random sequences, 17 enzymes, linear and circular: the same pieces, base for base | an independent implementation |
| Double digests of random sequences: the sizes that follow from the cut positions Biopython finds for the two enzymes | several enzymes at once |

Where a band ends up on the gel is an approximation and has no reference values;
`tests/test_gui_gel.py` checks the geometry only (the order of the bands, that equal
ratios of length give equal distances, lanes and labels that do not overlap).

## Construct core (joining parts)

`tests/test_cloning_construct.py` checks `core/cloning/construct.py` (parts with ends, which
ends join, the molecule that results). The expected sequences are written out by hand from the
REBASE cut positions (EcoRI G^AATTC, HindIII A^AGCTT, BamHI G^GATCC, BglII A^GATCT, MfeI
C^AATTG, KpnI GGTAC^C, SmaI CCC^GGG); the test comments show how each one is put together.

| Reference | What it checks |
| --- | --- |
| EcoRI/HindIII directional cloning into a hand-made ring: the product is the vector backbone span `AGCTT...G AATT` plus `C` + insert + `A`, one molecule only | sticky ends, one orientation, the span arithmetic |
| BamHI vector with a BglII fragment: both orientations, written out by hand; the new junctions read `GGATCT` and `AGATCC` and neither enzyme finds a site in the product (textbook, checked with the restriction search) | compatible ends of different enzymes, hybrid sites |
| EcoRI end with MfeI end: they join and leave `GAATTG`/`CAATTC`, which neither cuts | different enzymes, same overhang |
| SmaI blunt vector with a blunt insert, in both orientations; one or both sides without phosphate | blunt ends, nicks, refusal without phosphate |
| EcoRI 5' ends cut from a ring and put back; KpnI 3' overhang, cut once from pUC19 and closed again | rings, 3' overhangs |
| A feature across the EcoRI cut of a hand-made ring comes back as two segments across the origin | features across the origin |
| pBR322 (J01749.1) cut with BamHI and SalI (both inside the tet gene) and put together again: the sequence is the original rotated to the first cut, and every feature, tet included, lies where the rotation puts it | features cut at a junction, the whole-ring `source` feature |
| Overhangs of the fragments of pUC19 cut with EcoRI, KpnI, SacI, SmaI, HindIII equal those `core/analysis/digest.py` reports | agreement with the digest |

The expected values do not come from pydna or from any commercial program. pydna (BSD) could serve as
a second route later (`pydna.assembly2`), as a development dependency only.

## Silent mutagenesis

`tests/test_cloning_silent.py` checks `silent_changes` in `core/cloning/mutagenesis.py`. The
expectations come from the standard genetic code (Glu GAA/GAG, Phe TTT/TTC, Lys AAA/AAG, Gly GGN,
Pro CCN, Trp TGG and Met ATG with no second codon) and the REBASE sites EcoRI GAATTC, BamHI GGATCC,
MscI TGGCCA, NdeI CATATG, worked out by hand. Every solution is checked again on an independent
route: the changed record is built with `core.model.replace_bases`, translated with
`translate_feature` and searched with `find_cut_sites`, not with the site counting inside the module
under test.

| Reference | What it checks |
| --- | --- |
| `ATGAAAGAGTTTAAAGGGTAA` (M K E F K G *): GAG TTT becomes GAA TTC, which reads GAATTC; two bases change and the shortest differing stretch is `GTTT` -> `ATTC` | a site put in, the trimmed change, the translation |
| The same gene as its reverse complement, as `complement(1..21)` | a CDS on the bottom strand |
| The same gene with a leading base and `/codon_start=2` | the codon offset of a CDS |
| `AAA GGG` (Lys Gly) with EcoRI: no synonym of either begins GAA, and the flanking bases do not help | a goal the code cannot reach is a message, not an approximation |
| `ATGGAATTCAAAGAATTCGGGTAA` (M E F K E F G *) with two EcoRI sites: each one breaks in its first codon (GAA -> GAG) or its second (TTC -> TTT), so there are four ways of two base changes; over the first site alone there are two ways of one | every site of the stretch, and only those |
| `TGGCCA` (Trp Pro) with MscI: three ways out over both codons, none over the tryptophan alone, where the site reaches out of the stretch | a site that hangs out of the changeable codons |
| `CATATG` over a start codon with NdeI | the first codon of a CDS is left alone |
| A stretch in no CDS, one that starts in front of its CDS, one in two CDS | the reading frame is never guessed |
| pBR322 (J01749.1): the single BamHI site (GGATCC at 375..380) lies inside *tet* (86..1276); one base is enough to remove it, and the Tet protein is unchanged | the real-world case, and that the primers of the change rebuild the molecule |
| Two EcoRI sites in one gene, 60 and 63 bases apart, padded so primers have room: either site breaks in its first codon (GAA -> GAG) or its second (TTC -> TTT), so the ways out span 64 to 70 bases | a change wider than a pair of primers can carry is dropped, and a stretch with none left is refused |

## Ladders

The size ladders (`core/analysis/data/ladders.json`) are written by
`tools/build_ladder_data.py`.

The digest markers are computed from NCBI GenBank records: lambda J02459.1, phiX174
J02482.1, pBR322 J01749.1, pUC19 L09137.2. Lambda is cut as the strain cI857 ind1 Sam7,
the one lambda DNA is sold from: the four base changes that the record annotates for it
are applied first. Without them the HindIII site at 37584 is missing and the digest has
one fragment of 6682 bp instead of 6557 and 125. Before writing, the script requires that
every digest adds up to the length of its molecule and that Biopython finds the same
cuts. `tests/test_ladders.py` then compares with the fragment sizes given in the
literature:

| Ladder | Published sizes (bp) |
| --- | --- |
| lambda / HindIII | 23130, 9416, 6557, 4361, 2322, 2027, 564, 125 |
| lambda / EcoRI | 21226, 7421, 5804, 5643, 4878, 3530 |
| lambda / EcoRI + HindIII | 21226, 5148, 4973, 4268, 3530, 2027, 1904, 1584, 1375, 947, 831, 564, 125 |
| phiX174 / HaeIII | 1353, 1078, 872, 603, 310, 281, 271, 234, 194, 118, 72 |
| pBR322 / MspI | 622, 527, 404, 307, 242, 238, 217, 201, 190, 180, 160 (2x), 147 (2x), 123, 110, 90, 76, 67, 34 (2x), 26 (2x), 15, 9 (2x) |
| pUC19 / MspI | 501, 489, 404, 331, 242, 190, 147, 111, 110, 67, 34 (2x), 26 |

These sizes follow from the published sequences (lambda: Sanger et al. 1982, J. Mol. Biol.
162, 729; phiX174: Sanger et al. 1978, J. Mol. Biol. 125, 225; pBR322: Watson 1988, Gene
70, 399; pUC19: Yanisch-Perron et al. 1985, Gene 33, 103) and are printed in laboratory
manuals and on the data sheets of the suppliers. lambda / BstEII, lambda / PstI,
pBR322 / HaeIII and pBR322 / BstNI have no such list in the tests; they are checked
against Biopython and, where New England Biolabs sells the digest, against its table.

One difference to a supplier's table is known: for lambda / BstEII the product page of
New England Biolabs gives the two end fragments as 8454 and 5686 bp, the computation as
8453 and 5687 bp. BstEII cuts the top strand after bases 5687 and 40049, and Biopython
agrees; the computed sizes are kept (see `REVIEWED` in the script).

The DNA ladders of New England Biolabs are made from plasmids that are not public and
cannot be computed. Their sizes and masses are typed into the script from the table
"Bases" on each product page at www.neb.com (read on 2026-11-12). The script refuses
them unless the masses add up to the amount of DNA the page names and the number of
fragments and the sum of their sizes equal what was worked out on the page itself. The
tests check what the pages say in words: range, number of bands, and which bands are the
bright reference bands.

## Primers

`tests/test_primer.py` checks Tm, structures, binding sites and design
(`core/analysis/primer.py`) against:

| Reference | What it checks |
| --- | --- |
| The documentation of Biopython's `Bio.SeqUtils.MeltingTemp` (module docstring, checked by Biopython's doctests): `CGTTCCAAAGATGTGGGCATGAGCTTAC` melts at 60.32 °C in 50 mM Na+ with 25 nM of each strand, at 60.79 °C with 10 mM Tris in addition (5 mM monovalent), at 67.39 °C with 1.5 mM Mg2+ on top | Tm, salt and Mg2+ correction |
| SantaLucia (1998), PNAS 95, 1460, worked example: CGTTGA/TCAACG has ΔG°37 = -5.35 kcal/mol in 1 M NaCl | nearest-neighbour parameters, initiation terms |
| Biopython `Tm_NN` with the SantaLucia 1998 table (`DNA_NN3`) and salt correction 5 on 300 random primers of 12 to 90 bases under random conditions, and on a self-complementary oligo | an independent implementation of the same formula; must agree within 0.01 °C |
| Constructed primers: a G·C stem around a loop (hairpin), complementary 3' ends (3' dimer), a primer with its own complement (heterodimer near its Tm) | structures, by reasoning; the values themselves are primer3's |
| pBR322 (J01749.1): primers cut from *tet* (86..105, and the reverse primer on 1257..1276), with a BamHI tail, with mismatches, across the origin, at the end of a linear piece | binding sites, worked out by hand |
| The pattern search (`core/analysis/search.py`) on random templates with repeats and inverted copies | perfectly matching sites, an independent implementation |
| Primers designed by primer3 on pBR322, around 1001..1500, across the origin and at the ends of *tet* | that each primer is the template at its place, that the product runs between them, that the Tm primer3 aims for is the Tm the program shows |

The Tm a polymerase supplier recommends for annealing follows the supplier's own rules
for its buffer and is no reference here.

## Polymerase profiles

`tests/test_polymerase.py` checks the profiles that come with the program
(`core/analysis/polymerase.py`) against the suppliers' public product protocols, read on
2026-11-18. They are statements about laboratory products, not values from software; the
Tm of the suppliers' online calculators is no reference.

| Profile | Protocol | What is checked |
| --- | --- | --- |
| GoTaq Master Mix | Promega 9PIM712 (9/21), G2 Green/Colorless sheets (4/18) | 2X: 3 mM MgCl2, 400 uM each dNTP, so 1.5 mM and 0.8 mM total at 1X; start annealing about 5 °C below the lower Tm |
| GoTaq G2 Hot Start Master Mix | Promega 9PIM742 and the Colorless sheet (4/18) | 2X: 4 mM MgCl2, so 2 mM at 1X; same rule |
| Pfu DNA Polymerase (Promega) | Promega 9PIM774 (4/24) | 10X: 200 mM Tris, 100 mM KCl, 100 mM (NH4)2SO4, 20 mM MgSO4, so 40 mM monovalent (K+ + NH4+ + Tris/2) and 2 mM Mg2+ at 1X; no annealing rule, 42-65 °C |
| Q5 High-Fidelity | NEB E0555 manual (5.0_7/25) | 2 mM Mg2+, 200 uM each dNTP, 0.5 uM primers; Ta 3 °C above the lower Tm, 50-72 °C |

The Tm under each profile is compared with Biopython `Tm_NN` given the buffer as Biopython
takes it (Na, K, Tris, Mg, dNTPs), which also checks how the Pfu buffer is turned into
monovalent cations.

## Still missing

Real-world files. Public plasmids such as pUC19 from NCBI or Addgene can be added here.

## Secondary structure (`tests/test_structure.py`)

No file. Two independent kinds of expectation:

**Yeast tRNA-Phe** (`GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCACCA`) folds
into its cloverleaf, known from the crystal structures (Kim et al. 1974, Robertus et al. 1974;
PDB 1EHZ): acceptor stem 1–7/66–72, D stem 10–13/22–25, anticodon stem 27–31/39–43, T stem
49–53/61–65, ACCA unpaired:
`(((((((..((((........)))).(((((.......))))).....(((((.......))))))))))))....`

**Two hairpins**, free energies added up by hand from published nearest neighbour tables, at 37 °C
and the standard 1021 mM Na⁺, in kcal/mol:

| Sequence | Terms and where they come from | Expected ΔG |
| --- | --- | --- |
| RNA `GGGGAAACCCC`, `((((...))))` | 3 × stack GG/CC −3.30 and hairpin loop of 3 +5.40, no terminal mismatch for loops of three: Turner 2004 as tabulated in ViennaRNA 2.8.0, `rna_turner2004.par`. Biopython's `RNA_NN2` (Xia et al. 1998, the same helix set) gives −3.25 for the stack. | −4.50 |
| DNA `GGGGTTTCCCC`, `((((...))))` | 3 × stack GG/CC −1.83 from Biopython's `DNA_NN3` (SantaLucia 1998 unified, ΔH −8.0, ΔS −19.9) and hairpin loop of 3 +3.40 from ViennaRNA 2.8.0, `dna_mathews2004.par` | −2.08 |

ViennaRNA's parameter files are in its source package as `src/ViennaRNA/static/misc/*.hex`. The RNA
hairpin is exact; ViennaRNA's DNA stack is −1.80 and gives −2.0, inside the tolerance of 0.15.

## Ligation

`tests/test_cloning_ligation.py` checks `core/cloning/ligation.py` on the hand-made rings of the construct
core tests; expected sequences are written out by hand from the REBASE cut positions, the amounts come from
NEB's `pmol = ng * 1000 / (bp * 650)` (NEBuilder manual E2621: 50 ng of 5000 bp about 0.015 pmol, of 500 bp
about 0.15 pmol).

| Reference | What it checks |
| --- | --- |
| EcoRI/HindIII: one directed product, no empty vector, no advice to dephosphorylate | two incompatible ends |
| EcoRI alone: both orientations, the closed vector, four tandem products on request; dephosphorylated vector | one enzyme, closing, dephosphorylation |
| BamHI vector, BglII insert: both orientations, `GGATCT`/`AGATCC` not cut by either, the closed vector has its BamHI site back | compatible ends of different enzymes |
| SmaI blunt: both orientations; a PCR insert without phosphate makes dephosphorylation prevent the product | blunt ends, phosphate |
| A-tailed insert with T-tailed vector: both orientations, no closing, note on the one-base overhang | TA |
| Insert whose one end fits: only a linear molecule; nothing fits: no product and the ends named; three-fragment ligation | linear product, errors |
| 50 ng of 5000 bp and of 500 bp; 4 kb vector 50 ng with 1 kb insert at 3:1 is 37.5 ng | amounts |

`tests/test_cloning_ends.py` checks `Part.blunted`, `Part.tailed` and `construct.mismatch` (the treatment of
ends before a ligation) by hand-written sequences; `tests/test_gui_ligation.py` runs the dialog on them, with
the same NEB amounts.

| Reference | What it checks |
| --- | --- |
| EcoRI end filled in on both sides ligates to `GAATTAATTC` (`CCCGAATTCAAAA` gives a 17 bp ring) | fill-in of a 5' overhang keeps the span and the phosphate |
| HindIII ends filled in ligate to `AAGCTAGCTT`, which contains NheI `GCTAGC` | the known fill-in hybrid site |
| Trimming a 3' or 5' overhang removes exactly its bases; features on them are clipped or gone | trimming |
| A blunt end cannot be filled in or trimmed; only a 5' overhang can be filled in | refused treatments |
| Blunt/overhang, 5'/3', 2 against 4 bases, `AGCT` against `AATT`: each has its own reason code | why two ends do not fit |
| A-tailing `GGATCC` gives the span `TGGATCCA`, an A protruding at both 3' ends; a T-tailed vector takes an A-tailed insert but not itself | the one-base 3' tail of TA cloning |
| Only a blunt end takes a tail, and only one unambiguous base | refused tails |
| 4000 bp vector 50 ng, 1000 bp insert at 3:1: 37.5 ng, 0.0192 and 0.0577 pmol; at 1:1 12.5 ng | amounts shown in the dialog |

## alphafold_gfp_summary.json

The answer of AlphaFold DB (EMBL-EBI, CC BY 4.0) on 2026-12-09 to
`https://alphafold.ebi.ac.uk/api/sequence/summary?id=f4ab4243622ddcc76e0b9b6d249b172a&type=md5`,
cut down to the fields `core/io/alphafold_db.py` reads. The checksum is the one AlphaFold DB gives for GFP
(UniProt P42212); two UniProt entries have this sequence.

## pDONRamp_GQ231553.1.gb

Unchanged NCBI GenBank record (no restrictions by NCBI), fetched with E-utilities on 2026-12-15. A donor
vector for Gateway BP, 5,406 bp, circular, submitted 2009 by J. Song. Its submitter annotated
`misc_recomb 374..605` as `attP1`, `misc_recomb complement(2558..2789)` as `attP2`, and the genes `ccdB`,
`cmR` and `ampR`; the two sites lie in opposite directions around `ccdB`, as every Gateway vector has them.
It is the only `attP` source this project uses: `core/cloning/gateway.py` holds no `attP`, `attL` or `attR`
sequence at all; the module docstring says why.

## Gateway (`tests/test_cloning_gateway.py`)

`attB1` and `attB2` are the 25 bases Hartley et al. 2000 (Genome Res 10:1788, doi:10.1101/gr.143000,
PMC310948) print in their methods. `attP1` and `attP2` are cut out of the file above by the positions its
submitter annotated. `attL` and `attR` are then worked out **by hand** from those four, with the rule that
the reaction swaps inside the seven-base overlap: `attL = attP-left + overlap + attB-right` and
`attR = attB-left + overlap + attP-right`. The overlap sits eight bases into `attB` and 82 bases into
`attP`, so the arithmetic gives 99 and 158 bases.

| Reference | What it checks |
| --- | --- |
| `attL` 99 bases, `attR` 158, and 99 + 158 == 25 + 232 | the reaction loses and gains no base |
| `attL1` ends with `GTACAAAAAAGCAGGCT` (the end of `attB1`), `attL2` with `GTACAAGAAAGCTGGGT`, and `attL1` begins `AAATAATGATTTTATTTTGACTGATAGTGACCTGTTCGTTGCAAC` | the crossover is in the overlap, as the research notes predicted |
| `GTACAAA` stands three times in pDONRamp but only one site is found | the 15-base core, against the mirror of a site in its own reverse complement |
| `attB`, `attP`, `attL`, `attR` of the same number are told apart | the kind follows from the flanks alone |
| The BP products against `donor[2700:] + donor[:462] + insert[19:159]` and the three pieces of the insert around `donor[462:2700]`, cut out with plain slicing | both molecules, base for base |
| BP of a circular `attB` plasmid, then LR of its two products, gives back the plasmid and the donor | the round trip; the expectation is the input, not a second run of the same calculation |
| `ccdB` lands in the byproduct, the gene in the clone, and the halves of `attP1` are partial (`<`/`>`) | features carried over |
| Two donors, an LR on the molecules of a BP, one site only, two sites the same way round, one site twice | every reason a reaction fails, each with its own code |
| The primer tails are `GGGGACAAGTTTGTACAAAAAAGCAGGCT` and `GGGGACCACTTTGTACAAGAAAGCTGGGT`, and their product carries `attB1` and `attB2` | the four G and the sites, as Hartley prints them |
| Either molecule reverse-complemented gives the very same clone | which strand a file was written on is no part of the reaction |
| Two molecules named alike that annotate their site alike keep two partial features | a crossover makes a new site, it never joins the old annotation again |
| `attB2` left and reading leftwards, `attB1` right and reading rightwards | the primers swapped: nothing lies between the crossovers |
