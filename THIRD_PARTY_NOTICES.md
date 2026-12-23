# Third-party notices

Klados itself is licensed under the GNU General Public License, version 3 or (at your option) any
later version; see [LICENSE](LICENSE). This file lists what else it uses, builds on or ships, with the
licences as far as they were checked. Where something is not settled yet it says so.

Nothing here is legal advice.

## Python packages (installed with Klados)

| Package | Licence | Use |
| --- | --- | --- |
| PySide6-Essentials and shiboken6 (Qt for Python, Qt 6) | LGPL-3.0-only OR GPL-2.0-only OR GPL-3.0-only | User interface. Used under the LGPL-3.0 / GPL-3.0. |
| Biopython | Biopython License Agreement (also available under the 3-clause BSD licence) | File formats, sequence objects, restriction enzyme data for cross-checks, substitution matrices |
| NumPy (through Biopython) | BSD-3-Clause | |
| primer3-py (bundles Primer3) | GPL-2.0-or-later | Melting temperatures, hairpins and dimers, primer design. This is why Klados is GPL; "or later" allows distribution under GPL-3.0. |
| pyopal (bundles Opal) | MIT | Protein search: local alignment of library proteins against the six translated reading frames |
| scoring-matrices, archspec (through pyopal) | MIT; Apache-2.0 OR MIT | |

## Programs called as separate processes

| Program | Licence | Use |
| --- | --- | --- |
| MAFFT 7.526 | Core: BSD. The Windows package also contains parts of MSYS (GPL). | Multiple alignment. Not linked. The Windows installer bundles the official package unchanged; see [installer/MAFFT-LICENSE.txt](installer/MAFFT-LICENSE.txt) for the licence text, the checksum and the places to get the sources (MAFFT and MSYS2). Katoh & Standley (2013) Mol Biol Evol 30:772-780. |
| `klados-fold` with [ViennaRNA](https://www.tbi.univie.ac.at/RNA/) | ViennaRNA's own licence, in the setup and the Mac app as `klados-fold/LICENSE-ViennaRNA.txt` | Secondary structures. Lorenz et al. (2011) Algorithms Mol Biol 6:26; Institute for Theoretical Chemistry, University of Vienna. |

**ViennaRNA may not be sold.** Its licence permits any use, commercial use included, but redistribution
only without a fee (other than media costs) and with credit to its authors. This also holds for a setup
program or a disk image that contains `klados-fold`; without that folder Klados is under the GPL alone and works, except
for secondary structures. Who wants to put ViennaRNA into a commercial product has to ask its authors.

`klados-fold` consists of `core/analysis/structure.py`, ViennaRNA and the Python runtime, without the rest
of Klados or Primer3. That file carries an additional permission under section 7 of the GPL for it. The
source code of Klados does not contain ViennaRNA and does not install it (only the extra `build` does).

ViennaRNA itself contains NAVIEW (copied by permission of Robert E. Bruccoleri, not for commercial purposes),
parts of the Cephes Math Library, C Thread Pool, a JSON library, a Python file wrapper, LIBSVM and dlib; their notices are in
`klados-fold/VIENNARNA-THIRD-PARTY.txt`.

## Fonts (bundled in `gui/fonts/`)

| Font | Licence |
| --- | --- |
| Hanken Grotesk | SIL Open Font License 1.1, see `gui/fonts/OFL-HankenGrotesk.txt` |
| Red Hat Mono | SIL Open Font License 1.1, see `gui/fonts/OFL-RedHatMono.txt` |

## Build tools

PyInstaller (GPL-2.0-or-later with the bootloader exception) builds the application folder for Windows and
the app for macOS, which then contain its bootloader and the Python runtime (PSF License). Inno Setup builds
the setup program.
The application folder holds the licence texts of these packages, of PyInstaller and of Python in
`licences/`; Qt for Python ships none, so the folder has the LGPL-3.0 text for it
(`installer/LGPL-3.0.txt`), and for the code of others compiled into Qt (FreeType, HarfBuzz, PCRE2, libpng,
libjpeg-turbo, libtiff, libwebp and more) `installer/QT-THIRD-PARTY.txt`; this software is based in part on the
work of the Independent JPEG Group and of the FreeType Team. On macOS both lie in `Klados.app/Contents/Resources`, with the licence texts of
the C libraries that Python brings there: bzip2, Expat, libffi, libmpdec, OpenSSL, SQLite, XZ Utils (liblzma)
and zlib.

## Data shipped with Klados

The GPL covers Klados's own code. It gives no rights in the data of others listed here. The owners of the
first three rows have **not confirmed** that their data may be passed on. **Ask them before you use these
data commercially or pass them on**: REBASE (rebase.neb.com), New England Biolabs, Promega. The data files
can be created again from the public sources with the scripts in `tools/`.

| File | Source | Note |
| --- | --- | --- |
| `core/analysis/data/enzymes.json`, `methylation.json` | REBASE (Roberts et al., Nucleic Acids Res. 2023, doi:10.1093/nar/gkac975), Dam/Dcm sensitivity gaps filled from the literature | REBASE carries a copyright notice and names no licence for redistribution of derived files. |
| `core/analysis/data/ladders.json` | Digest markers computed from NCBI GenBank records; band sizes and masses of the New England Biolabs DNA ladders from the public product pages of NEB | Facts about laboratory products, not software content. Product names are trademarks of NEB and are used descriptively. |
| Polymerase profiles (buffers and annealing rules) | Public product protocols of Promega (GoTaq, Pfu) and New England Biolabs (Q5) | As above; product names are trademarks of their owners. |
| `core/annotation/data/standard.json` | Cut from public NCBI records (GenBank submissions and the RefSeq entry NC_003298.1) at the places their submitters annotated, or at borders derived from those places; each entry names its accession number and the borders. Which record holds the reference sequence of a bacterial resistance gene is taken from the AMRFinderPlus Reference Gene Catalog (NCBI) | NCBI places no restrictions on the use of GenBank data; submitters may claim rights of their own. RefSeq records are curated by NCBI, a US agency. |
| `core/annotation/data/proteins.json` | Protein sequences: 25 entries from UniProtKB/Swiss-Prot (The UniProt Consortium), 9 engineered fluorescent proteins translated from the GenBank deposits of their authors; each entry names its accession | CC BY 4.0: credit UniProt when the data is shipped (info window). Built by `tools/build_protein_library.py`. |
| `tests/reference/alphafold_gfp_summary.json` | Answer of the AlphaFold Protein Structure Database (EMBL-EBI, Google DeepMind; Varadi et al., Nucleic Acids Res. 2024, doi:10.1093/nar/gkad1011) | CC BY 4.0 |
| `tests/reference/` | pBR322 (J01749.1) and pUC19 (L09137.2, M77789.2) from NCBI GenBank; the other files are synthetic | |

## Trademarks

SnapGene, Clone Manager, Benchling, Geneious, Promega, GoTaq, NEB, Q5 and other names are trademarks
of their owners. Klados reads some of these programs' file formats and names products only to describe
what is meant. It is not affiliated with, endorsed by or derived from any of them; no code, text, icon
or layout of such software was taken.
