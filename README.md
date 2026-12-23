# Klados

Desktop software for molecular cloning and sequence analysis, for Windows 10/11 and macOS.
It covers the everyday work of a molecular biology lab: looking at and annotating plasmids, designing
and checking primers, planning clonings, digests and gels, and aligning Sanger reads.

> **Status: alpha.** Calculations are tested against published reference values (`tests/reference/`),
> but not everything has been confirmed at the bench. Check results that matter before you order
> oligos or run an experiment; see the disclaimer below.

![A plasmid map with the sequence below it and the enzymes that cut once](images/map-and-enzymes.png)

*Klados* comes from Greek *klados*, "branch" or "twig"; the word "clone" derives from Greek *klōn*,
likewise "twig". Until December 2026 the project was called Virga.

## Download

The downloads are attached to the versions under [Releases](https://github.com/Reismehlsamen/klados/releases):
a setup program for Windows and a disk image for the Mac. Some versions have only one of the two; then take the
newest version that has yours.

For Windows 10 and 11: the setup program `Klados-<version>-setup.exe`. It installs for the current user, without
administrator rights. It is not signed, so Windows SmartScreen may warn before the first start; choose
"More info", then "Run anyway".

For Macs with an Apple processor and macOS 14.4 or newer: the disk image `Klados-<version>-macos-arm64.dmg`.
Open it and drag Klados to Applications. It is not signed by a registered developer, so macOS refuses the first
start; then allow it under System Settings > Privacy & Security ("Open Anyway"). MAFFT, which the multiple
alignment needs, does not come with it; with [Homebrew](https://brew.sh), `brew install mafft` installs it.

## What it does

- **Files:** reads GenBank, FASTA, EMBL, SnapGene and Clone Manager sequence files, Sanger
  chromatograms (`.ab1`) and FASTQ reads; saves as GenBank or FASTA. One tab per file. Nothing is dropped silently: what
  cannot be kept is reported as a warning.
- **Folders:** search a folder of sequence files for names, features or bases; annotate or convert all its
  files in one run.
- **Views:** circular and linear map, double-stranded sequence view with features and translation,
  feature table; printing, and a map editor to adjust colours, type and labels before exporting the map as
  PNG, SVG or PDF. Stays fluid up to about 200 kb.
- **Editing:** bases and features, with undo and redo; search with IUPAC codes and mismatches; feature
  libraries (a standard library cut from public GenBank records is included).
- **Restriction analysis:** enzymes from REBASE, Dam/Dcm methylation, virtual digest and gel with
  markers, custom enzyme sets and markers.
- **ORFs, composition, translation** of features, a check for broken reading frames, and the GC content
  along the sequence.
- **Primers:** primer list of the lab (import and export as CSV), binding sites on the map, primer design, Tm (SantaLucia
  1998), hairpins and dimers with Primer3 under the buffer of a polymerase profile; annealing temperature,
  mis-priming check on the whole template, sequencing primers along a construct.
- **Cloning:** primers for restriction cloning (with protective bases), Gibson/HiFi overlaps and
  Q5-style site-directed mutagenesis, including silent changes that add or remove a site; ligation
  (also TA/TOPO), Golden Gate, and PCR simulation with primer overhangs.
- **Secondary structure** of DNA and RNA with ViennaRNA.
- **Sequencing and alignments:** Sanger reads against the expected sequence (both directions, across
  the origin, with chromatogram and a list of differences), pairwise alignment of DNA and protein,
  multiple alignment with MAFFT.
- **History:** the construction history of a plasmid is kept in the GenBank `COMMENT`.

| | |
| --- | --- |
| ![The linear map with cut sites, the sequence translated in three frames and a search](images/sequence-and-translation.png) | ![A virtual digest of the plasmid on a gel between two markers](images/digest-and-gel.png) |

## Run from source

Klados is not on PyPI. Python 3.12 or newer.

```bash
python -m venv .venv
.venv/bin/python -m pip install -e ".[dev,build]"   # on Windows: .venv\Scripts\python

.venv/bin/python -m gui                              # start, optionally with a file path
.venv/bin/python -m pytest                           # tests
.venv/bin/ruff check . && .venv/bin/ruff format .
```

The interface is in English and German; `python tools/update_translations.py --release` builds the German
texts, without it the program is in English. A Windows installer (per user, no administrator
rights) is built on Windows with [Inno Setup](https://jrsoftware.org/isinfo.php):

```bash
python installer/build.py --installer
```

On a Mac the same command builds a disk image with `Klados.app` for that Mac's processor. It needs a Python from
conda, whose packages hold the licence texts of the C libraries in the app.

## Layout

| Path | Content |
| --- | --- |
| `core/` | Domain logic without any user interface: model, file formats, analysis, cloning, alignment. Never imports Qt. |
| `gui/` | The PySide6 user interface |
| `tests/` | pytest; `tests/reference/` holds constructs with known expected values |
| `installer/` | PyInstaller build, Inno Setup script and Mac disk image |
| `tools/` | Scripts that build the data files from public sources, sample files, measurements |

## Licence

Copyright (C) 2026 Paul Abel.

Klados is free software under the **GNU General Public License, version 3 or (at your option) any later
version**; see [LICENSE](LICENSE). Third-party components and data are listed in
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

As permitted by section 7(b) of the GPL, modified versions must keep this copyright notice and the
attribution "Klados by Paul Abel" in their source code.

The GPL covers the code, not the data of others that come with it: ask REBASE, New England Biolabs and
Promega before you use their data commercially. ViennaRNA, which the setup program and the Mac app
bring for secondary structures, may be passed on only free of charge.

**Disclaimer.** Klados is research software and comes with no warranty, as stated in the licence. A wrong
melting temperature or overhang can cost weeks in the lab, so verify what matters.

SnapGene, Clone Manager and other product names are trademarks of their owners and are used only to
describe file formats. Klados is not affiliated with them and contains none of their code, texts, icons
or layouts.
