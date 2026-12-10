# Klados

Desktop software for molecular cloning and sequence analysis, for Windows 10/11 (developed on macOS).
It covers the everyday work of a molecular biology lab: looking at and annotating plasmids, designing
and checking primers, planning clonings, digests and gels, and aligning Sanger reads.

> **Status: alpha (version 0.1.0).** Not released yet. Calculations are tested against published
> reference values (`tests/reference/`), but not everything has been confirmed at the bench. Check
> results that matter before you order oligos or run an experiment; see the disclaimer below.

*Klados* comes from Greek *klados*, "branch" or "twig"; the word "clone" derives from Greek *klōn*,
likewise "twig". Until December 2026 the project was called Virga.

## What it does

- **Files:** reads GenBank, FASTA, EMBL, SnapGene and Clone Manager sequence files, Sanger
  chromatograms (`.ab1`) and FASTQ reads; saves as GenBank or FASTA. One tab per file. Nothing is dropped silently: what
  cannot be kept is reported as a warning.
- **Views:** circular and linear map, double-stranded sequence view with features and translation,
  feature table; map export, printing and a map editor for figures. Stays fluid up to about 200 kb.
- **Editing:** bases and features, with undo and redo; search with IUPAC codes and mismatches; feature
  libraries (a standard library cut from public GenBank records is included).
- **Restriction analysis:** enzymes from REBASE, Dam/Dcm methylation, virtual digest and gel with
  markers, custom enzyme sets and markers.
- **ORFs, composition, translation** of features.
- **Primers:** primer list of the lab, binding sites on the map, Tm (SantaLucia 1998) under the buffer of
  a polymerase profile, annealing temperature, hairpins and dimers, mis-priming check on the whole
  template, primer design with Primer3, sequencing primers along a construct.
- **Cloning:** primers for restriction cloning (with protective bases), Gibson/HiFi overlaps and
  Q5-style site-directed mutagenesis; ligation and Golden Gate in the library code.
- **Sequencing and alignments:** Sanger reads against the expected sequence (both directions, across
  the origin, with chromatogram and a list of differences), pairwise alignment of DNA and protein,
  multiple alignment with MAFFT.
- **History:** the construction history of a plasmid is kept in the GenBank `COMMENT`.

## Install and run

Klados is not on PyPI yet. Python 3.12 or newer.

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

## Layout

| Path | Content |
| --- | --- |
| `core/` | Domain logic without any user interface: model, file formats, analysis, cloning, alignment. Never imports Qt. |
| `gui/` | The PySide6 user interface |
| `tests/` | pytest; `tests/reference/` holds constructs with known expected values |
| `installer/` | PyInstaller build and Inno Setup script |
| `tools/` | Scripts that build the data files from public sources, sample files, measurements |

## Licence

Copyright (C) 2026 Paul Abel.

Klados is free software under the **GNU General Public License, version 3 or (at your option) any later
version**; see [LICENSE](LICENSE). Third-party components and data are listed in
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

As permitted by section 7(b) of the GPL, modified versions must keep this copyright notice and the
attribution "Klados by Paul Abel" in their source code.

**Disclaimer.** Klados is research software and comes with no warranty, as stated in the licence. A wrong
melting temperature or overhang can cost weeks in the lab, so verify what matters.

SnapGene, Clone Manager and other product names are trademarks of their owners and are used only to
describe file formats. Klados is not affiliated with them and contains none of their code, texts, icons
or layouts.
