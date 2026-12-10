"""Build the size ladders for the virtual gel.

    python tools/build_ladder_data.py --fetch records.gb   download the records, then build
    python tools/build_ladder_data.py records.gb           build from records fetched before

Two kinds of ladders are written to ``core/analysis/data/ladders.json``.

**Digest markers** are computed. Lambda, phiX174, pBR322 and pUC19 DNA are cut with one or
two enzymes by the program's own digest, from the GenBank records, so no table of sizes
is typed in for them.

Lambda needs one step more. GenBank J02459 is the wild type, but the lambda DNA one can
buy comes from the strain cI857 ind1 Sam7, and the ind1 mutation creates a HindIII site
that the wild type lacks. The record itself lists the base changes of that strain as
``variation`` features; they are applied before cutting, after checking that each of
them really is annotated in the record.

Checked before anything is written:

- The sizes of every digest add up to the length of its molecule.
- Biopython (``Bio.Restriction``, another implementation with its own copy of REBASE)
  finds the same cuts in every molecule.
- Where New England Biolabs sells the same digest, its table of fragments must agree,
  apart from differences that were looked at and are listed in ``REVIEWED``.

**The DNA ladders of New England Biolabs** cannot be computed: they are made from
plasmids that are not public. ``NEB_LADDERS`` holds their bands as typed in from the
table "Bases" on each product page at www.neb.com. The masses of a ladder must add up to
the amount of DNA the page gives them for, and the number of fragments and the sum of
their sizes must be the ones worked out on the page when it was read; both guard against
typing errors.

Left out on purpose: the Supercoiled DNA Ladder (supercoiled plasmids do not run like
linear fragments) and the markers for pulsed-field gels.

``tests/test_ladders.py`` compares the digests with the fragment sizes given in the
literature. The GenBank records stay out of the repository.
"""

from __future__ import annotations

import argparse
import sys
import urllib.request
from dataclasses import dataclass
from itertools import pairwise
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from core.analysis import digest, rebase_enzymes  # noqa: E402
from core.analysis.ladder import Ladder, ladders_to_json  # noqa: E402
from core.io import read_file  # noqa: E402
from core.model import SequenceRecord  # noqa: E402

OUTPUT = PROJECT_ROOT / "core" / "analysis" / "data" / "ladders.json"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

# --------------------------------------------------------------------------- NEB

NEB_READ_ON = "2026-11-12"


@dataclass(frozen=True)
class NebLadder:
    """A ladder as its product page describes it.

    ``bands`` has one entry per row of the table: the mass of the band in ng and the
    fragments that run in it. ``load`` is the amount of DNA in ng the masses are given
    for. ``check`` is the number of fragments and the sum of their sizes.
    """

    name: str
    product: str
    same_bands: tuple[str, ...]
    load: int
    bands: tuple[tuple[int, tuple[int, ...]], ...]
    check: tuple[int, int]


NEB_LADDERS = (
    NebLadder(
        "NEB 1 kb Plus DNA Ladder",
        "1 kb Plus DNA Ladder (N3200)",
        (
            "Quick-Load (N0469)",
            "Quick-Load Purple (N0550)",
            "TriDye (N3270)",
            "for Safe Stains (N0559)",
        ),
        1000,
        (
            (40, (10002,)),
            (40, (8001,)),
            (48, (6001,)),
            (40, (5001,)),
            (32, (4001,)),
            (120, (3001,)),
            (40, (2017,)),
            (57, (1517,)),
            (45, (1200,)),
            (122, (1000,)),
            (34, (900,)),
            (31, (800,)),
            (27, (700,)),
            (23, (600,)),
            (124, (500, 517)),
            (49, (400,)),
            (37, (300,)),
            (32, (200,)),
            (61, (100,)),
        ),
        (20, 46758),
    ),
    NebLadder(
        "NEB 1 kb DNA Ladder",
        "1 kb DNA Ladder (N3232)",
        ("Quick-Load (N0468)", "Quick-Load Purple (N0552)", "TriDye (N3272)"),
        500,
        (
            (42, (10002,)),
            (42, (8001,)),
            (50, (6001,)),
            (42, (5001,)),
            (33, (4001,)),
            (125, (3001,)),
            (48, (2000,)),
            (36, (1500,)),
            (42, (1000,)),
            (21, (517,)),
            (21, (500,)),
        ),
        (11, 41524),
    ),
    NebLadder(
        "NEB 100 bp DNA Ladder",
        "100 bp DNA Ladder (N3231)",
        ("Quick-Load (N0467)", "Quick-Load Purple (N0551)", "TriDye (N3271)"),
        500,
        (
            (45, (1517,)),
            (35, (1200,)),
            (95, (1000,)),
            (27, (900,)),
            (24, (800,)),
            (21, (700,)),
            (18, (600,)),
            (97, (500, 517)),
            (38, (400,)),
            (29, (300,)),
            (25, (200,)),
            (48, (100,)),
        ),
        (13, 8734),
    ),
    NebLadder(
        "NEB 50 bp DNA Ladder",
        "50 bp DNA Ladder (N3236)",
        ("Quick-Load Purple (N0556)",),
        1000,
        (
            (103, (1350,)),
            (70, (916,)),
            (58, (766,)),
            (54, (700,)),
            (50, (650,)),
            (46, (600,)),
            (42, (550,)),
            (76, (500,)),
            (34, (450,)),
            (31, (400,)),
            (27, (350,)),
            (46, (300,)),
            (57, (250,)),
            (107, (200,)),
            (46, (150,)),
            (69, (100,)),
            (84, (50,)),
        ),
        (17, 8282),
    ),
    NebLadder(
        "NEB Low Molecular Weight DNA Ladder",
        "Low Molecular Weight DNA Ladder (N3233)",
        ("Quick-Load Purple (N0557)",),
        500,
        (
            (42, (766,)),
            (27, (500,)),
            (20, (350,)),
            (33, (300,)),
            (27, (250,)),
            (110, (200,)),
            (33, (150,)),
            (43, (100,)),
            (58, (75,)),
            (63, (50,)),
            (43, (25,)),
        ),
        (11, 2766),
    ),
    NebLadder(
        "NEB Ultra Low Range DNA Ladder",
        "TriDye Ultra Low Range DNA Ladder (N0558)",
        (),
        500,
        (
            (49, (700,)),
            (46, (650,)),
            (28, (400,)),
            (63, (300,)),
            (28, (200,)),
            (11, (150,)),
            (14, (100,)),
            (21, (75,)),
            (70, (50,)),
            (10, (35,)),
            (16, (25,)),
            (19, (15,)),
            (125, (10,)),
        ),
        (13, 2710),
    ),
    NebLadder(
        "NEB 1 kb Extend DNA Ladder",
        "Quick-Load 1 kb Extend DNA Ladder (N3239)",
        (),
        500,
        (
            (30, (48502,)),
            (15, (20066,)),
            (15, (19871,)),
            (45, (15000,)),
            (33, (10002,)),
            (33, (8001,)),
            (40, (6001,)),
            (33, (5001,)),
            (26, (4001,)),
            (100, (3001,)),
            (37, (2000,)),
            (27, (1500,)),
            (33, (1000,)),
            (18, (517,)),
            (17, (500,)),
        ),
        (15, 144963),
    ),
    NebLadder(
        "NEB Fast DNA Ladder",
        "Fast DNA Ladder (N3238)",
        (),
        500,
        (
            (36, (10002,)),
            (36, (5001,)),
            (36, (3001,)),
            (38, (2000,)),
            (28, (1500,)),
            (108, (1000,)),
            (43, (766,)),
            (40, (500,)),
            (33, (300,)),
            (41, (150,)),
            (61, (50,)),
        ),
        (11, 24270),
    ),
    NebLadder(
        "NEB PCR Marker",
        "PCR Marker (N3234)",
        (),
        300,
        ((62, (766,)), (40, (500,)), (48, (300,)), (61, (150,)), (89, (50,))),
        (5, 1766),
    ),
    NebLadder(
        "NEB λ DNA-Mono Cut Mix",
        "Lambda DNA-Mono Cut Mix (N3019)",
        (),
        500,
        (
            (100, (48502,)),
            (79, (38416,)),
            (69, (33498,)),
            (62, (29946,)),
            (51, (24508,)),
            (49, (23994,)),
            (35, (17053,)),
            (31, (15004,)),
            (21, (10086,)),
            (3, (1503,)),
        ),
        (10, 242510),
    ),
)

# fmt: off
PBR322_MSPI = (
    622, 527, 404, 307, 242, 238, 217, 201, 190, 180, 160, 160, 147, 147, 123, 110,
    90, 76, 67, 34, 34, 26, 26, 15, 9, 9,
)
# fmt: on
# The digests that NEB sells too, with the fragments its product pages list.
NEB_DIGESTS = {
    "λ DNA / HindIII": (
        "Lambda DNA-HindIII Digest (N3012)",
        (23130, 9416, 6557, 4361, 2322, 2027, 564, 125),
    ),
    "λ DNA / BstEII": (
        "Lambda DNA-BstEII Digest (N3014)",
        (8454, 7242, 6369, 5686, 4822, 4324, 3675, 2323, 1929, 1371, 1264, 702, 224, 117),
    ),
    "ΦX174 DNA / HaeIII": (
        "phiX174 DNA-HaeIII Digest (N3026)",
        (1353, 1078, 872, 603, 310, 281, 271, 234, 194, 118, 72),
    ),
    "pBR322 DNA / BstNI": (
        "pBR322 DNA-BstNI Digest (N3031)",
        (1857, 1058, 929, 383, 121, 13),
    ),
    "pBR322 DNA / MspI": ("pBR322 DNA-MspI Digest (N3032)", PBR322_MSPI),
}
# Differences to NEB's tables that were looked at. The sizes computed here stay.
REVIEWED = {
    # NEB gives the two end fragments of lambda as 8454 and 5686 bp, one base moved from
    # one end to the other. With G^GTNACC the top strand is cut after bases 5687 and
    # 40049, which leaves 5687 and 48502 - 40049 = 8453 bases; Biopython says the same,
    # and NEB's own HindIII table counts the way this program does.
    "λ DNA / BstEII": "the product page gives the end fragments as 8454 and 5686 bp",
}

# --------------------------------------------------------------------------- digests

LAMBDA, PHIX174, PBR322, PUC19 = "J02459.1", "J02482.1", "J01749.1", "L09137.2"


@dataclass(frozen=True)
class Molecule:
    """A sequence to cut: what it is called in a ladder's description, and its shape."""

    accession: str
    label: str
    circular: bool
    # Base changes to apply first: 1-based position, base in the record, base wanted.
    changes: tuple[tuple[int, str, str], ...] = ()


MOLECULES = {
    LAMBDA: Molecule(
        LAMBDA,
        "Phage lambda cI857 ind1 Sam7, linear (GenBank J02459.1 with the base changes of "
        "that strain annotated there)",
        circular=False,
        changes=(
            (37589, "C", "T"),  # ind1; makes the HindIII site at 37584
            (37742, "C", "T"),  # cI857
            (43082, "G", "A"),  # strain cI857 S7
            (45352, "G", "A"),  # Sam7
        ),
    ),
    # The record describes the single strand of the virion; markers are made from the
    # double-stranded replicative form, which has the same sequence.
    PHIX174: Molecule(
        PHIX174, "Phage phiX174, replicative form, circular (GenBank J02482.1)", True
    ),
    PBR322: Molecule(PBR322, "Plasmid pBR322, circular (GenBank J01749.1)", True),
    PUC19: Molecule(PUC19, "Plasmid pUC19, circular (GenBank L09137.2)", True),
}

# Name of the ladder, molecule, enzymes.
RECIPES: tuple[tuple[str, str, tuple[str, ...]], ...] = (
    ("λ DNA / HindIII", LAMBDA, ("HindIII",)),
    ("λ DNA / BstEII", LAMBDA, ("BstEII",)),
    ("λ DNA / EcoRI + HindIII", LAMBDA, ("EcoRI", "HindIII")),
    ("λ DNA / EcoRI", LAMBDA, ("EcoRI",)),
    ("λ DNA / PstI", LAMBDA, ("PstI",)),
    ("ΦX174 DNA / HaeIII", PHIX174, ("HaeIII",)),
    ("pBR322 DNA / BstNI", PBR322, ("BstNI",)),
    ("pBR322 DNA / MspI", PBR322, ("MspI",)),
    ("pBR322 DNA / HaeIII", PBR322, ("HaeIII",)),
    ("pUC19 DNA / MspI", PUC19, ("MspI",)),
)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("records", type=Path, help="GenBank file with all records")
    parser.add_argument("--fetch", action="store_true", help="download the records first")
    arguments = parser.parse_args()
    # The names of the ladders hold Greek letters, which a redirected Windows console
    # cannot print in its default code page.
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

    if arguments.fetch:
        fetch(arguments.records)
    records = load(arguments.records)
    sequences = {accession: sequence_of(records[accession]) for accession in MOLECULES}

    ladders = []
    failures = 0
    for product in NEB_LADDERS:
        ladder, problems = neb_ladder(product)
        failures += report(ladder, problems)
        ladders.append(ladder)
    for name, accession, enzyme_names in RECIPES:
        ladder, problems = digest_ladder(name, sequences[accession], accession, enzyme_names)
        failures += report(ladder, problems)
        ladders.append(ladder)

    if failures:
        print(f"\n{failures} check(s) failed; ladders not written.")
        return 1
    source = (
        "Written by tools/build_ladder_data.py: digests computed from NCBI GenBank records, "
        f"ladders of New England Biolabs from www.neb.com as read on {NEB_READ_ON}"
    )
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(ladders_to_json(ladders, source), encoding="utf-8", newline="\n")
    print(f"\nWrote {len(ladders)} ladders to {OUTPUT.relative_to(PROJECT_ROOT)}")
    return 0


def report(ladder: Ladder, problems: list[str]) -> int:
    sizes = ladder.sizes
    print(f"{ladder.name}: {len(sizes)} fragments, {sizes[-1]} to {sizes[0]} bp")
    for problem in problems:
        print(f"  FAILED: {problem}")
    return len(problems)


def neb_ladder(product: NebLadder) -> tuple[Ladder, list[str]]:
    sizes: list[int] = []
    masses: list[float] = []
    for mass, fragments in product.bands:
        # Fragments that run as one band share its mass.
        for size in fragments:
            sizes.append(size)
            masses.append(mass / len(fragments))

    problems = []
    total_mass = sum(mass for mass, _ in product.bands)
    if abs(total_mass - product.load) > 0.01 * product.load:
        problems.append(f"the masses add up to {total_mass} ng, not {product.load}")
    if (len(sizes), sum(sizes)) != product.check:
        problems.append(f"{len(sizes)} fragments with {sum(sizes)} bp in all, not {product.check}")
    description = f"New England Biolabs, {product.product}."
    if product.same_bands:
        description += f" The same bands as {', '.join(product.same_bands)}."
    description += f" Sizes and masses from the product page at www.neb.com, read on {NEB_READ_ON}."
    return Ladder(product.name, tuple(sizes), description, masses=tuple(masses)), problems


def digest_ladder(
    name: str, sequence: str, accession: str, enzyme_names: tuple[str, ...]
) -> tuple[Ladder, list[str]]:
    molecule = MOLECULES[accession]
    sizes = digest(sequence, enzymes(enzyme_names), circular=molecule.circular).sizes
    problems = check(sequence, molecule, enzyme_names, sizes)
    description = f"{molecule.label}, {len(sequence)} bp, cut with {' and '.join(enzyme_names)}."
    if name in NEB_DIGESTS:
        product, listed = NEB_DIGESTS[name]
        description += f" Sold by New England Biolabs as {product}"
        if list(listed) == sizes:
            description += "."
        elif name in REVIEWED:
            description += f"; {REVIEWED[name]}."
            print(f"  note: {name} differs from NEB's table, reviewed: {REVIEWED[name]}")
        else:
            problems.append(f"NEB lists {list(listed)} for {product}")
    return Ladder(name, tuple(sizes), description, equimolar=True), problems


def fetch(path: Path) -> None:
    url = f"{EFETCH}?db=nuccore&rettype=gbwithparts&retmode=text&id={','.join(MOLECULES)}"
    with urllib.request.urlopen(url, timeout=60) as response:
        path.write_bytes(response.read())
    print(f"Downloaded {len(MOLECULES)} records to {path}")


def load(path: Path) -> dict[str, SequenceRecord]:
    records = {}
    for record in read_file(path).records:
        records[f"{record.metadata.accession}.{record.metadata.version}"] = record
    missing = set(MOLECULES) - set(records)
    if missing:
        raise SystemExit(f"{path} lacks {', '.join(sorted(missing))}")
    return records


def enzymes(names: tuple[str, ...]):
    found = [rebase_enzymes().get(name) for name in names]
    if None in found:
        raise SystemExit(f"not in the enzyme data: {names}")
    return found


def sequence_of(record: SequenceRecord) -> str:
    """The sequence to cut: that of the record, with the changes of the strain applied."""
    molecule = MOLECULES[f"{record.metadata.accession}.{record.metadata.version}"]
    if record.is_circular != molecule.circular:
        raise SystemExit(f"{molecule.accession}: the record has another topology than expected")
    bases = list(record.sequence.upper())
    for position, before, after in molecule.changes:
        annotated = any(
            feature.type == "variation"
            and feature.location.to_insdc() == str(position)
            and any(q.key == "replace" and q.value.upper() == after for q in feature.qualifiers)
            for feature in record.features
        )
        if not annotated:
            raise SystemExit(
                f"{molecule.accession}: no variation to {after} is annotated at {position}"
            )
        if bases[position - 1] != before:
            raise SystemExit(
                f"{molecule.accession}: base {position} is {bases[position - 1]}, not {before}"
            )
        bases[position - 1] = after
    return "".join(bases)


def check(
    sequence: str, molecule: Molecule, enzyme_names: tuple[str, ...], sizes: list[int]
) -> list[str]:
    """What is wrong with the sizes of a digest; an empty list if nothing is."""
    from Bio import Restriction
    from Bio.Seq import Seq

    problems = []
    if sum(sizes) != len(sequence):
        problems.append(f"the sizes add up to {sum(sizes)}, not {len(sequence)}")

    cuts: set[int] = set()
    for name in enzyme_names:
        theirs = getattr(Restriction, name, None)
        if theirs is None:
            problems.append(f"Biopython does not know {name}")
            continue
        cuts.update(theirs.search(Seq(sequence), linear=not molecule.circular))
    positions = sorted(cuts)
    if molecule.circular:
        expected = [
            (following - position) % len(sequence) or len(sequence)
            for position, following in zip(positions, positions[1:] + positions[:1], strict=True)
        ]
    else:
        # Biopython gives the first base behind a cut, counted from 1.
        expected = [end - start for start, end in pairwise([1, *positions, len(sequence) + 1])]
    if sorted(expected, reverse=True) != sizes:
        problems.append(f"Biopython gives {sorted(expected, reverse=True)}")
    return problems


if __name__ == "__main__":
    sys.exit(main())
