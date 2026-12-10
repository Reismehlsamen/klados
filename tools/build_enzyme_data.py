"""Build the restriction enzyme data from REBASE.

    python tools/build_enzyme_data.py --fetch DIR   download the REBASE files into DIR, then build
    python tools/build_enzyme_data.py DIR           build from files fetched before

REBASE (http://rebase.neb.com, Roberts et al.) publishes its data each month in formats
for other programs; this script reads the three files for EMBOSS and the list of Type II
enzymes:

    emboss_e   name, recognition site and cut positions
    emboss_r   organism, suppliers and references
    emboss_s   the names of the supplier codes
    itype2     the prototype of each enzyme: the first one found with its site

Only enzymes whose cut positions are known are kept. REBASE writes the site of an enzyme
that cannot be bought in lower case; that is not needed, because the suppliers say it.

Before the data are written they are checked against the copy of REBASE that comes with
Biopython (``Bio.Restriction``, an older release parsed by other code): an enzyme that
both know must have the same site and cuts, or the difference is listed. A changed site
stops the build; changed cuts are reported, because REBASE does correct them.

Writes ``core/analysis/data/enzymes.json``. The REBASE files themselves stay out of the
repository.
"""

from __future__ import annotations

import argparse
import re
import sys
import urllib.request
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from core.analysis.restriction import (  # noqa: E402
    Cut,
    Enzyme,
    EnzymeDatabase,
    enzymes_to_json,
)

OUTPUT = PROJECT_ROOT / "core" / "analysis" / "data" / "enzymes.json"
FILES = ("emboss_e", "emboss_r", "emboss_s", "itype2")
DOWNLOAD = "https://rebase.neb.com/rebase/link_{name}"
# Site changes since Biopython's copy that were looked up on the REBASE page of the enzyme.
REVIEWED_SITE_CHANGES = {
    # Methyl-directed: cuts only methylated DNA. REBASE now gives three sites
    # (CCG(11/15), CGG, GCGC); the EMBOSS file holds the first.
    "LpnPI": ("CCDG", "CCG"),
}
CITATION = (
    "Roberts, R.J., Vincze, T., Posfai, J., Macelis, D. (2023) REBASE in 2023: a database "
    "for DNA restriction and modification: enzymes, genes and genomes. Nucleic Acids Res. "
    "51, D629-D630. doi:10.1093/nar/gkac975"
)


def fetch(directory: Path) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    for name in FILES:
        request = urllib.request.Request(
            DOWNLOAD.format(name=name), headers={"User-Agent": "klados-build-tools"}
        )
        with urllib.request.urlopen(request, timeout=60) as response:
            data = response.read()
        (directory / name).write_bytes(data)
        print(f"fetched {name} ({len(data)} bytes)")


def _data_lines(path: Path) -> list[str]:
    return [
        line.rstrip("\n")
        for line in path.read_text(encoding="utf-8").splitlines()
        if not line.startswith("#")
    ]


def _version(path: Path) -> tuple[str, str]:
    """REBASE version and date from the header of a file."""
    header = path.read_text(encoding="utf-8")[:2000]
    version = re.search(r"REBASE version (\d+)", header)
    date = re.search(r"Rich Roberts\s+(\w{3} \d{1,2} \d{4})", header)
    if version is None:
        raise SystemExit(f"{path.name}: no REBASE version in the header")
    return version.group(1), date.group(1) if date else ""


def _offset(value: int) -> int:
    """EMBOSS counts bases ... -2 -1 1 2 ... and cuts to the right of the given base; turn
    that into a position between bases counted from 0 at the start of the site."""
    if value == 0:
        raise ValueError("a cut position of 0 does not exist in EMBOSS files")
    return value if value > 0 else value + 1


def parse_patterns(path: Path) -> dict[str, tuple[str, tuple[Cut, ...]]]:
    patterns = {}
    for line in _data_lines(path):
        if not line.strip():
            continue
        fields = line.split()
        if len(fields) != 9:
            raise SystemExit(f"{path.name}: unexpected line {line!r}")
        name, site = fields[0], fields[1].upper()
        length, ncuts, blunt, c1, c2, c3, c4 = (int(value) for value in fields[2:])
        if ncuts == 0:
            continue  # cut positions unknown
        if length != len(site) or ncuts not in (2, 4):
            raise SystemExit(f"{path.name}: inconsistent line {line!r}")
        cuts = [Cut(_offset(c1), _offset(c2))]
        if ncuts == 4:
            cuts.append(Cut(_offset(c3), _offset(c4)))
        if bool(blunt) != all(cut.top == cut.bottom for cut in cuts):
            raise SystemExit(f"{path.name}: the blunt flag does not fit the cuts in {line!r}")
        if name in patterns:
            raise SystemExit(f"{path.name}: {name} occurs twice")
        patterns[name] = (site, tuple(cuts))
    return patterns


def parse_references(path: Path) -> dict[str, tuple[str, str]]:
    """Organism and supplier codes of every enzyme."""
    entries: dict[str, tuple[str, str]] = {}
    block: list[str] = []
    for line in _data_lines(path):
        if line == "//":
            if len(block) < 6:
                raise SystemExit(f"{path.name}: short entry {block!r}")
            entries[block[0].strip()] = (block[1].strip(), block[5].strip())
            block = []
        else:
            block.append(line)
    return entries


def parse_suppliers(path: Path) -> dict[str, str]:
    suppliers = {}
    for line in _data_lines(path):
        if line.strip():
            code, name = line.split(None, 1)
            suppliers[code] = name.strip()
    return suppliers


def parse_prototypes(path: Path) -> dict[str, str]:
    """For each enzyme the name of its prototype; empty for a prototype itself."""
    prototypes = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        fields = line.split("\t")
        if len(fields) == 6:
            prototypes[fields[0]] = fields[1].strip()
    return prototypes


def build(directory: Path) -> EnzymeDatabase:
    paths = {name: directory / name for name in FILES}
    versions = {_version(path) for path in paths.values()}
    if len(versions) != 1:
        raise SystemExit(f"the files come from different REBASE releases: {sorted(versions)}")
    ((version, date),) = versions

    patterns = parse_patterns(paths["emboss_e"])
    references = parse_references(paths["emboss_r"])
    suppliers = parse_suppliers(paths["emboss_s"])
    prototypes = parse_prototypes(paths["itype2"])

    enzymes = []
    for name, (site, cuts) in patterns.items():
        if name not in references:
            raise SystemExit(f"emboss_r has no entry for {name}")
        organism, codes = references[name]
        unknown = set(codes) - set(suppliers)
        if unknown:
            raise SystemExit(f"{name}: unknown supplier codes {sorted(unknown)}")
        if name not in prototypes:
            raise SystemExit(f"itype2 has no entry for {name}")
        enzymes.append(Enzyme(name, site, cuts, codes, organism, prototypes[name] == ""))
    enzymes.sort(key=lambda enzyme: enzyme.name.casefold())
    used = {code for enzyme in enzymes for code in enzyme.suppliers}
    source = f"REBASE version {version}" + (f", {date}" if date else "")
    return EnzymeDatabase(
        tuple(enzymes), {c: n for c, n in suppliers.items() if c in used}, source, CITATION
    )


def compare_with_biopython(database: EnzymeDatabase) -> bool:
    """Report enzymes on which Biopython's copy of REBASE disagrees. False if a site differs."""
    from Bio.Restriction import Restriction_Dictionary

    theirs = Restriction_Dictionary.rest_dict
    release = re.search(r"version (\d+)", Restriction_Dictionary.__doc__ or "")
    print(f"Biopython has REBASE version {release.group(1) if release else '?'}")
    compared = same = 0
    sites_differ = []
    cuts_differ = []
    for enzyme in database.enzymes:
        entry = theirs.get(enzyme.name)
        if entry is None or entry["fst5"] is None:
            continue
        compared += 1
        size = len(entry["site"])
        cuts = [Cut(entry["fst5"], size + entry["fst3"])]
        if entry["scd5"] is not None:
            cuts.append(Cut(entry["scd5"], size + entry["scd3"]))
        if entry["site"].upper() != enzyme.site:
            if REVIEWED_SITE_CHANGES.get(enzyme.name) == (entry["site"].upper(), enzyme.site):
                print(f"  site changed, reviewed  {enzyme.name}: {entry['site']} -> {enzyme.site}")
                continue
            sites_differ.append(f"{enzyme.name}: {entry['site']} -> {enzyme.site}")
        elif tuple(cuts) != enzyme.cuts:
            cuts_differ.append(f"{enzyme.name}: {cuts} -> {list(enzyme.cuts)}")
        else:
            same += 1
    print(f"compared {compared} enzymes with Biopython, {same} agree")
    for line in cuts_differ:
        print(f"  cuts changed  {line}")
    for line in sites_differ:
        print(f"  SITE CHANGED  {line}")
    return not sites_differ


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("directory", type=Path, help="folder with emboss_e, emboss_r, emboss_s")
    parser.add_argument("--fetch", action="store_true", help="download the files first")
    args = parser.parse_args()
    if args.fetch:
        fetch(args.directory)
    database = build(args.directory)
    commercial = sum(enzyme.is_commercial for enzyme in database.enzymes)
    print(
        f"{database.source}: {len(database.enzymes)} enzymes with known cuts, "
        f"{commercial} commercially available"
    )
    if not compare_with_biopython(database):
        raise SystemExit("a recognition site differs from Biopython; check before writing")
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(enzymes_to_json(database), encoding="utf-8", newline="\n")
    print(f"wrote {OUTPUT.relative_to(PROJECT_ROOT)}")


if __name__ == "__main__":
    main()
