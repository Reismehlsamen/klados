"""Build the Dam/Dcm methylation sensitivities of the restriction enzymes from REBASE.

    python tools/build_methylation_data.py --fetch DIR   download the REBASE file, then build
    python tools/build_methylation_data.py DIR           build from the file fetched before

REBASE (Roberts et al.) keeps one file for those who study methylation sensitivity:
``msbuffmoretabs.txt`` on its FTP site. It has one row per enzyme and states, for each of
Dam, Dcm, CpG, EcoBI and EcoKI, whether methylation at an overlapping site leaves the
enzyme cutting (``cut``), stops it (``blocked``) or something in between (``impaired``,
``some impaired``, ``some blocked``, ``variable``); ``-`` means not tested. A methylase is
listed only where its site can overlap the enzyme's site, so an empty field means "no
entry", never "not sensitive". The pages of rebase.neb.com are not read: its robots.txt
forbids automated access, and only the FTP file is a build input.

The file carries no REBASE version, so it is pinned by its SHA-256. A changed file stops
the build until the differences have been looked at and ``PINNED`` is updated.

How the file is read: latin-1, CRLF, tab-separated (name, site, two cut columns in a
convention of their own that is not used, methylation list, type, suppliers, buffers).
For each name the first row with a non-empty site counts (TaqII has a second row without
a site).

Checked before anything is written:

- Every enzyme of ``core/analysis/data/enzymes.json`` has a row, with the same site.
  Enzymes the file leaves out must be listed in ``NEEDS_MODIFIED_DNA``: almost all of
  them cut only modified DNA. A listed enzyme that the file now has stops the build.
- Only known methylases and statuses occur.
- For Dam and Dcm the overlap of the methylated bases with the site is computed from the
  IUPAC codes (``core.analysis.methylation.possible_overlap``). A status for a methylase
  that cannot overlap the site stops the build. A site that always contains GATC or CCWGG
  but has no status stops the build unless ``REVIEWED`` fills the gap; one that can
  overlap only through its flank or its ``N`` is printed and left as "effect unknown".
- A ``REVIEWED`` row whose gap the file has filled meanwhile stops the build.

Writes ``core/analysis/data/methylation.json``. The REBASE file itself stays out of the
repository.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import urllib.request
from dataclasses import dataclass
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from core.analysis.methylation import (  # noqa: E402
    DAM,
    DCM,
    REBASE_METHYLASES,
    REBASE_STATUSES,
    REQUIRES,
    MethylationData,
    methylation_to_json,
    possible_overlap,
)

OUTPUT = PROJECT_ROOT / "core" / "analysis" / "data" / "methylation.json"
ENZYMES = PROJECT_ROOT / "core" / "analysis" / "data" / "enzymes.json"
FILE = "msbuffmoretabs.txt"
DOWNLOAD = f"ftp://ftp.neb.com/pub/rebase/{FILE}"
# The file as it was looked at: SHA-256 and the date the FTP server gives it (MDTM).
PINNED = {
    "sha256": "d195db7fe8104820d9db78e748f621babb0eb72dc81176ccdf1c9c4a0927da18",
    "date": "2026-10-28",
    "fetched": "2026-11-17",
}
CITATION = (
    "Roberts, R.J., Vincze, T., Posfai, J., Macelis, D. (2023) REBASE in 2023: a database "
    "for DNA restriction and modification: enzymes, genes and genomes. Nucleic Acids Res. "
    "51, D629-D630. doi:10.1093/nar/gkac975"
)

# Gaps in the file, filled by hand: enzyme, methylase, status, note. Each row was read on
# the msget page of the enzyme at rebase.neb.com (by a person, not by this script) and then
# checked against papers other than the REBASE record: abstracts on PubMed, for Siwek et al.
# (2012) the full text.
_READ = "read on rebase.neb.com msget page on 2026-11-17, checked against the literature 2026-11-24"
_LACKS_1986 = "Lacks et al. (1986) Cell 46, 993-1000, doi:10.1016/0092-8674(86)90698-7"
REVIEWED: tuple[tuple[str, str, str, str], ...] = (
    (
        "BclI",
        DAM,
        "blocked",
        f"REBASE MS#399 (refs 178, 272): not cut on Dam-methylated DNA; the file's field is "
        f"empty; {_READ}: plasmid from a dam+ strain not cut, from a dam- strain cut (Tao et "
        f"al. (2009) Mol. Biol. (Mosk) 43, 542-546, PMID 19548540)",
    ),
    (
        "DpnII",
        DAM,
        "blocked",
        f"REBASE MS#844 (refs 1306, 1455, 2533, 8079): not cut on Dam-methylated DNA; the "
        f"file's field is empty; {_READ}: cuts GATC only when it is not methylated "
        f"({_LACKS_1986})",
    ),
    (
        "DpnI",
        DAM,
        REQUIRES,
        f"REBASE MS#845 (refs 1306, 2533, 8079): cut when GATC is Dam-methylated on both "
        f"strands; not in the file; {_READ}: cuts only methylated GATC ({_LACKS_1986}). "
        f"Hemimethylated GATC: not cut in REBASE MS#846 (ref 2533), but cut at high enzyme "
        f"concentration, much less efficiently (Siwek et al. (2012) Nucleic Acids Res. 40, "
        f"7563-7572, doi:10.1093/nar/gks428)",
    ),
)

# Enzymes of enzymes.json that the file leaves out. They cut only DNA with modified bases
# (methyl-directed: the MspJI family, the methyl-directed enzymes of SibEnzyme, McrBC-like
# enzymes); their requirements are not modelled. Classified from the research of
# 2026-11-17 (sites, organisms, REBASE's own remark that these need modified DNA).
# Four of them are still unsourced: a PubMed search on 2026-11-27 (name alone and with
# "restriction", "endonuclease", "methyl") returned nothing about any of them. The hits
# for "BmeDI" are about bipolar electrodeionization or carry the string in an author's
# e-mail address; those for "YkrI" are about the Bacillus subtilis ykrI/rsgI regulator of
# sigI (PMID 17185538), which is not an enzyme. They stay marked, not guessed.
_UNSOURCED = "; that it needs modified DNA is unproven, no source found (2026-11-27)"
NEEDS_MODIFIED_DNA = {
    "AoxI": "methyl-directed (SibEnzyme)",
    "AspBHI": "methyl-directed, MspJI family",
    "BisI": "methyl-directed",
    "BlsI": "methyl-directed (SibEnzyme)",
    "BmeDI": "modification-dependent (site C)" + _UNSOURCED,
    "DpnI": "cuts only GATC methylated by Dam; modelled for both strands methylated",
    "EcoBLMcrX": "modification-dependent, McrX of E. coli BL21(DE3)",
    "EcoO157SI": "modification-dependent (site C)" + _UNSOURCED,
    "FspEI": "methyl-directed, MspJI family",
    "GlaI": "methyl-directed (SibEnzyme)",
    "GluI": "methyl-directed (SibEnzyme)",
    "KroI": "methyl-directed (SibEnzyme)",
    "LpnPI": "methyl-directed, MspJI family",
    "MalI": "methyl-directed (SibEnzyme), cuts methylated GATC",
    "MspJI": "methyl-directed, cuts 5-methylcytosine",
    "MteI": "methyl-directed (SibEnzyme)",
    "PcsI": "methyl-directed (SibEnzyme)",
    "Pfl8569I": "methyl-directed" + _UNSOURCED,
    "PkrI": "methyl-directed (SibEnzyme)",
    "SgeI": "methyl-directed, MspJI family",
    "SgrTI": "methyl-directed, MspJI family",
    # Sourced 2026-11-27 from the crystal-structure paper (two of its authors are at NEB),
    # full text free as PMC6212794. The source backs the need for modified DNA, not the
    # site: its abstract has the nuclease nick or cut "with preference for /RY and RYN/RY
    # sites" and the SRA domains take 5mC in several contexts. The site and blunt cut in
    # enzymes.json (ACGT, 2/2) come from REBASE and are not confirmed by it.
    "TagI": "modification-dependent, SRA-HNH family: its SRA pockets take 5-methylcytosine "
    "and 5-hydroxymethylcytosine but not glucosyl-5-hydroxymethylcytosine, and it digests "
    "plasmids methylated by Dcm (C5mCWGG), M.Fnu4HI (G5mCNGC) or M.HpyCH4IV (A5mCGT), so it "
    "tolerates several sequence contexts (Kisiala et al. (2018) Nucleic Acids Res. 46, "
    "10489-10503, doi:10.1093/nar/gky781, PMID 30202937); the same source has it nick or "
    "cut at /RY and RYN/RY sites near the modified base, so the cut that REBASE gives "
    "(ACGT, blunt in the middle) and that the map draws is unproven",
    "YkrI": "modification-dependent (site C)" + _UNSOURCED,
}


@dataclass(frozen=True)
class Row:
    """One enzyme in REBASE's file: its site and the status per methylase."""

    site: str
    statuses: dict[str, str]


def fetch(directory: Path) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    request = urllib.request.Request(DOWNLOAD, headers={"User-Agent": "klados-build-tools"})
    with urllib.request.urlopen(request, timeout=120) as response:
        data = response.read()
    (directory / FILE).write_bytes(data)
    print(f"fetched {FILE} ({len(data)} bytes)")


def check_pinned(data: bytes) -> str:
    digest = hashlib.sha256(data).hexdigest()
    if digest != PINNED["sha256"]:
        raise SystemExit(
            f"{FILE} has changed (SHA-256 {digest}, pinned {PINNED['sha256']}). Compare it with "
            "the pinned copy, look at every changed methylation field, then update PINNED."
        )
    return digest


def parse_statuses(field: str, what: str = "") -> dict[str, str]:
    """``Dam:blocked,Dcm:some blocked`` as a dict; an empty field gives an empty dict."""
    statuses: dict[str, str] = {}
    for item in filter(None, (part.strip() for part in field.split(","))):
        methylase, sep, status = item.partition(":")
        methylase, status = methylase.strip(), status.strip()
        if not sep or methylase not in REBASE_METHYLASES or status not in REBASE_STATUSES:
            raise SystemExit(f"{what}: unexpected methylation entry {item!r}")
        if methylase in statuses:
            raise SystemExit(f"{what}: {methylase} is listed twice")
        statuses[methylase] = status
    return statuses


def parse_table(text: str) -> dict[str, Row]:
    """The rows of ``msbuffmoretabs.txt``, already decoded, by enzyme name."""
    rows: dict[str, Row] = {}
    lines = text.replace("\r\n", "\n").replace("\r", "\n").split("\n")
    if not lines or not lines[0].startswith("enzyme name\t"):
        raise SystemExit(f"{FILE}: the header line is missing")
    for number, line in enumerate(lines[1:], start=2):
        if not line.strip():
            continue
        fields = line.split("\t")
        if len(fields) < 6:
            raise SystemExit(f"{FILE} line {number}: unexpected line {line!r}")
        name, site = fields[0].strip(), fields[1].strip().upper()
        if not name:
            raise SystemExit(f"{FILE} line {number}: no enzyme name")
        if not site:
            continue  # a second row without a site (TaqII)
        statuses = parse_statuses(fields[4], f"{FILE} line {number}")
        rows.setdefault(name, Row(site, statuses))
    return rows


def read_table(path: Path) -> tuple[dict[str, Row], str]:
    data = path.read_bytes()
    digest = check_pinned(data)
    return parse_table(data.decode("latin-1")), digest


def load_enzymes() -> dict[str, str]:
    """Name and site of every enzyme in enzymes.json."""
    document = json.loads(ENZYMES.read_text(encoding="utf-8"))
    return {item["name"]: item["site"] for item in document["enzymes"]}


def build(
    rows: dict[str, Row], enzymes: dict[str, str], digest: str
) -> tuple[MethylationData, list[str], list[str]]:
    """The data to write, the problems that stop the build, and notes to print."""
    problems: list[str] = []
    notes: list[str] = []
    reviewed: dict[str, dict[str, str]] = {}
    reviewed_status: dict[tuple[str, str], str] = {}
    for name, methylase, status, note in REVIEWED:
        reviewed.setdefault(name, {})[methylase] = note
        reviewed_status[name, methylase] = status

    statuses: dict[str, dict[str, str]] = {}
    overlaps: dict[str, dict[str, str]] = {}
    needs: dict[str, str] = {}
    unknown = {DAM: [], DCM: []}
    for name, site in enzymes.items():
        row = rows.get(name)
        if row is None:
            if name not in NEEDS_MODIFIED_DNA:
                problems.append(f"{name} ({site}) is not in {FILE} and not classified")
                continue
            needs[name] = NEEDS_MODIFIED_DNA[name]
            status = {}
        else:
            if name in NEEDS_MODIFIED_DNA:
                problems.append(f"{name} is classified as missing, but {FILE} has it now")
            if row.site != site:
                problems.append(f"{name}: site {row.site} in {FILE}, {site} in enzymes.json")
                continue
            status = dict(row.statuses)

        overlap = {m: kind for m in (DAM, DCM) if (kind := possible_overlap(site, m))}
        for methylase in (DAM, DCM):
            listed = methylase in status
            if listed and methylase not in overlap:
                problems.append(f"{name}: {FILE} lists {methylase}, which cannot overlap {site}")
            key = (name, methylase)
            if key in reviewed_status:
                if listed:
                    problems.append(
                        f"{name}: REVIEWED fills {methylase}, but {FILE} now says "
                        f"{status[methylase]!r}"
                    )
                status[methylase] = reviewed_status[key]
                notes.append(f"reviewed  {name} {methylase}: {reviewed_status[key]}")
            elif not listed and name not in needs and methylase in overlap:
                if overlap[methylase] == "always":
                    problems.append(
                        f"{name} ({site}) always contains the {methylase} site but has no "
                        f"status; look it up and add a REVIEWED row"
                    )
                else:
                    unknown[methylase].append(name)
        statuses[name] = status
        if overlap:
            overlaps[name] = overlap

    for name, _methylase, _, _ in REVIEWED:
        if name not in enzymes:
            problems.append(f"REVIEWED names {name}, which is not in enzymes.json")
    for methylase, names in unknown.items():
        notes.append(
            f"{len(names)} enzymes can overlap {methylase} through flank or N without an "
            f"entry (effect unknown): {', '.join(names)}"
        )
    data = MethylationData(
        statuses,
        reviewed,
        needs,
        overlaps,
        source=f"REBASE {FILE}, {PINNED['date']}",
        file=FILE,
        url=DOWNLOAD,
        file_date=PINNED["date"],
        sha256=digest,
        citation=CITATION,
    )
    return data, problems, notes


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("directory", type=Path, help=f"folder with {FILE}")
    parser.add_argument("--fetch", action="store_true", help="download the file first")
    args = parser.parse_args()
    if args.fetch:
        fetch(args.directory)
    rows, digest = read_table(args.directory / FILE)
    enzymes = load_enzymes()
    print(f"{FILE}: {len(rows)} enzymes; enzymes.json: {len(enzymes)} enzymes")
    data, problems, notes = build(rows, enzymes, digest)
    for note in notes:
        print(f"  {note}")
    covered = sum(name in rows for name in enzymes)
    print(
        f"{covered} of {len(enzymes)} enzymes in {FILE}, "
        f"{len(data.needs_modified_dna)} need modified DNA"
    )
    for problem in problems:
        print(f"  FAILED: {problem}")
    if problems:
        print(f"\n{len(problems)} check(s) failed; methylation data not written.")
        return 1
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(methylation_to_json(data), encoding="utf-8", newline="\n")
    print(f"wrote {OUTPUT.relative_to(PROJECT_ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
