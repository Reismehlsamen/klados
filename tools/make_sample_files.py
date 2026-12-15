"""Write synthetic sample files for trying Klados by hand.

    python tools/make_sample_files.py              writes data/samples/
    python tools/make_sample_files.py --out DIR    writes DIR

Plasmids are assembled from entries of the standard feature library (each cut out of a
public NCBI GenBank record, see tools/build_standard_library.py), a few well-known short
elements such as sequencing primer sites, and random spacers. Primers bind in these
plasmids, and sequencing results are simulated from them: Sanger reads as .ab1 traces
and as text, whole-plasmid reads as FASTQ. Nothing comes from real lab data or from
commercial software.

These are samples for trying things out, not reference files: tests/reference/ holds the
files with independently known expected values. GenBank and EMBL files are written with
Biopython, not with Klados's own writer, and nothing here imports core/.

Every run writes the same files. data/ is ignored by git; run the script again to get
them back. The README.md written next to the files describes each one.
"""

from __future__ import annotations

import argparse
import io
import json
import math
import random
import struct
import sys
import warnings
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field, replace
from pathlib import Path
from xml.sax.saxutils import escape, quoteattr

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

PROJECT_ROOT = Path(__file__).resolve().parent.parent
LIBRARY_FILE = PROJECT_ROOT / "core" / "annotation" / "data" / "standard.json"
DEFAULT_OUT = PROJECT_ROOT / "data" / "samples"

SEED = 20261112
DATE = "12-NOV-2026"
GENERATED = "Synthetic sample written by tools/make_sample_files.py; not a real construct."

_COMPLEMENT = str.maketrans("ACGTURYSWKMBDHVNacgturyswkmbdhvn", "TGCAAYRSWMKVHDBNtgcaayrswmkvhdbn")

IUPAC = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "R": "AG",
    "Y": "CT",
    "S": "CG",
    "W": "AT",
    "K": "GT",
    "M": "AC",
    "B": "CGT",
    "D": "AGT",
    "H": "ACT",
    "V": "ACG",
    "N": "ACGT",
}
CODE_FOR = {frozenset(bases): code for code, bases in IUPAC.items()}

STOPS = ("TAA", "TAG", "TGA")
SENSE_CODONS = tuple(
    a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in STOPS
)

# Recognition sites counted in the README, so that restriction analysis can later be
# compared against plain counts. Random spacers avoid them.
ENZYMES = (
    ("EcoRI", "GAATTC"),
    ("BamHI", "GGATCC"),
    ("HindIII", "AAGCTT"),
    ("XhoI", "CTCGAG"),
    ("NdeI", "CATATG"),
    ("NcoI", "CCATGG"),
    ("NotI", "GCGGCCGC"),
    ("XbaI", "TCTAGA"),
    ("SalI", "GTCGAC"),
    ("PstI", "CTGCAG"),
    ("KpnI", "GGTACC"),
    ("SacI", "GAGCTC"),
    ("BsaI", "GGTCTC"),
    ("BsmBI", "CGTCTC"),
)

# Short elements that are not in the standard library; written as they are commonly
# published. Sequencing primer sites are given as the primer, 5'->3'.
M13_REV = "CAGGAAACAGCTATGAC"  # M13 reverse (-27)
M13_FWD = "GTAAAACGACGGCCAGT"  # M13 forward (-20)
T7_PRIMER = "TAATACGACTCACTATAGGG"
T7_TERM_PRIMER = "GCTAGTTATTGCTCAGCGG"
T7_TERMINATOR = "CTAGCATAACCCCTTGGGGCCTCTAAACGGGTCTTGAGGGGTTTTTTG"
HIS6 = "CATCACCATCACCATCAC"
LOXP = "ATAACTTCGTATAGCATACATTATACGAAGTTAT"

SEQUENCING_PRIMERS = (
    ("M13F(-20)", M13_FWD),
    ("M13R(-27)", M13_REV),
    ("T7", T7_PRIMER),
    ("T7term", T7_TERM_PRIMER),
    ("SP6", "ATTTAGGTGACACTATAG"),
    ("T3", "AATTAACCCTCACTAAAGGG"),
    ("BGH-rev", "TAGAAGGCACAGTCGAGG"),
    ("CMV-F", "CGCAAATGGGCGGTAGGCGTG"),
)


def revcomp(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


def wrap(text: str, width: int) -> list[str]:
    return [text[i : i + width] for i in range(0, len(text), width)] or [""]


def fasta(records: Iterable[tuple[str, str]], width: int = 70) -> str:
    lines = []
    for header, sequence in records:
        lines.append(">" + header)
        lines.extend(wrap(sequence, width) if width else [sequence])
    return "\n".join(lines) + "\n"


def random_dna(rng: random.Random, length: int, avoid: Sequence[str] = ()) -> str:
    """Random bases; no window ends in one of ``avoid`` (on the strand written)."""
    out: list[str] = []
    longest = max((len(site) for site in avoid), default=0)
    while len(out) < length:
        for _ in range(12):
            out.append(rng.choice("ACGT"))
            tail = "".join(out[-longest:]) if longest else ""
            if not any(tail.endswith(site) for site in avoid):
                break
            out.pop()
        else:
            del out[-2:]  # cornered: step back and try again
    return "".join(out)


_SITES = tuple(site for _, site in ENZYMES) + tuple(revcomp(site) for _, site in ENZYMES)


def spacer_dna(rng: random.Random, length: int) -> str:
    return random_dna(rng, length, _SITES)


def translate(cds: str) -> str:
    protein = str(Seq(cds).translate(table=11, cds=True))
    assert "*" not in protein
    return protein


# --------------------------------------------------------------------------- model


@dataclass(frozen=True)
class Element:
    name: str
    type: str
    sequence: str
    qualifiers: tuple[tuple[str, str], ...]
    source: str


def load_library(path: Path) -> dict[str, Element]:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except OSError as exc:
        sys.exit(f"Cannot read the standard library {path}: {exc}")
    return {
        entry["name"]: Element(
            entry["name"],
            entry["type"],
            entry["sequence"].upper(),
            tuple((key, value) for key, value in entry.get("qualifiers", ())),
            entry.get("source", ""),
        )
        for entry in data["entries"]
    }


@dataclass
class Feat:
    """A feature; segments are 0-based half-open and in biological order (5'->3')."""

    type: str
    strand: int
    segments: list[tuple[int, int]]
    qualifiers: list[tuple[str, str]]

    @property
    def label(self) -> str:
        return next((value for key, value in self.qualifiers if key == "label"), self.type)

    @property
    def start(self) -> int:
        return min(start for start, _ in self.segments)


@dataclass
class Molecule:
    name: str
    sequence: str
    circular: bool
    features: list[Feat] = field(default_factory=list)
    description: str = ""
    comment: str = GENERATED

    def extract(self, feature: Feat) -> str:
        parts = [self.sequence[start:end] for start, end in feature.segments]
        if feature.strand == -1:
            parts = [revcomp(part) for part in parts]
        return "".join(parts)

    def find(self, label: str) -> Feat:
        return next(feature for feature in self.features if feature.label == label)


class Construct:
    """Builds a molecule part by part and keeps track of the features."""

    def __init__(self, rng: random.Random, library: dict[str, Element]) -> None:
        self.rng = rng
        self.library = library
        self.parts: list[str] = []
        self.length = 0
        self.features: list[Feat] = []

    def add(self, bases: str) -> tuple[int, int]:
        start = self.length
        self.parts.append(bases.upper())
        self.length += len(bases)
        return start, self.length

    def spacer(self, length: int) -> None:
        self.add(spacer_dna(self.rng, length))

    def annotate(
        self,
        kind: str,
        start: int,
        end: int,
        strand: int = 1,
        qualifiers: Iterable[tuple[str, str]] = (),
    ) -> Feat:
        feature = Feat(kind, strand, [(start, end)], list(qualifiers))
        self.features.append(feature)
        return feature

    def part(
        self,
        label: str,
        kind: str,
        bases: str,
        strand: int = 1,
        qualifiers: Iterable[tuple[str, str]] = (),
    ) -> Feat:
        """Add bases read 5'->3' along ``strand`` and annotate them."""
        start, end = self.add(bases if strand == 1 else revcomp(bases))
        return self.annotate(kind, start, end, strand, [("label", label), *qualifiers])

    def element(self, name: str, strand: int = 1, label: str = "") -> Feat:
        entry = self.library[name]
        return self.part(
            label or name,
            entry.type,
            entry.sequence,
            strand,
            entry.qualifiers,
        )

    def mark(self, label: str, kind: str, bases: str, qualifiers=()) -> Feat:
        """Annotate the one place where ``bases`` (5'->3', either strand) occurs."""
        sequence = "".join(self.parts)
        for strand, wanted in ((1, bases), (-1, revcomp(bases))):
            start = sequence.find(wanted)
            if start >= 0:
                assert sequence.find(wanted, start + 1) < 0, label
                return self.annotate(
                    kind, start, start + len(bases), strand, [("label", label), *qualifiers]
                )
        raise AssertionError(f"{label} not found")

    def molecule(self, name: str, circular: bool, description: str) -> Molecule:
        return Molecule(name, "".join(self.parts), circular, list(self.features), description)


def rotate(molecule: Molecule, offset: int) -> Molecule:
    """Move the origin of a circular molecule to ``offset``; features follow."""
    length = len(molecule.sequence)
    features = []
    for feature in molecule.features:
        segments: list[tuple[int, int]] = []
        for start, end in feature.segments:
            new_start = (start - offset) % length
            new_end = new_start + (end - start)
            pieces = (
                [(new_start, new_end)]
                if new_end <= length
                else [(new_start, length), (0, new_end - length)]
            )
            if feature.strand == -1:
                pieces.reverse()
            segments.extend(pieces)
        features.append(replace(feature, segments=segments))
    sequence = molecule.sequence[offset:] + molecule.sequence[:offset]
    return replace(molecule, sequence=sequence, features=features)


def site_counts(molecule: Molecule) -> list[tuple[str, str, list[int]]]:
    """For each enzyme, the 1-based start positions of its site on either strand."""
    sequence = molecule.sequence
    size = len(sequence)
    rows = []
    for name, site in ENZYMES:
        text = sequence + sequence[: len(site) - 1] if molecule.circular else sequence
        wanted = {site, revcomp(site)}
        positions = [
            index + 1
            for index in range(size if molecule.circular else size - len(site) + 1)
            if text[index : index + len(site)] in wanted
        ]
        rows.append((name, site, positions))
    return rows


# --------------------------------------------------------------------------- writers


def biopython_location(feature: Feat):
    parts = [SimpleLocation(start, end, strand=feature.strand) for start, end in feature.segments]
    return parts[0] if len(parts) == 1 else CompoundLocation(parts)


def seqrecord(molecule: Molecule, *, cds_translation: bool = True) -> SeqRecord:
    record = SeqRecord(
        Seq(molecule.sequence),
        id=molecule.name,
        name=molecule.name,
        description=molecule.description or molecule.name,
    )
    record.annotations = {
        "molecule_type": "DNA",
        "topology": "circular" if molecule.circular else "linear",
        "data_file_division": "SYN",
        "date": DATE,
        "accessions": ["."],
        "source": "synthetic construct",
        "organism": "synthetic construct",
        "taxonomy": ["other sequences", "artificial sequences"],
        "keywords": ["sample"],
        "comment": molecule.comment,
    }
    record.features.append(
        SeqFeature(
            SimpleLocation(0, len(molecule.sequence), strand=1),
            type="source",
            qualifiers={"organism": ["synthetic construct"], "mol_type": ["other DNA"]},
        )
    )
    for feature in sorted(molecule.features, key=written_start):
        qualifiers: dict[str, list[str]] = {}
        for key, value in feature.qualifiers:
            qualifiers.setdefault(key, []).append(value)
        if feature.type == "CDS" and cds_translation and "translation" not in qualifiers:
            qualifiers["codon_start"] = ["1"]
            qualifiers["transl_table"] = ["11"]
            qualifiers["translation"] = [translate(molecule.extract(feature))]
        record.features.append(
            SeqFeature(biopython_location(feature), type=feature.type, qualifiers=qualifiers)
        )
    return record


def written_start(feature: Feat) -> int:
    """Where a feature starts as a flat file writes it; features are listed in this order."""
    first = feature.segments[-1] if feature.strand == -1 else feature.segments[0]
    return first[0]


def flat_file(molecules: Iterable[Molecule], fmt: str, **options) -> str:
    molecules = list(molecules)
    handle = io.StringIO()
    with warnings.catch_warnings():
        # Qualifier keys such as ApEinfo_graphicformat are longer than INSDC allows;
        # files from other programs carry them all the same.
        warnings.simplefilter("ignore")
        SeqIO.write([seqrecord(molecule, **options) for molecule in molecules], handle, fmt)
    text = handle.getvalue()
    if fmt == "genbank":
        # Biopython takes the accession from the name; unpublished constructs have none.
        for molecule in molecules:
            text = text.replace(
                f"ACCESSION   {molecule.name}\nVERSION     {molecule.name}\n",
                "ACCESSION   .\nVERSION     .\n",
            )
    return text


def _snapgene_packet(kind: int, payload: bytes) -> bytes:
    return struct.pack(">BI", kind, len(payload)) + payload


def snapgene(molecule: Molecule) -> bytes:
    """A SnapGene file built from the packet structure Biopython documents and reads.

    Primer binding sites go into the primers packet, everything else into the features
    packet. A segment across the origin is written as one range with start > end.
    """
    length = len(molecule.sequence)
    features_xml = []
    primers_xml = []
    for feature in molecule.features:
        ordered = sorted(feature.segments)
        if len(ordered) > 1 and ordered[0][0] == 0 and ordered[-1][1] == length:
            wrapped = (ordered[-1][0], ordered[0][1])
            ordered = [wrapped, *ordered[1:-1]]
        if feature.type == "primer_bind":
            ((start, end),) = ordered
            # SnapGene writes primer sites 0-based with an inclusive end.
            primers_xml.append(
                f"<Primer name={quoteattr(feature.label)} "
                f"sequence={quoteattr(molecule.extract(feature).lower())}>"
                f'<BindingSite location="{start}-{end - 1}" '
                f'boundStrand="{0 if feature.strand == 1 else 1}" '
                f"annealedBases={quoteattr(molecule.extract(feature).lower())}/>"
                "</Primer>"
            )
            continue
        segments = "".join(
            f'<Segment range="{start + 1}-{end}" type="standard"/>' for start, end in ordered
        )
        qualifiers = "".join(
            f"<Q name={quoteattr(key)}><V text={quoteattr(value)}/></Q>"
            for key, value in feature.qualifiers
            if key != "label"
        )
        directionality = 1 if feature.strand == 1 else 2
        features_xml.append(
            f"<Feature name={quoteattr(feature.label)} type={quoteattr(feature.type)} "
            f'directionality="{directionality}">{segments}{qualifiers}</Feature>'
        )
    notes = (
        "<Notes><Type>Synthetic</Type><LastModified>2026.11.12</LastModified>"
        f"<Comments>{escape(molecule.description)}</Comments></Notes>"
    )
    return (
        _snapgene_packet(0x09, b"SnapGene" + struct.pack(">HHH", 1, 15, 19))
        + _snapgene_packet(
            0x00,
            bytes([1 if molecule.circular else 0]) + molecule.sequence.lower().encode("ascii"),
        )
        + _snapgene_packet(0x05, ("<Primers>" + "".join(primers_xml) + "</Primers>").encode())
        + _snapgene_packet(0x0A, ("<Features>" + "".join(features_xml) + "</Features>").encode())
        + _snapgene_packet(0x06, notes.encode("utf-8"))
    )


# --------------------------------------------------------------------------- reads


@dataclass
class Read:
    name: str
    calls: str
    qualities: list[int]
    well: str = ""
    comment: str = ""


def _sanger_quality(index: int, length: int, rng: random.Random) -> int:
    if index < 12:
        value = 4 + index
    elif index < 40:
        value = 16 + (index - 12) * 1.25
    elif index < 0.78 * length:
        value = 52
    else:
        value = 52 - (index - 0.78 * length) * 48 / (0.22 * length)
    return max(2, min(62, round(value + rng.gauss(0, 4))))


def sanger_read(
    template: str,
    primer: str,
    rng: random.Random,
    *,
    name: str,
    well: str,
    length: int = 900,
    mixed_with: str = "",
    failed: bool = False,
) -> Read:
    """Simulate the base calls of a Sanger read primed by ``primer`` on a circular template.

    The first called base lies some 30-45 bases past the primer; quality rises over the
    first 40 bases and falls off towards the end, where errors, unread bases (N) and
    stray insertions turn up. Where ``mixed_with`` (a second template of equal length)
    differs, both bases are called with an IUPAC code, as with a mixed clone.
    """
    strand_template, other = template, mixed_with
    position = strand_template.find(primer)
    if position < 0:
        strand_template, other = revcomp(template), revcomp(mixed_with)
        position = strand_template.find(primer)
    assert position >= 0, f"{primer} does not bind"
    start = position + len(primer) + rng.randint(30, 45)
    true = (strand_template * 2)[start : start + length]
    second = (other * 2)[start : start + length] if other else ""

    calls: list[str] = []
    qualities: list[int] = []
    for index, base in enumerate(true):
        if failed:
            quality = rng.randint(2, 9)
            call = "N" if rng.random() < 0.7 else rng.choice("ACGT")
        elif second and second[index] != base:
            quality = rng.randint(9, 18)
            call = CODE_FOR[frozenset(base + second[index])]
        else:
            quality = _sanger_quality(index, length, rng)
            if quality < 10 and rng.random() < 0.6:
                call = "N"
            elif rng.random() < 10 ** (-quality / 10):
                call = rng.choice([b for b in "ACGT" if b != base])
            else:
                call = base
        calls.append(call)
        qualities.append(quality)
        if not failed and quality < 14 and rng.random() < 0.04:
            calls.append(rng.choice("ACGTN"))
            qualities.append(rng.randint(2, 8))
    return Read(name, "".join(calls), qualities, well)


def ab1(read: Read, rng: random.Random, *, lane: int, run_time: tuple[int, int]) -> bytes:
    """An ABIF file with simulated traces, written after the published ABIF layout.

    Carries the tags that readers use: analysed traces DATA9-12 in the order of FWO_1,
    base calls PBAS, peak positions PLOC and qualities PCON (each as edited copy 1 and
    as called copy 2), sample name, well, run date and time.
    """
    count = len(read.calls)
    peaks = []
    x = 18.0
    for index in range(count):
        x += 11.0 + (2.0 if index < 30 else 0.0) + rng.uniform(-0.9, 0.9)
        peaks.append(round(x))
    size = peaks[-1] + 40
    channels = {base: [0.0] * size for base in "GATC"}
    for index, (call, quality) in enumerate(zip(read.calls, read.qualities, strict=True)):
        rise = min(1.0, (index + 8) / 40)
        fall = (
            1.0 if index < 0.75 * count else max(0.15, 1 - (index - 0.75 * count) / (0.4 * count))
        )
        height = 1800 * rise * fall * rng.uniform(0.55, 1.0)
        sigma = 2.4 + 1.6 * index / count
        if call in "ACGT":
            shares = [(call, 1.0)]
        elif call == "N":
            shares = [(base, rng.uniform(0.15, 0.4)) for base in rng.sample("ACGT", 3)]
        else:
            shares = [(base, rng.uniform(0.4, 0.6)) for base in IUPAC[call]]
        noise = max(0.0, (40 - quality) / 40) * 0.45
        if noise:
            shares.append((rng.choice("ACGT"), noise * rng.uniform(0.3, 1.0)))
        center = peaks[index]
        for base, share in shares:
            for point in range(max(0, center - 9), min(size, center + 10)):
                channels[base][point] += (
                    height * share * math.exp(-((point - center) ** 2) / (2 * sigma * sigma))
                )
    traces = {
        base: [min(32000, int(value + rng.uniform(0, 20))) for value in channel]
        for base, channel in channels.items()
    }

    def pstring(text: str) -> bytes:
        data = text.encode("ascii")
        return bytes([len(data)]) + data

    calls = read.calls.encode("ascii")
    locations = struct.pack(f">{count}h", *peaks)
    qualities = bytes(read.qualities)
    tags: list[tuple[str, int, int, int, int, bytes]] = []
    for number, base in enumerate("GATC", start=9):
        tags.append(("DATA", number, 4, 2, size, struct.pack(f">{size}h", *traces[base])))
    for number in (1, 2):
        tags.append(("PBAS", number, 2, 1, count, calls))
        tags.append(("PLOC", number, 4, 2, count, locations))
        tags.append(("PCON", number, 2, 1, count, qualities))
        tags.append(("RUND", number, 10, 4, 1, struct.pack(">h2B", 2026, 11, 10)))
        tags.append(("RUNT", number, 11, 4, 1, struct.pack(">4B", *run_time, number * 20, 0)))
    texts = (
        ("SMPL", read.name),
        ("TUBE", read.well),
        ("MCHN", "simulated"),
        ("DySN", "Z-BigDyeV3"),
        ("CMNT", read.comment or "Simulated trace, not a measurement"),
    )
    for name, text in texts:
        data = pstring(text)
        tags.append((name, 1, 18, 1, len(data), data))
    tags.append(("FWO_", 1, 2, 1, 4, b"GATC"))
    tags.append(("MODL", 1, 2, 1, 4, b"3730"))
    tags.append(("LANE", 1, 4, 2, 1, struct.pack(">h", lane)))
    tags.append(("SPAC", 1, 7, 4, 1, struct.pack(">f", 11.9)))
    tags.append(("S/N%", 1, 4, 2, 4, struct.pack(">4h", 410, 520, 380, 450)))

    header_size = 128
    blob = bytearray()
    directory = bytearray()
    for name, number, kind, element_size, elements, data in tags:
        if len(data) <= 4:
            offset_field = data.ljust(4, b"\0")
        else:
            offset_field = struct.pack(">i", header_size + len(blob))
            blob += data
        directory += struct.pack(
            ">4sIhhii4si",
            name.encode("ascii"),
            number,
            kind,
            element_size,
            elements,
            len(data),
            offset_field,
            0,
        )
    header = b"ABIF" + struct.pack(
        ">h4sIhhiiii",
        101,
        b"tdir",
        1,
        1023,
        28,
        len(tags),
        len(directory),
        header_size + len(blob),
        0,
    )
    return header.ljust(header_size, b"\0") + bytes(blob) + bytes(directory)


def _run_before(sequence: str, position: int) -> int:
    """How many bases before ``position`` equal the base there."""
    count = 0
    while position - count - 1 >= 0 and sequence[position - count - 1] == sequence[position]:
        count += 1
    return count


def fastq(reads: Iterable[Read]) -> str:
    lines = []
    for read in reads:
        lines += ["@" + read.name, read.calls, "+", "".join(chr(33 + q) for q in read.qualities)]
    return "\n".join(lines) + "\n"


def nanopore_reads(template: str, rng: random.Random, count: int) -> list[Read]:
    """Whole-plasmid reads: random start and strand, about 6 % substitutions and indels."""
    reads = []
    size = len(template)
    for number in range(1, count + 1):
        start = rng.randrange(size)
        bases = template[start:] + template[:start]
        if rng.random() < 0.5:
            bases = revcomp(bases)
        if rng.random() < 0.3:
            bases = bases[: rng.randint(size // 4, size)]
        calls: list[str] = []
        qualities: list[int] = []
        for base in bases:
            roll = rng.random()
            if roll < 0.02:
                continue
            if roll < 0.035:
                calls.append(rng.choice("ACGT"))
                qualities.append(rng.randint(3, 9))
            if roll < 0.055:
                calls.append(rng.choice([b for b in "ACGT" if b != base]))
                qualities.append(rng.randint(4, 12))
                continue
            calls.append(base)
            qualities.append(rng.randint(10, 32))
        read_id = "-".join(f"{rng.getrandbits(bits * 4):0{bits}x}" for bits in (8, 4, 4, 4, 12))
        name = (
            f"{read_id} runid=sim0001 read={number} ch={rng.randint(1, 512)} "
            f"start_time=2026-11-10T{8 + number // 10:02d}:{number * 7 % 60:02d}:00Z"
        )
        reads.append(Read(name, "".join(calls), qualities))
    return reads


# --------------------------------------------------------------------------- plasmids


MCS_T7 = "GCGGCCGCAAGCTTGTCGACGAATTCCTCGAG"  # NotI HindIII SalI EcoRI XhoI


def build_t7_egfp(library: dict[str, Element], rng: random.Random) -> Molecule:
    c = Construct(rng, library)
    c.spacer(60)
    c.part("M13 rev", "primer_bind", M13_REV, qualifiers=[("note", "sequencing primer site")])
    c.spacer(30)
    c.element("T7 promoter")
    c.element("lac operator")
    c.spacer(18)
    c.part("RBS", "RBS", "AAGGAG")
    c.add("ATATACC")
    cds_start, _ = c.add("ATGGGCAGCAGC")
    c.part("6xHis", "misc_feature", HIS6, qualifiers=[("note", "His tag")])
    c.add("AGCAGCGGC")
    c.element("thrombin site")
    _, cds_end = c.add(library["EGFP"].sequence[3:])
    c.annotate(
        "CDS",
        cds_start,
        cds_end,
        qualifiers=[
            ("label", "His-EGFP"),
            ("gene", "egfp"),
            ("product", "His-tagged EGFP with thrombin site"),
            ("note", "EGFP from library entry EGFP (GenBank U55762.1) without its start codon"),
        ],
    )
    c.part("MCS", "misc_feature", MCS_T7, qualifiers=[("note", "NotI HindIII SalI EcoRI XhoI")])
    c.spacer(25)
    # The T7 terminator primer binds the bottom strand and overlaps the terminator.
    start, _ = c.add("CCGCTGAGCAATAA")
    _, end = c.add(T7_TERMINATOR)
    c.annotate("terminator", end - len(T7_TERMINATOR), end, 1, [("label", "T7 terminator")])
    c.annotate(
        "primer_bind",
        start,
        start + len(T7_TERM_PRIMER),
        -1,
        [("label", "T7term"), ("note", "sequencing primer site")],
    )
    c.spacer(40)
    c.part("M13 fwd", "primer_bind", M13_FWD, -1, [("note", "sequencing primer site")])
    c.spacer(50)
    c.element("f1 ori", -1)
    c.spacer(80)
    c.element("NeoR/KanR", -1, "KanR")
    c.spacer(120)
    c.element("p15A ori")
    c.spacer(60)
    lacI = c.element("lacI", -1)
    c.spacer(40)
    c.mark("T7", "primer_bind", T7_PRIMER, [("note", "sequencing primer site")])
    molecule = c.molecule(
        "pVG-T7-EGFP",
        True,
        "Sample T7 expression plasmid for His-tagged EGFP, kanamycin resistance, p15A ori",
    )
    # Put the origin into lacI, so that one feature runs across it.
    return rotate(molecule, lacI.start + 400)


def build_sv40_luc(library: dict[str, Element], rng: random.Random) -> Molecule:
    c = Construct(rng, library)
    c.spacer(40)
    c.element("upstream poly(A) signal (pGL3)")
    c.spacer(30)
    c.element("SV40 enhancer (72 bp repeat)")
    c.element("SV40 ori (core)")
    c.spacer(25)
    c.add("GCCACC")
    c.element("luc+")
    c.element("SV40 late poly(A) signal")
    c.spacer(60)
    c.element("f1 ori")
    c.spacer(70)
    c.element("AmpR", -1)
    c.spacer(100)
    c.element("p15A ori")
    c.spacer(50)
    for primer in ("RVprimer3", "GLprimer2"):
        c.mark(primer, "primer_bind", library[primer].sequence, [("note", "sequencing primer")])
    return c.molecule(
        "pVG-SV40-luc",
        True,
        "Sample luciferase reporter plasmid with SV40 enhancer, ampicillin resistance",
    )


def build_ara_gst(library: dict[str, Element], rng: random.Random) -> Molecule:
    c = Construct(rng, library)
    c.spacer(30)
    c.element("araC", -1)
    c.spacer(150)
    c.element("araC promoter", -1)
    c.spacer(70)
    c.element("araBAD promoter")
    c.spacer(20)
    c.part("RBS", "RBS", "AGGAGG")
    c.add("AATTAACC")
    c.element("GST")
    c.part(
        "MCS",
        "misc_feature",
        "GGTACCGAGCTCTCTAGACTGCAG",
        qualifiers=[("note", "KpnI SacI XbaI PstI")],
    )
    c.spacer(30)
    c.element("rrnB terminator")
    c.spacer(50)
    c.element("CmR", -1)
    c.spacer(90)
    c.element("p15A ori")
    c.spacer(40)
    c.mark("thrombin site", "misc_feature", library["thrombin site"].sequence)
    return c.molecule(
        "pVG-ara-GST",
        True,
        "Sample arabinose-inducible GST expression plasmid, chloramphenicol resistance",
    )


def build_bac(library: dict[str, Element], rng: random.Random, target: int) -> Molecule:
    """A BAC-sized construct: random genes on both strands, some spliced, and repeats."""
    c = Construct(rng, library)
    extras = ["CmR", "oriR101", "repA101ts", "FRT", "lacI", "AmpR", "rrnB terminator"]
    number = 0
    while c.length < target - 3100:  # a gene with introns adds up to ~3 kb
        c.add(random_dna(rng, rng.randint(80, 600)))
        number += 1
        roll = rng.random()
        if roll < 0.06:
            unit = random_dna(rng, rng.randint(2, 6))
            start, end = c.add(unit * rng.randint(10, 40))
            c.annotate(
                "repeat_region",
                start,
                end,
                1,
                [("rpt_type", "tandem"), ("rpt_unit_seq", unit.lower())],
            )
            continue
        if roll < 0.1 and extras:
            c.element(extras.pop(0), rng.choice((1, -1)))
            continue
        if roll < 0.12:
            start, end = c.add(LOXP)
            c.annotate("protein_bind", start, end, 1, [("label", "loxP"), ("bound_moiety", "Cre")])
            continue
        codons = rng.randint(80, 600)
        orf = "ATG" + "".join(rng.choice(SENSE_CODONS) for _ in range(codons)) + rng.choice(STOPS)
        exons = [(0, len(orf))]
        transcript = orf
        if rng.random() < 0.12:  # split by one or two introns
            cuts = sorted(rng.sample(range(30, len(orf) - 30), rng.randint(1, 2)))
            pieces = [orf[a:b] for a, b in zip([0, *cuts], [*cuts, len(orf)], strict=True)]
            transcript, exons, position = "", [], 0
            for index, piece in enumerate(pieces):
                if index:
                    intron = "GT" + random_dna(rng, rng.randint(60, 300)) + "AG"
                    transcript += intron
                    position += len(intron)
                exons.append((position, position + len(piece)))
                transcript += piece
                position += len(piece)
        strand = rng.choice((1, -1))
        start, end = c.add(transcript if strand == 1 else revcomp(transcript))
        size = end - start
        segments = [
            (start + a, start + b) if strand == 1 else (start + size - b, start + size - a)
            for a, b in exons
        ]
        tag = f"VG_{number * 5:05d}"
        c.annotate("gene", start, end, strand, [("locus_tag", tag)])
        product = rng.choice(
            ("hypothetical protein", "putative transporter", "putative kinase", "conserved protein")
        )
        c.features.append(Feat("CDS", strand, segments, [("locus_tag", tag), ("product", product)]))
    c.spacer(target - c.length)
    molecule = c.molecule(
        "BAC-sim-200kb", True, "Simulated BAC-sized construct for trying large sequences"
    )
    middle = next(
        f
        for f in molecule.features
        if f.type == "CDS" and f.strand == 1 and len(f.segments) == 1 and f.start > 100_000
    )
    return rotate(molecule, middle.start + 90)


# --------------------------------------------------------------------------- search


SEARCH_MOTIF = "ACGTTGCAAGGCTTAACCGG"
SEARCH_PATTERNS = (
    ("GGTCTC", 0, "BsaI-Erkennungsstelle, nicht palindromisch"),
    ("GAATTC", 0, "EcoRI, palindromisch"),
    (SEARCH_MOTIF, 0, "20-mer, exakt"),
    (SEARCH_MOTIF, 1, "20-mer, bis 1 Mismatch"),
    (SEARCH_MOTIF, 2, "20-mer, bis 2 Mismatches"),
    ("CCWGG", 0, "IUPAC W = A/T (Dcm-Stelle)"),
    ("CAGNNNNNNNNCTG", 0, "N im Muster passt auf alles, auch auf N"),
    ("CAGTTTTTTTTCTG", 0, "N in der Sequenz passt nicht auf T"),
)


def _matches(base: str, code: str) -> bool:
    return set(IUPAC.get(base, base)) <= set(IUPAC[code]) and (base != "N" or code == "N")


def brute_force_hits(sequence: str, pattern: str, circular: bool, mismatches: int):
    """Every hit as (1-based start, strand, mismatches); palindromes once, forward."""
    size = len(pattern)
    text = sequence + sequence[: size - 1] if circular else sequence
    starts = len(sequence) if circular else len(sequence) - size + 1
    searches = [(pattern, "+")]
    if revcomp(pattern) != pattern:
        searches.append((revcomp(pattern), "-"))
    hits = []
    for wanted, strand in searches:
        for start in range(starts):
            window = text[start : start + size]
            differences = sum(not _matches(b, p) for b, p in zip(window, wanted, strict=True))
            if differences <= mismatches:
                hits.append((start + 1, strand, differences))
    return sorted(hits)


def build_search_test(rng: random.Random) -> Molecule:
    def mutate(motif: str, offsets: Iterable[int]) -> str:
        bases = list(motif)
        for offset in offsets:
            bases[offset] = {"A": "C", "C": "G", "G": "T", "T": "A"}[bases[offset]]
        return "".join(bases)

    placed = (
        (20, "GGTCTC", "BsaI forward"),
        (80, "GAGACC", "BsaI reverse"),
        (140, "GAATTC", "EcoRI"),
        (160, SEARCH_MOTIF, "motif exact"),
        (200, mutate(SEARCH_MOTIF, [10]), "motif 1 mismatch"),
        (235, mutate(SEARCH_MOTIF, [3, 15]), "motif 2 mismatches"),
        (262, "CAGNNNNNNNNCTG", "unread bases"),
        (282, "CCAGG", "CCWGG with A"),
        (289, "CCTGG", "CCWGG with T"),
    )
    expected = {
        ("GGTCTC", 0): [(21, "+"), (81, "-"), (298, "+")],
        ("GAATTC", 0): [(141, "+")],
        (SEARCH_MOTIF, 0): [(161, "+")],
        (SEARCH_MOTIF, 1): [(161, "+"), (201, "+")],
        (SEARCH_MOTIF, 2): [(161, "+"), (201, "+"), (236, "+")],
        ("CCWGG", 0): [(283, "+"), (290, "+")],
        ("CAGNNNNNNNNCTG", 0): [(263, "+")],
        ("CAGTTTTTTTTCTG", 0): [],
    }
    for _ in range(10_000):
        bases = list(random_dna(rng, 300))
        for position, motif, _label in placed:
            bases[position : position + len(motif)] = motif
        bases[297:300] = "GGT"
        bases[0:3] = "CTC"
        sequence = "".join(bases)
        found = {
            (pattern, mismatches): [
                (start, strand)
                for start, strand, _ in brute_force_hits(sequence, pattern, True, mismatches)
            ]
            for pattern, mismatches, _ in SEARCH_PATTERNS
        }
        if found == expected:
            break
    else:
        raise AssertionError("no clean background found")
    features = [
        Feat("misc_feature", 1, [(position, position + len(motif))], [("label", label)])
        for position, motif, label in placed
    ]
    features[1].strand = -1
    features.append(
        Feat("misc_feature", 1, [(297, 300), (0, 3)], [("label", "BsaI across origin")])
    )
    return Molecule(
        "search_test", sequence, True, features, "Search test: motifs at known positions"
    )


# --------------------------------------------------------------------------- alignments


@dataclass
class Variant:
    """A variant of a reference sequence; positions are 0-based on the reference.

    ``substitutions`` replace one base, ``deletions`` remove bases, ``insertions`` add text
    before a reference position.
    """

    name: str
    note: str
    substitutions: dict[int, str] = field(default_factory=dict)
    deletions: set[int] = field(default_factory=set)
    insertions: dict[int, str] = field(default_factory=dict)


def aligned_rows(reference: str, variants: Sequence[Variant]) -> list[tuple[str, str]]:
    """The true alignment of the variants, known from how they were made."""
    rows = {variant.name: [] for variant in variants}
    for position in range(len(reference) + 1):
        width = max((len(v.insertions.get(position, "")) for v in variants), default=0)
        for variant in variants:
            row = rows[variant.name]
            row.append(variant.insertions.get(position, "").ljust(width, "-"))
            if position < len(reference):
                if position in variant.deletions:
                    row.append("-")
                else:
                    row.append(variant.substitutions.get(position, reference[position]))
    return [(name, "".join(row)) for name, row in rows.items()]


def translate_aligned(row: str) -> str:
    """Translate a codon-aligned row; a gap codon becomes one gap."""
    codons = [row[i : i + 3] for i in range(0, len(row), 3)]
    assert all(codon == "---" or "-" not in codon for codon in codons), row
    return "".join(
        "-" if codon == "---" else str(Seq(codon).translate(table=11)) for codon in codons
    )


def clustal(rows: Sequence[tuple[str, str]], width: int = 60) -> str:
    """A Clustal file with a conservation line (``*`` where every row agrees)."""
    pad = max(len(name) for name, _ in rows) + 4
    length = len(rows[0][1])
    lines = ["CLUSTAL W (1.83) multiple sequence alignment", "", ""]
    for start in range(0, length, width):
        block = [(name, letters[start : start + width]) for name, letters in rows]
        for name, part in block:
            lines.append(name.ljust(pad) + part)
        marks = "".join(
            "*" if len({part[i] for _, part in block}) == 1 and block[0][1][i] != "-" else " "
            for i in range(len(block[0][1]))
        )
        lines += [" " * pad + marks, ""]
    return "\n".join(lines)


# --------------------------------------------------------------------------- Clone Manager

CM_MAGIC = b"\x1aSES"


def _cm_record(record_type: int, fields: Sequence[tuple[int, bytes]]) -> bytes:
    """A record as core/io/_clonemanager.py describes it, ended by tag 0xffff."""
    fields = [*fields, (0xFFFF, b"")]
    head = struct.pack("<HH", record_type, len(fields))
    head += b"".join(struct.pack("<HHI", tag, 0, len(value)) for tag, value in fields)
    return head + b"".join(value for _, value in fields)


def _cm_text(text: str) -> bytes:
    return text.encode("cp1252") + b"\0"


def _cm_int(value: int) -> bytes:
    return struct.pack("<i", value)


def clone_manager(molecule: Molecule, *, stated_length: int | None = None) -> bytes:
    """A Clone Manager sequence file after the layout documented in Klados's reader.

    Only single-segment features and features across the origin are written: the format
    has a 5' and a 3' end per feature and nothing else.
    """
    length = len(molecule.sequence)
    fields = [
        (0x0C00, _cm_text(molecule.name)),
        (0x0C01, _cm_text(molecule.description)),
        (0x0901, _cm_int(length if stated_length is None else stated_length)),
        (0x0800, _cm_text(molecule.sequence)),
        (0x0808, b"EcoRI\0BamHI\0"),
    ]
    for feature in molecule.features:
        segments = feature.segments
        wraps = len(segments) == 2 and {segments[0][0], segments[-1][0]} & {0}
        if len(segments) != 1 and not wraps:
            continue
        if feature.strand == -1:
            five, three = segments[0][1], segments[-1][0] + 1
        else:
            five, three = segments[0][0] + 1, segments[-1][1]
        record = _cm_record(
            0,
            [
                (0x0C00, _cm_text(feature.label)),
                (0x0901, _cm_int(five)),
                (0x0902, _cm_int(three)),
                (0x0903, _cm_int(1 if feature.strand == -1 else 0)),
            ],
        )
        fields.append((0x0408, record))
    return CM_MAGIC + struct.pack("<I", 5) + _cm_record(0x0000, fields)


def clone_manager_alignment(rows: Sequence[tuple[str, str]], source: str) -> bytes:
    """A Clone Manager alignment (top record 0x000a, one 0x0409 record per row)."""
    fields = [
        (
            0x0409,
            _cm_record(
                0,
                [
                    (0x0800, _cm_text(letters)),
                    (0x0801, _cm_text(source)),
                    (0x0C00, _cm_text(name)),
                    (0x0C01, _cm_text(f"{name} (synthetic)")),
                ],
            ),
        )
        for name, letters in rows
    ]
    return CM_MAGIC + struct.pack("<I", 5) + _cm_record(0x000A, fields)


# --------------------------------------------------------------------------- output


@dataclass
class Output:
    root: Path
    entries: list[tuple[str, str]] = field(default_factory=list)

    def write(self, relative: str, data: str | bytes, note: str, *, encoding="utf-8") -> None:
        path = self.root / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data if isinstance(data, bytes) else data.encode(encoding))
        self.entries.append((relative, note))


def origin_lines(sequence: str) -> str:
    lines = ["ORIGIN"]
    for start in range(0, len(sequence), 60):
        blocks = " ".join(wrap(sequence[start : start + 60].lower(), 10))
        lines.append(f"{start + 1:>9} {blocks}")
    return "\n".join(lines) + "\n//\n"


def genbank_header(name: str, length: int, extra: str = "", topology: str = "linear") -> str:
    return (
        f"LOCUS       {name:<16} {length:>11} bp    DNA     {topology:<8} SYN {DATE}\n"
        f"DEFINITION  {extra or '.'}\n"
        "ACCESSION   .\nVERSION     .\nKEYWORDS    sample.\n"
        "SOURCE      synthetic construct\n  ORGANISM  synthetic construct\n"
        "            other sequences; artificial sequences.\n"
        "FEATURES             Location/Qualifiers\n"
    )


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT, help="target folder")
    args = parser.parse_args(argv)

    library = load_library(LIBRARY_FILE)
    out = Output(args.out)
    rng = random.Random(SEED)

    t7 = build_t7_egfp(library, random.Random(rng.random()))
    sv40 = build_sv40_luc(library, random.Random(rng.random()))
    ara = build_ara_gst(library, random.Random(rng.random()))
    plasmids = (t7, sv40, ara)
    egfp = library["EGFP"].sequence

    # ------------------------------------------------------------ plasmids
    out.write(
        "plasmids/pVG-T7-EGFP.gb",
        flat_file([t7], "genbank"),
        "Hauptbeispiel, zirkulär, reich annotiert: CDS mit /translation, Features auf beiden "
        "Strängen, Primer-Bindestellen, lacI läuft über den Ursprung (zwei Segmente).",
    )
    out.write(
        "plasmids/pVG-T7-EGFP.embl",
        flat_file([t7], "embl"),
        "Dasselbe Plasmid als EMBL. Karte, Features und Sequenz müssen gleich aussehen.",
    )
    out.write(
        "plasmids/pVG-T7-EGFP.dna",
        snapgene(t7),
        "Dasselbe Plasmid als SnapGene-Datei, mit Primer-Paket (Primer erscheinen als "
        "primer_bind) und Notizen. Nach der dokumentierten Paketstruktur gebaut, keine echte "
        "SnapGene-Datei. lacI (Gegenstrang, über den Ursprung) muss dieselbe Sequenz und "
        "Translation haben wie in der .gb.",
    )
    out.write(
        "plasmids/pVG-T7-EGFP.fasta",
        fasta([(t7.name + " " + t7.description, t7.sequence)]),
        "Nur die Sequenz, ohne Features und Topologie (FASTA kennt keine): gut zum Ausprobieren "
        "der automatischen Annotation mit der Standard-Bibliothek.",
    )
    out.write(
        "plasmids/pVG-SV40-luc.gb",
        flat_file([sv40], "genbank"),
        "Reporterplasmid, zirkulär, Ursprung vor dem ersten Feature. Enthält zwei Primer-"
        "Bindestellen aus der Bibliothek, eine davon im luc+-Gen auf dem Gegenstrang.",
    )
    out.write(
        "plasmids/pVG-SV40-luc.dna",
        snapgene(sv40),
        "Dasselbe als SnapGene-Datei.",
    )
    out.write(
        "plasmids/pVG-ara-GST.gb",
        flat_file([ara], "genbank"),
        "Bakterielles Expressionsplasmid mit vielen Elementen auf dem Gegenstrang "
        "(araC, araC-Promotor, CmR).",
    )

    # ------------------------------------------------------------ primers
    fwd = "gatcCATATG" + egfp[3:24]
    rev = "gatcCTCGAG" + revcomp(egfp[-21:])
    codon = 66  # Y67 of EGFP (Y66 in the numbering of wild-type GFP)
    assert translate(egfp)[codon] == "Y"
    left, right = egfp[codon * 3 - 15 : codon * 3], egfp[codon * 3 + 3 : codon * 3 + 18]
    mutagenic = left + "CAC" + right
    gibson_cuts = (0, 1700, 3300)
    size = len(sv40.sequence)
    doubled = sv40.sequence * 2
    gibson = []
    for index, cut in enumerate(gibson_cuts):
        following = gibson_cuts[(index + 1) % len(gibson_cuts)]
        begin = (cut - 12) % size
        stop = following + 13 if following > cut else size + following + 13
        if begin > cut:
            begin -= size
        gibson.append(doubled[begin + size : stop + size] if begin < 0 else doubled[begin:stop])
    cloning = [
        ("EGFP_NdeI_fw", fwd),
        ("EGFP_XhoI_rv", rev),
        ("EGFP_Y67H_fw", mutagenic),
        ("EGFP_Y67H_rv", revcomp(mutagenic)),
        ("EGFP_Y67_NNK_fw", left + "NNK" + right),
    ]
    for index, fragment in enumerate(gibson, start=1):
        cloning.append((f"Gib_F{index}_fw", fragment[:45]))
        cloning.append((f"Gib_F{index}_rv", revcomp(fragment[-45:])))
    out.write(
        "primers/sequencing_primers.fasta",
        fasta(
            list(SEQUENCING_PRIMERS)
            + [(n, library[n].sequence) for n in ("GLprimer2", "RVprimer3")]
        ),
        "Gängige Sequenzierprimer, ein Datensatz je Primer. Alle sollten als Primer erkannt "
        "werden.",
    )
    out.write(
        "primers/cloning_primers.fasta",
        fasta(cloning),
        "Klonierungsprimer mit Überhängen in Kleinbuchstaben (NdeI/XhoI für EGFP), ein "
        "Mutagenese-Paar (Y67H), ein degenerierter NNK-Primer (IUPAC) und Gibson-Primer mit "
        "25 nt Überlappung für die drei Fragmente in fragments/.",
    )
    out.write("primers/T7.fasta", fasta([("T7", T7_PRIMER)]), "Ein einzelner Primer.")
    boundary_rng = random.Random(rng.random())
    out.write(
        "primers/length_limit.fasta",
        fasta(
            [
                ("oligo_70nt", random_dna(boundary_rng, 70)),
                ("oligo_71nt", random_dna(boundary_rng, 71)),
            ],
            width=0,
        ),
        "Grenzfall der Erkennung: 70 nt gilt noch als Primer, 71 nt nicht mehr.",
    )

    # ------------------------------------------------------------ fragments
    pcr = Molecule(
        "PCR_EGFP",
        fwd.upper() + egfp[24:] + revcomp(rev).upper(),
        False,
        description="PCR product: EGFP with NdeI and XhoI sites",
    )
    pcr_size = len(pcr.sequence)
    pcr.features = [
        Feat("primer_bind", 1, [(0, len(fwd))], [("label", "EGFP_NdeI_fw")]),
        Feat("primer_bind", -1, [(pcr_size - len(rev), pcr_size)], [("label", "EGFP_XhoI_rv")]),
        Feat("misc_feature", 1, [(4, 10)], [("label", "NdeI site")]),
        Feat("misc_feature", 1, [(pcr_size - 10, pcr_size - 4)], [("label", "XhoI site")]),
        Feat("CDS", 1, [(7, 7 + len(egfp))], [("label", "EGFP"), ("gene", "egfp")]),
    ]
    assert pcr.extract(pcr.features[4]) == egfp
    out.write(
        "fragments/PCR_EGFP_NdeI-XhoI.gb",
        flat_file([pcr], "genbank"),
        "Lineares PCR-Produkt mit Primer-Bindestellen an beiden Enden und den Schnittstellen "
        "aus den Primer-Überhängen.",
    )
    out.write(
        "fragments/gibson_pVG-SV40-luc_3_fragments.fasta",
        fasta([(f"Gibson_F{i}", fragment) for i, fragment in enumerate(gibson, start=1)]),
        "Drei lineare Fragmente mit je 25 bp Überlappung, die zusammen pVG-SV40-luc ergeben "
        "(für die spätere Gibson-Simulation). Mehrere Datensätze in einer Datei.",
    )
    t7_primer_record = Molecule("T7_primer", T7_PRIMER, False, description="T7 primer")
    out.write(
        "fragments/three_records.gb",
        flat_file([t7, pcr, t7_primer_record], "genbank"),
        "Drei GenBank-Datensätze in einer Datei: Plasmid, PCR-Produkt, Primer. Testet die "
        "Datensatz-Liste und die Erkennung je Datensatz.",
    )
    mixed_rng = random.Random(rng.random())
    mixed: list[tuple[str, str]] = []
    for number in range(1, 9):
        mixed.append((f"oligo_{number:02d}", random_dna(mixed_rng, mixed_rng.randint(18, 35))))
    for name in ("clone7_seq", "B03_x_T7", "probe_sanger", "c2_read"):
        bases = list(random_dna(mixed_rng, mixed_rng.randint(600, 1100)))
        for _ in range(mixed_rng.randint(0, 6)):
            bases[mixed_rng.randrange(len(bases))] = "N"
        mixed.append((name, "".join(bases)))
    for number in range(1, 5):
        mixed.append((f"unnamed_{number}", random_dna(mixed_rng, 700)))
    for number in range(1, 35):
        mixed.append(
            (
                f"fragment_{number:02d} length test",
                random_dna(mixed_rng, mixed_rng.randint(150, 6000)),
            )
        )
    mixed_rng.shuffle(mixed)
    out.write(
        "fragments/mixed_50_records.fasta",
        fasta(mixed),
        "50 Datensätze gemischt: Oligos (18-35 nt), Reads mit verräterischem Namen oder N, "
        "gleich lange Sequenzen ohne Hinweis, Fragmente bis 6 kb. Für Datensatz-Liste und "
        "Erkennung.",
    )
    mrna = (
        "GGGAGACCCAAGCUGGCUAGCGCCACC" + egfp.replace("T", "U") + "UAAAGCGGCCGCAAAAAAAAAAAAAAAAAAAA"
    )
    out.write(
        "fragments/rna.fasta",
        fasta([("EGFP_mRNA in vitro transcript", mrna), ("siRNA_21nt", "GCAAGCUGACCCUGAAGUUCA")]),
        "RNA mit U statt T: ein mRNA-Transkript und ein 21-nt-siRNA, das trotz Länge kein "
        "Primer sein soll.",
    )

    # ------------------------------------------------------------ sequencing
    sanger_rng = random.Random(rng.random())
    template = t7.sequence
    cds = t7.find("His-EGFP")
    ((cds_start, _),) = cds.segments
    egfp_offset = cds_start + len(t7.extract(cds)) - len(egfp) + 3
    mutation_at = egfp_offset + codon * 3 - 3
    assert template[mutation_at : mutation_at + 3] == "TAC"
    mutant = template[:mutation_at] + "CAC" + template[mutation_at + 3 :]
    deletion_at = egfp_offset + 180 * 3
    clone2 = mutant[:deletion_at] + mutant[deletion_at + 1 :]
    silent_at = egfp_offset + 100 * 3 + 2
    mixture = (
        mutant[:silent_at]
        + {"A": "G", "G": "A", "C": "T", "T": "C"}[mutant[silent_at]]
        + mutant[silent_at + 1 :]
    )
    reads = {
        "clone1_T7": (
            sanger_read(template, T7_PRIMER, sanger_rng, name="clone1_T7", well="A01"),
            "Klon 1, T7-Primer, stimmt mit pVG-T7-EGFP überein.",
        ),
        "clone1_T7term": (
            sanger_read(template, T7_TERM_PRIMER, sanger_rng, name="clone1_T7term", well="A02"),
            "Klon 1, Gegenrichtung (T7term), also revers-komplementär zum Plasmid.",
        ),
        "clone2_T7": (
            sanger_read(clone2, T7_PRIMER, sanger_rng, name="clone2_T7", well="A03", length=950),
            "Klon 2 aus der Mutagenese: gewollte Mutation Y67H (TAC>CAC, Plasmid-"
            f"position {mutation_at + 1}) und eine ungewollte Deletion von 1 bp in "
            f"Codon 181 von EGFP (Position {deletion_at + 1}"
            + (
                f"; dort stehen gleiche Basen, Klados nennt wie bei VCF die linke Stelle "
                f"{deletion_at + 1 - _run_before(mutant, deletion_at)}"
                if _run_before(mutant, deletion_at)
                else ""
            )
            + ").",
        ),
        "clone2_T7term": (
            sanger_read(
                clone2, T7_TERM_PRIMER, sanger_rng, name="clone2_T7term", well="A03", length=950
            ),
            "Klon 2, Gegenrichtung (T7term): bestätigt dieselbe Mutation und Deletion wie "
            "clone2_T7 vom anderen Ende. Beide Richtungen eines Klons zusammen abgleichen.",
        ),
        "A04_clone3_M13R": (
            sanger_read(
                mutant, M13_REV, sanger_rng, name="A04_clone3_M13R", well="A04", mixed_with=mixture
            ),
            "Mischklon: zwei Plasmide, beide mit Y67H, die sich zusätzlich an "
            f"Position {silent_at + 1} unterscheiden; dort steht ein IUPAC-Code "
            "(Doppelpeak).",
        ),
        "A05_clone4_T7": (
            sanger_read(
                template,
                T7_PRIMER,
                sanger_rng,
                name="A05_clone4_T7",
                well="A05",
                length=160,
                failed=True,
            ),
            "Fehlgeschlagene Reaktion: kurz, fast nur N, niedrige Qualität.",
        ),
    }
    for lane, (name, (read, note)) in enumerate(reads.items(), start=1):
        read.comment = f"Simulated trace of {name}, not a measurement"
        out.write(
            f"sequencing/{name}.ab1",
            ab1(read, sanger_rng, lane=lane, run_time=(9, 30 + lane)),
            "Chromatogramm (ABIF) zu "
            + name
            + ". Primers → Sequencing Alignment legt es an pVG-T7-EGFP an; als Datei geöffnet "
            "gibt es nur die Basen.",
        )
        out.write(f"sequencing/{name}.seq", fasta([(name, read.calls)], width=60), note)
    raw = reads["clone1_T7"][0]
    out.write(
        "sequencing/clone1_T7_without_header.seq",
        "\n".join(wrap(raw.calls, 60)) + "\n",
        "Dieselbe Sequenz als reiner Text ohne Kopfzeile, wie manche Dienstleister .seq-Dateien "
        "liefern. Erwartet: wird als reine Sequenz gelesen und als Read erkannt.",
    )
    out.write(
        "sequencing/clone1_clone2_T7.fastq",
        fastq([reads["clone1_T7"][0], reads["clone2_T7"][0]]),
        "Zwei Sanger-Reads als FASTQ mit Qualitätswerten. FASTQ liest Klados noch nicht.",
    )
    wps_rng = random.Random(rng.random())
    lac = t7.find("lacI")
    snp = sorted(lac.segments)[-1][0] + 100
    clone5 = (
        template[:snp]
        + {"A": "C", "C": "A", "G": "T", "T": "G"}[template[snp]]
        + template[snp + 1 :]
    )
    turn = wps_rng.randrange(len(clone5))
    consensus = revcomp(clone5[turn:] + clone5[:turn])
    out.write(
        "sequencing/clone5_whole_plasmid_consensus.fasta",
        fasta([(f"clone5_consensus length={len(consensus)} coverage=48x", consensus)]),
        "Konsensus einer Vollplasmid-Sequenzierung von Klon 5: beliebiger Startpunkt, "
        f"Gegenstrang, eine Punktmutation in lacI (Position {snp + 1} in pVG-T7-EGFP). Als "
        "FASTA linear.",
    )
    out.write(
        "sequencing/clone5_whole_plasmid_reads.fastq",
        fastq(nanopore_reads(clone5, wps_rng, 25)),
        "25 simulierte Nanopore-Reads zu Klon 5 (rund 6 % Fehler). Für später.",
    )

    # ------------------------------------------------------------ large
    big_rng = random.Random(rng.random())
    bac = build_bac(library, big_rng, 200_000)
    out.write(
        "large/BAC-sim-200kb.gb",
        flat_file([bac], "genbank"),
        f"{len(bac.sequence):_} bp".replace("_", ".")
        + f", zirkulär, {len(bac.features)} Features (Gene, teils mit Introns, "
        "Wiederholungen, loxP, Bibliothekselemente); ein Gen über dem Ursprung. "
        "Richtwert für flüssige Darstellung.",
    )
    genome = []
    position = 0
    while position < 1_000_000:
        size = min(big_rng.randint(4000, 20000), 1_000_000 - position)
        chunk = "".join(big_rng.choices("ACGT", k=size))
        masked = big_rng.randint(300, min(3000, size))
        chunk = chunk[: size - masked] + chunk[size - masked :].lower()
        genome.append(chunk)
        position += size
    out.write(
        "large/genome_region_1Mb.fasta",
        fasta(
            [("sim_chr1:1-1000000 simulated genomic region, soft-masked", "".join(genome))],
            width=60,
        ),
        "1 Mb ohne Features, mit kleingeschriebenen (maskierten) Abschnitten wie in "
        "Genom-FASTA. Belastungstest über dem Richtwert.",
    )
    out.write(
        "large/one_line_200kb.fasta",
        fasta(
            [("one_line 200 kb in a single line", "".join(big_rng.choices("ACGT", k=200_000)))],
            width=0,
        ),
        "200 kb in einer einzigen Zeile, wie es manche Werkzeuge schreiben.",
    )

    # ------------------------------------------------------------ edge cases
    ara_text = flat_file([ara], "genbank")
    out.write(
        "edge_cases/windows_crlf_bom.gb",
        b"\xef\xbb\xbf" + ara_text.replace("\n", "\r\n").encode("utf-8"),
        "pVG-ara-GST mit Windows-Zeilenenden und UTF-8-BOM. Muss ohne Warnung laden.",
    )
    notes = Molecule(
        ara.name,
        ara.sequence,
        True,
        [
            *ara.features[:3],
            replace(
                ara.features[3],
                qualifiers=[
                    *ara.features[3].qualifiers,
                    ("note", "Lagerung bei -20 °C, 50 µl Aliquots \u2013 Müller, Größe geprüft"),
                ],
            ),
            *ara.features[4:],
        ],
        ara.description,
        "Kommentar mit Umlauten: Übung für Prüfungen",
    )
    out.write(
        "edge_cases/cp1252_umlauts.gb",
        flat_file([notes], "genbank").encode("cp1252"),
        "In Windows-1252 statt UTF-8 gespeichert, mit °, µ, Gedankenstrich und Umlauten in "
        "Notiz und Kommentar. Erwartet: Warnung zur Kodierung, Zeichen trotzdem richtig.",
    )
    out.write(
        "edge_cases/Plasmid für Übung (Kopie).gb",
        flat_file(
            [replace(sv40, comment="Notiz mit Umlauten: Größe überprüft, Maß 5 µl")], "genbank"
        ),
        "Dateiname mit Umlauten, Leerzeichen und Klammern; Inhalt UTF-8 mit Umlauten.",
    )
    long_name = flat_file([t7], "genbank").split("\n", 1)[1]
    out.write(
        "edge_cases/long_name_ds-DNA.gb",
        f"LOCUS       pVG-T7-EGFP_clone12_final_verified        {len(t7.sequence)} bp ds-DNA     "
        f"circular SYN {DATE}\n" + long_name,
        "Kopfzeile, wie sie andere Programme oft exportieren: Name länger als 16 Zeichen und "
        "Molekültyp ds-DNA. Name und Topologie müssen trotzdem stimmen.",
    )
    ape = Molecule(
        ara.name,
        ara.sequence,
        True,
        [
            replace(
                f,
                qualifiers=[
                    *f.qualifiers,
                    ("ApEinfo_fwdcolor", "#85dae9"),
                    ("ApEinfo_revcolor", "#75c6a9"),
                    ("ApEinfo_graphicformat", "arrow_data {{0 1 2 0 0 -1} {} 0} width 5 offset 0"),
                ],
            )
            for f in ara.features
        ],
        ara.description,
    )
    out.write(
        "edge_cases/ape_style.ape",
        flat_file([ape], "genbank"),
        "GenBank mit der Endung .ape und den Farb-Qualifiern, die ApE schreibt.",
    )
    out.write(
        "edge_cases/genbank_saved_as.txt",
        flat_file([t7], "genbank"),
        "GenBank-Inhalt mit Endung .txt: der Inhalt entscheidet, nicht die Endung "
        "(z. B. per Drag & Drop öffnen).",
    )
    out.write(
        "edge_cases/fasta_saved_as.gb",
        fasta([("actually_fasta", sv40.sequence)]),
        "FASTA-Inhalt mit Endung .gb: muss als FASTA erkannt werden.",
    )
    out.write(
        "edge_cases/snapgene_saved_as.gb",
        snapgene(ara),
        "SnapGene-Datei mit Endung .gb: muss am Inhalt als SnapGene erkannt werden.",
    )
    small = random_dna(random.Random(rng.random()), 300)
    unusual = (
        genbank_header("unusual_feats", 300, "Features in unusual notations.")
        + "     source          1..300\n"
        '                     /organism="synthetic construct"\n'
        '                     /mol_type="other DNA"\n'
        "     misc_feature    join(10..20,40..50,70..80)\n"
        '                     /label="three parts"\n'
        "     misc_feature    order(100..105,110..115)\n"
        '                     /label="order"\n'
        "     misc_feature    complement(join(120..130,140..150))\n"
        '                     /label="reverse, two parts"\n'
        "     misc_feature    join(complement(160..165),170..175)\n"
        '                     /label="mixed strands"\n'
        "     misc_feature    150^151\n"
        '                     /label="between two bases"\n'
        "     misc_feature    <1..30\n"
        '                     /label="open start"\n'
        "     misc_feature    280..>300\n"
        '                     /label="open end"\n'
        "     misc_feature    (190.195)..230\n"
        '                     /label="uncertain start"\n'
        "     gene            200..260\n"
        '                     /gene="abc"\n'
        "                     /pseudo\n"
        "     my_own_type     240..250\n"
        '                     /label="feature type outside INSDC"\n'
        "     misc_feature    50\n"
        '                     /label="single base"\n'
        "     misc_feature    60..90\n"
        "                     /label=unquoted_label\n"
        '                     /note="a ""quoted"" word, and a long note that has to be wrapped\n'
        "                     over several lines of the flat file, as GenBank does it, with\n"
        '                     umlauts: Größe, Maß"\n'
        '                     /note="a second note"\n'
        "     primer_bind     complement(281..300)\n"
        '                     /label="reverse primer"\n' + origin_lines(small)
    )
    out.write(
        "edge_cases/unusual_features.gb",
        unusual,
        "Handgeschrieben: join, order, complement(join), gemischte Stränge, Stelle zwischen "
        "zwei Basen (150^151), offene und unsichere Enden, /pseudo ohne Wert, eigener "
        "Feature-Typ, Anführungszeichen und Zeilenumbruch in /note, doppelte /note.",
    )
    out.write(
        "edge_cases/feature_beyond_end.gb",
        genbank_header("beyond_end", 300) + "     misc_feature    250..400\n"
        '                     /label="runs past the end"\n'
        "     misc_feature    10..20\n"
        '                     /label="fine"\n' + origin_lines(small),
        "Ein Feature reicht über das Sequenzende hinaus. Erwartet: Warnung, nicht stilles "
        "Abschneiden.",
    )
    out.write(
        "edge_cases/bad_location.gb",
        genbank_header("bad_location", 300) + "     misc_feature    12..ab\n"
        '                     /label="broken location"\n'
        "     misc_feature    10..20\n"
        '                     /label="fine"\n' + origin_lines(small),
        "Unlesbare Position (12..ab). Erwartet: Warnung, das zweite Feature bleibt erhalten.",
    )
    complete = flat_file([sv40], "genbank")
    out.write(
        "edge_cases/truncated.gb",
        complete[: complete.index("ORIGIN") + 2000],
        "Abgeschnittene Datei mitten in der Sequenz, ohne // am Ende. Erwartet: klare "
        "Fehlermeldung oder Warnung, kein Absturz.",
    )
    out.write("edge_cases/empty.gb", b"", "Leere Datei (0 Byte).")
    out.write(
        "edge_cases/whitespace_only.fasta",
        "\n\n   \n\t\n",
        "Nur Leerzeichen und Leerzeilen. Erwartet: Meldung, die Datei ist leer.",
    )
    out.write("edge_cases/header_only.fasta", ">empty record\n", "FASTA-Kopfzeile ohne Sequenz.")
    out.write(
        "edge_cases/protein.fasta",
        fasta([("EGFP protein", translate(egfp))]),
        "Eine Proteinsequenz. Klados arbeitet mit Nukleinsäuren; erwartet: verständliche Meldung.",
    )
    out.write(
        "edge_cases/alignment_gaps.fasta",
        ">aligned_1 with gaps\nACGTACGT--ACGTAC..GTACGT\n>aligned_2\nACGTACGTTTACGTACAAGTACGT\n",
        "Ausschnitt aus einem Alignment mit Lücken (- und .). Erwartet: Lücken werden mit "
        "Warnung entfernt.",
    )
    out.write(
        "edge_cases/stop_symbol.fasta",
        ">stop symbol\nACGTACGT*ACGT\n",
        "Ein Sternchen in der Sequenz. Erwartet: Fehlermeldung, aber kein Hinweis auf Protein.",
    )
    out.write(
        "edge_cases/pasted_with_numbers.fasta",
        ">pasted from a GenBank file\n        1 acgtacgtac ggttaacctt gatcgatcga ttggccaatt\n"
        "       41 gatcgatcga\n",
        "Sequenz samt Positionszahlen und Leerzeichen aus einer GenBank-Datei hineinkopiert. "
        "Erwartet: Zahlen werden mit Warnung entfernt.",
    )
    out.write(
        "edge_cases/iupac_lowercase.fasta",
        fasta([("all IUPAC codes", "acgtryswkmbdhvnACGTRYSWKMBDHVN")]),
        "Alle IUPAC-Codes, Groß- und Kleinschreibung gemischt.",
    )
    out.write(
        "edge_cases/t_and_u_mixed.fasta",
        fasta([("T and U mixed", "ACGTACGUACGUUUACGT")]),
        "T und U in einer Sequenz: weder DNA noch RNA. Erwartet: Fehlermeldung, die T und U "
        "nennt, nicht Protein.",
    )
    out.write(
        "edge_cases/duplicate_names.fasta",
        fasta([("same_name", random_dna(random.Random(i), 120)) for i in range(3)]),
        "Drei Datensätze mit demselben Namen.",
    )
    out.write(
        "edge_cases/old_mac_cr.fasta",
        fasta([("cr_only line endings", sv40.sequence[:500])]).replace("\n", "\r"),
        "Zeilenenden nur mit CR (altes Mac-Format).",
    )
    whole = snapgene(t7)
    out.write(
        "edge_cases/snapgene_truncated.dna",
        whole[: len(whole) // 2],
        "SnapGene-Datei, mitten im Feature-Paket abgeschnitten. Erwartet: Fehlermeldung.",
    )
    junk_rng = random.Random(rng.random())
    out.write(
        "edge_cases/snapgene_garbage.dna",
        whole[:19] + bytes(junk_rng.getrandbits(8) for _ in range(2000)),
        "Gültiger SnapGene-Kopf, danach Zufallsbytes. Erwartet: Fehlermeldung, kein Absturz.",
    )

    # ------------------------------------------------------------ search
    search = build_search_test(random.Random(rng.random()))
    out.write(
        "search/search_test.gb",
        flat_file([search], "genbank"),
        "300 bp, zirkulär. Die Motive sind als Features markiert; erwartete Treffer stehen "
        "in der Tabelle unten.",
    )
    out.write(
        "search/search_test_linear.fasta",
        fasta([("search_test linear copy", search.sequence)]),
        "Dieselbe Sequenz als FASTA, also linear: der Treffer über dem Ursprung fällt weg.",
    )

    # ------------------------------------------------------------ alignments
    protein = translate(egfp)
    y67 = protein.index("LTYGVQ") + 2  # the chromophore, not the earlier DATYGK
    t204 = 203
    assert y67 == 66 and protein.count("LTYGVQ") == 1
    assert egfp[y67 * 3 : y67 * 3 + 3] == "TAC" and protein[t204 - 1 : t204 + 3] == "STQS"
    variants = [
        Variant("EGFP", "Referenz."),
        Variant(
            "EGFP_Y67H",
            f"Y{y67 + 1}H (blau verschoben, TAC>CAC an Base {y67 * 3 + 1}).",
            substitutions={y67 * 3: "C"},
        ),
        Variant(
            "EGFP_T204Y",
            f"T{t204 + 1}Y (gelb verschoben, Codon ab Base {t204 * 3 + 1} wird TAC).",
            substitutions={t204 * 3 + i: base for i, base in enumerate("TAC")},
        ),
        Variant(
            "EGFP_del_4-6",
            "Codons 4 bis 6 fehlen (9 bp Deletion ab Base 10).",
            deletions=set(range(9, 18)),
        ),
        Variant(
            "EGFP_ins_GGSGGS",
            "GGSGGS-Linker (18 bp) vor Codon 231 eingefügt (vor Base 691).",
            insertions={690: "GGCGGTAGCGGCGGTTCT"},
        ),
        Variant(
            "EGFP_silent_x3",
            "Drei stille Mutationen (dritte Codonposition von Codon 20, 100, 150).",
            substitutions={
                i * 3 + 2: {"A": "G", "G": "A", "C": "T", "T": "C"}[egfp[i * 3 + 2]]
                for i in (19, 99, 149)
            },
        ),
    ]
    # Keep the silent ones silent; drop a site where the change alters the amino acid.
    silent = variants[-1]
    for position, base in list(silent.substitutions.items()):
        codon = egfp[position - 2 : position + 1]
        if Seq(codon[:2] + base).translate(table=11) != Seq(codon).translate(table=11):
            del silent.substitutions[position]
    assert silent.substitutions, "no silent change left"
    rows = aligned_rows(egfp, variants)
    unaligned = [(name, letters.replace("-", "")) for name, letters in rows]
    protein_rows = [(name, translate_aligned(letters)) for name, letters in rows]
    variant_table = " ".join(f"`{v.name}`: {v.note}" for v in variants)
    out.write(
        "alignments/egfp_variants.fasta",
        fasta(unaligned),
        "Sechs EGFP-Varianten ohne Lücken, für das multiple Alignment (MAFFT). " + variant_table,
    )
    out.write(
        "alignments/egfp_variants_true_alignment.fasta",
        fasta(rows, width=60),
        "Das richtige Alignment derselben Varianten (aus ihrer Herstellung bekannt). Ein "
        "MAFFT-Ergebnis sollte dem entsprechen; die Lücken der Deletion und des Linkers "
        "liegen auf Codongrenzen.",
    )
    out.write(
        "alignments/egfp_variants.aln",
        clustal(rows),
        "Dasselbe Alignment als Clustal mit Konservierungszeile.",
    )
    out.write(
        "alignments/egfp_variants_protein.fasta",
        fasta([(name, letters.replace("-", "")) for name, letters in protein_rows]),
        "Die Varianten als Protein, für das paarweise Protein-Alignment und MAFFT mit Aminosäuren.",
    )
    out.write(
        "alignments/egfp_variants_protein.aln",
        clustal(protein_rows),
        "Das richtige Protein-Alignment als Clustal.",
    )
    out.write(
        "alignments/pair_EGFP_vs_linker.fasta",
        fasta([unaligned[0], unaligned[4]]),
        "Zwei Sequenzen für das paarweise DNA-Alignment: erwartet eine Lücke von 18 bp "
        "vor Base 691 der Referenz, sonst 100 % Identität.",
    )
    out.write(
        "alignments/egfp_variants.am4",
        clone_manager_alignment(rows, "egfp_variants.fasta"),
        "Dasselbe Alignment als Clone-Manager-Alignment. Erwartet: Warnung, dass "
        "Anzeige-Einstellungen nicht übernommen werden.",
    )
    out.write(
        "alignments/ragged_rows.fasta",
        ">row_a\nACGTACGTAC\n>row_b\nACGTAC\n",
        "Alignment mit ungleich langen Zeilen. Erwartet: Fehlermeldung beim Öffnen als Alignment.",
    )

    # ------------------------------------------------------------ clone manager
    across = next(
        f for f in t7.features if len(f.segments) == 1 and f.segments[0][1] - f.segments[0][0] > 300
    )
    middle = (across.segments[0][0] + across.segments[0][1]) // 2
    rotated = rotate(t7, middle)
    rotated = replace(rotated, name="pVG-T7-EGFP_rotated")
    out.write(
        "clone_manager/pVG-T7-EGFP.cm5",
        clone_manager(t7),
        "pVG-T7-EGFP als Clone-Manager-Datei. Erwartet: dieselbe Sequenz wie die .gb, "
        "Features als misc_feature (Warnung), Warnung zu den Anzeige-Enzymen; Topologie wird "
        "geraten (die Datei sagt sie nicht).",
    )
    out.write(
        "clone_manager/pVG-T7-EGFP_rotated.cm5",
        clone_manager(rotated),
        f"Ursprung mitten in {across.label} verschoben: dieses Feature läuft über den "
        "Ursprung und muss als ein Feature aus zwei Segmenten ankommen. Features, die nach "
        "dem Drehen aus mehr Stücken bestehen, kann das Format nicht tragen und fehlen.",
    )
    out.write(
        "clone_manager/wrong_length.cm5",
        clone_manager(sv40, stated_length=len(sv40.sequence) + 7),
        "pVG-SV40-luc mit falsch angegebener Länge. Erwartet: Warnung, die beide Längen nennt.",
    )
    good = clone_manager(sv40)
    out.write(
        "clone_manager/truncated.cm5",
        good[: len(good) // 3],
        "Abgeschnittene Clone-Manager-Datei. Erwartet: Fehlermeldung, kein Absturz.",
    )
    out.write(
        "clone_manager/alignment_opened_as_sequence.am4",
        clone_manager_alignment(rows[:2], "egfp_variants.fasta"),
        "Ein Alignment; über Datei → Öffnen geöffnet. Erwartet: Hinweis, es als Alignment "
        "zu öffnen.",
    )

    # ------------------------------------------------------------ structure
    # Yeast tRNA-Phe as encoded (no modified bases), from the open crystal structure PDB 1EHZ.
    trna = "GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCACCA"
    out.write(
        "structure/tRNA-Phe_yeast.fasta",
        fasta([("tRNA-Phe_yeast", trna)]),
        "tRNA-Phe aus Hefe (76 nt, Sequenz aus PDB 1EHZ, ohne modifizierte Basen). FASTA mit "
        "U, wird als RNA erkannt. Erwartet: Kleeblatt aus Akzeptor-, D-, Anticodon- und T-Arm.",
    )
    hairpins = "GGGAGACGCGCUUCGGCGCGUCAAAAGGCUCGAAAGAGCCAAAAGCAUCCGAAAGGAUGCUUU"
    record = SeqRecord(
        Seq(hairpins),
        id="hairpins",
        name="hairpins",
        description="three synthetic RNA hairpins",
        annotations={"molecule_type": "RNA", "topology": "linear", "date": DATE},
        features=[
            SeqFeature(
                SimpleLocation(start, end, 1), "misc_structure", qualifiers={"label": [label]}
            )
            for start, end, label in (
                (4, 22, "hairpin 1"),
                (26, 40, "hairpin 2"),
                (41, 63, "hairpin 3"),
            )
        ],
    )
    handle = io.StringIO()
    SeqIO.write(record, handle, "genbank")
    out.write(
        "structure/hairpins.gb",
        handle.getvalue(),
        "Erfundene RNA (63 nt, GenBank mit Molekültyp RNA) aus drei Haarnadeln mit UUCG- bzw. "
        "GAAA-Schleife; jede ist als misc_structure markiert. Erwartet: drei getrennte Haarnadeln, "
        "auch einzeln über die Auswahl eines Features.",
    )

    readme = render_readme(out, plasmids, search, library)
    out.write("README.md", readme, "Diese Datei.")
    print(f"Wrote {len(out.entries)} files to {out.root}")
    return 0


SECTIONS = {
    "plasmids": (
        "Plasmide",
        "Zusammengesetzt aus Einträgen der Standard-Bibliothek (aus öffentlichen GenBank-Einträgen "
        "ausgeschnitten), einigen bekannten kurzen Elementen und zufälligen Zwischenstücken. Die "
        "Plasmide sind erfunden; sie funktionieren nicht unbedingt im Labor.",
    ),
    "primers": ("Primer", ""),
    "fragments": ("Fragmente und Sammeldateien", ""),
    "sequencing": (
        "Sequenzierungen",
        "Simuliert aus pVG-T7-EGFP. Zu jedem Sanger-Read gibt es ein Chromatogramm (.ab1) und die "
        "Basen als .seq (FASTA-Text, den Klados öffnen kann). Die Namen folgen dem Muster der "
        "Dienstleister (Probe_Primer, Plattenposition), damit die Read-Erkennung greift.",
    ),
    "large": ("Große Dateien", ""),
    "edge_cases": (
        "Grenzfälle",
        "Dateien, wie sie in der Praxis vorkommen. Bei jedem steht, was zu erwarten ist; wo es "
        "nicht passt, ist es ein Fund.",
    ),
    "search": ("Suche", ""),
    "alignments": (
        "Alignments",
        "EGFP-Varianten mit bekannten Änderungen; das richtige Alignment ist aus ihrer "
        "Herstellung bekannt, nicht aus einem Alignment-Programm.",
    ),
    "structure": (
        "Sekundärstruktur",
        "RNA zum Ausprobieren der Faltung. Die Strukturen sind aus der Literatur bzw. aus dem "
        "Entwurf bekannt, nicht aus Klados.",
    ),
    "clone_manager": (
        "Clone Manager",
        "Geschrieben nach dem Aufbau, den `core/io/_clonemanager.py` beschreibt. Sie prüfen "
        "also nur Klados' eigene Annahmen über das Format; echte Dateien aus dem Labor "
        "ersetzen sie nicht.",
    ),
}


def render_readme(out: Output, plasmids, search: Molecule, library) -> str:
    lines = [
        "# Beispieldateien",
        "",
        "Erzeugt von `tools/make_sample_files.py`; jeder Lauf schreibt dieselben Dateien. Alles "
        "ist synthetisch: keine Labordaten, nichts aus kommerzieller Software. Es sind Dateien zum "
        "Ausprobieren, keine Referenzdateien mit unabhängig bekannten Erwartungswerten (die liegen "
        "in `tests/reference/`). GenBank und EMBL schreibt Biopython, nicht Klados selbst.",
        "",
        "Neu erzeugen: `python tools/make_sample_files.py` (schreibt nach `data/samples/`, "
        "`--out` für einen anderen Ordner). `data/` ist von git ausgenommen.",
        "",
    ]
    for folder, (title, intro) in SECTIONS.items():
        lines += [f"## {title}", ""]
        if intro:
            lines += [intro, ""]
        lines += ["| Datei | Inhalt |", "| --- | --- |"]
        for relative, note in out.entries:
            if relative.startswith(folder + "/"):
                lines.append(f"| `{relative.split('/', 1)[1]}` | {note} |")
        lines.append("")
        if folder == "plasmids":
            for molecule in plasmids:
                lines += [
                    f"### {molecule.name}",
                    "",
                    f"{len(molecule.sequence)} bp, zirkulär. Features:",
                    "",
                ]
                for feature in sorted(molecule.features, key=lambda f: f.start):
                    lines.append(f"- {feature.label} ({feature.type}): {insdc(feature, molecule)}")
                lines += ["", "Erkennungsstellen (beide Stränge, 1-basierte Startposition):", ""]
                for name, site, positions in site_counts(molecule):
                    where = ", ".join(map(str, positions)) if len(positions) <= 4 else "…"
                    lines.append(
                        f"- {name} `{site}`: {len(positions)}"
                        + (f" ({where})" if positions else "")
                    )
                lines.append("")
        if folder == "search":
            lines += [
                "Erwartete Treffer in `search_test.gb` (zirkulär; Position 1-basiert, Start auf "
                "dem oberen Strang; + vorwärts, - Gegenstrang). Palindrome zählen einmal, "
                "vorwärts. Ermittelt durch Durchprobieren jeder Position, unabhängig von Klados' "
                "Suche.",
                "",
                "| Muster | Mismatches | Treffer | Wozu |",
                "| --- | --- | --- | --- |",
            ]
            for pattern, mismatches, purpose in SEARCH_PATTERNS:
                hits = brute_force_hits(search.sequence, pattern, True, mismatches)
                text = ", ".join(f"{start} ({strand})" for start, strand, _ in hits)
                lines.append(f"| `{pattern}` | {mismatches} | {text or 'keine'} | {purpose} |")
            lines += [
                "",
                "In der linearen FASTA-Kopie fehlt der BsaI-Treffer bei 298, weil er über den "
                "Ursprung läuft.",
                "",
            ]
    return "\n".join(lines)


def insdc(feature: Feat, molecule: Molecule) -> str:
    parts = [f"{start + 1}..{end}" for start, end in feature.segments]
    if feature.strand == -1:
        parts.reverse()
    text = parts[0] if len(parts) == 1 else "join(" + ",".join(parts) + ")"
    return f"complement({text})" if feature.strand == -1 else text


if __name__ == "__main__":
    sys.exit(main())
