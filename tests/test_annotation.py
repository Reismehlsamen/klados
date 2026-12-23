"""Feature libraries and annotating from them (core/annotation).

Expected values come from construction: the tests place known copies of an entry at
known positions, with a known number of changed bases, and check that exactly those
are found. The library file format, the folder and the standard library are checked
separately. Cross-checks of the standard library against independently annotated
GenBank records run in tools/build_standard_library.py.
"""

from __future__ import annotations

import dataclasses
import json
import random

import pytest

from core.analysis import translate
from core.analysis.translation import translate_feature
from core.annotation import (
    MIN_ENTRY_LENGTH,
    FeatureLibrary,
    LibraryEntry,
    LibraryError,
    LibraryFolder,
    annotate,
    detect_features,
    entries_from_records,
    read_library,
    standard_library,
    write_library,
)
from core.annotation.detect import WORD
from core.annotation.protein import standard_proteins
from core.io import read_file
from core.model import (
    Feature,
    Location,
    Qualifier,
    Segment,
    SequenceRecord,
    Strand,
    Topology,
    reverse_complement,
)
from core.model.history import OPERATION_ANNOTATE


def _random(length: int, seed: int) -> str:
    generator = random.Random(seed)
    return "".join(generator.choice("ACGT") for _ in range(length))


def _mutate(sequence: str, positions: list[int]) -> str:
    """Change the base at each position to the next one in ACGT order."""
    bases = list(sequence)
    for position in positions:
        bases[position] = "ACGT"[("ACGT".index(bases[position]) + 1) % 4]
    return "".join(bases)


GENE = _random(600, seed=1)
SPACER = _random(2000, seed=2)


def _library(*entries: LibraryEntry, name: str = "Test") -> FeatureLibrary:
    return FeatureLibrary(name, entries)


def _detect(sequence: str, *entries: LibraryEntry, circular: bool = True, **kwargs):
    record = SequenceRecord("target", sequence, Topology.CIRCULAR if circular else Topology.LINEAR)
    return detect_features(record, [_library(*entries)], **kwargs)


# ---------------------------------------------------------------------- entries


def test_entry_normalises_its_bases():
    entry = LibraryEntry(" tag ", "CDS", "acgu acgu\nacgu")
    assert entry.name == "tag"
    assert entry.sequence == "ACGTACGTACGT"


@pytest.mark.parametrize(
    ("name", "feature_type", "sequence"),
    [
        ("", "CDS", "ACGTACGTAC"),
        ("x", "", "ACGTACGTAC"),
        ("x", "two words", "ACGTACGTAC"),
        ("x", "CDS", "ACGTACGTAX"),
        ("x", "CDS", "A" * (MIN_ENTRY_LENGTH - 1)),
    ],
)
def test_invalid_entries_are_refused(name, feature_type, sequence):
    with pytest.raises(LibraryError):
        LibraryEntry(name, feature_type, sequence)


def test_entries_from_features_read_along_the_feature(reference_dir):
    """Expected sequences: tests/reference/README.md, derived by hand."""
    records = read_file(reference_dir / "synthetic_circular.gb").records
    entries, messages = entries_from_records(records, "synthetic_circular.gb")
    by_name = {entry.name: entry for entry in entries}

    assert by_name["forward block"].sequence == "TTACGCCAAGCTTGCATGCCTGCAGGTCGA"
    assert by_name["revA"].sequence == "GCCAGTGAATTCGAGCTCGGTACCCGGGGA"
    assert by_name["spans origin"].sequence == "CCCTGGCGTTATGACCATGA"
    assert by_name["spans origin, reverse"].sequence == "GGTCATAACGCC"
    assert by_name["revA"].type == "gene"
    assert by_name["forward block"].source == "synthetic_circular.gb: SYNTH_CIRC 11..40"
    # The label became the name; what describes this copy only is not taken over.
    lacz = by_name["lacZ-alpha"]
    assert [q.key for q in lacz.qualifiers] == ["gene", "product"]
    assert "label" not in {q.key for e in entries for q in e.qualifiers}
    # Too short (cut site, single base, 6 bases) and partial features are reported.
    assert {"cut site", "single base", "ordered parts"}.isdisjoint(by_name)
    assert sum("Skipped" in message for message in messages) == 3
    assert sum("partial" in message for message in messages) == 2


def test_sequences_without_features_become_one_entry_each(reference_dir):
    records = read_file(reference_dir / "two_fragments.fasta").records
    entries, messages = entries_from_records(records)
    assert [(e.name, e.type, len(e)) for e in entries] == [
        ("frag_A", "misc_feature", 80),
        ("frag_B", "misc_feature", 18),
    ]
    assert entries[1].sequence == "ACGTNNNNRYSWKMACGT"
    assert messages == []


def test_adding_skips_duplicates():
    a = LibraryEntry("a", "CDS", GENE)
    library, duplicates = _library(a).with_entries([a, LibraryEntry("A", "CDS", GENE)])
    assert duplicates == 2
    library, duplicates = library.with_entries([LibraryEntry("a", "gene", GENE)])
    assert (len(library), duplicates) == (2, 0)
    assert len(library.without([0])) == 1
    renamed = library.with_entry(1, dataclasses.replace(library.entries[1], name="b"))
    assert [e.name for e in renamed.entries] == ["a", "b"]


# ---------------------------------------------------------------------- files


def test_library_files_round_trip(tmp_path):
    library = FeatureLibrary(
        "Mäuse-Marker",
        (
            LibraryEntry(
                "AmpR",
                "CDS",
                GENE,
                (Qualifier("note", "first"), Qualifier("note", "zweite"), Qualifier("pseudo")),
                "GenBank X",
            ),
        ),
        "für das Labor",
    )
    path = tmp_path / "lib.json"
    write_library(library, path)
    assert read_library(path) == library
    assert "Mäuse" in path.read_text(encoding="utf-8")
    assert list(tmp_path.iterdir()) == [path]


@pytest.mark.parametrize(
    "content",
    [
        "not json",
        "[]",
        json.dumps({"format": "something else"}),
        json.dumps({"format": "klados-feature-library", "version": 99}),
        json.dumps(
            {"format": "klados-feature-library", "version": 1, "name": "x", "entries": [{}]}
        ),
        json.dumps(
            {
                "format": "klados-feature-library",
                "version": 1,
                "name": "x",
                "entries": [{"name": "a", "type": "CDS", "sequence": "ACG"}],
            }
        ),
    ],
)
def test_unreadable_library_files_are_reported(tmp_path, content):
    path = tmp_path / "broken.json"
    path.write_text(content, encoding="utf-8")
    with pytest.raises(LibraryError, match=r"broken\.json"):
        read_library(path)


def test_folder_creates_lists_and_imports(tmp_path):
    folder = LibraryFolder(tmp_path / "libraries")
    assert folder.load() == ([], [])

    second = folder.create(_library(name="Zebra"))
    first = folder.create(_library(name="alpha"))
    with pytest.raises(LibraryError, match="already"):
        folder.create(_library(name="ALPHA"))
    (folder.directory / "broken.json").write_text("{", encoding="utf-8")

    stored, problems = folder.load()
    assert [item.library.name for item in stored] == ["alpha", "Zebra"]
    assert [item.path for item in stored] == [first, second]
    assert len(problems) == 1 and "broken.json" in problems[0]

    outside = tmp_path / "from a colleague.json"
    write_library(_library(LibraryEntry("x", "CDS", GENE), name="Shared"), outside)
    imported = folder.import_file(outside)
    assert imported.path.parent == folder.directory
    assert read_library(imported.path).entries[0].name == "x"


@pytest.mark.parametrize(
    ("name", "file_name"),
    [
        ('a/b\\c:d*e?"f<g>h|i', "a_b_c_d_e__f_g_h_i.json"),
        ("CON", "_CON.json"),
        ("nul.txt", "_nul.txt.json"),
        ("...", "library.json"),
    ],
)
def test_file_names_are_safe_on_windows(tmp_path, name, file_name):
    path = LibraryFolder(tmp_path).create(_library(name=name))
    assert path.name == file_name


def test_file_names_do_not_overwrite(tmp_path):
    folder = LibraryFolder(tmp_path)
    first = folder.create(_library(name="a?"))
    second = folder.create(_library(name="a*"))
    assert (first.name, second.name) == ("a_.json", "a_ (2).json")


# ---------------------------------------------------------------------- detection


def test_exact_copies_on_both_strands_and_across_the_origin():
    entry = LibraryEntry("gene", "CDS", GENE)
    sequence = SPACER[:300] + GENE + SPACER[300:800] + reverse_complement(GENE) + SPACER[800:]
    found = _detect(sequence, entry)
    assert [d.location for d in found] == [
        Location.simple(300, 900),
        Location.simple(1400, 2000, Strand.REVERSE),
    ]
    assert all(d.is_exact for d in found)

    # 250 bases at the end, 350 at the start.
    wrapped = GENE[250:] + SPACER[:1000] + GENE[:250]
    total = len(wrapped)
    (hit,) = _detect(wrapped, entry)
    assert hit.location == Location((Segment(total - 250, total), Segment(0, 350)))
    assert hit.is_exact
    # On the reverse strand, the 5' end of the feature is the part at the start.
    (hit,) = _detect(reverse_complement(wrapped), entry)
    assert hit.location == Location(
        (Segment(0, 250, Strand.REVERSE), Segment(total - 350, total, Strand.REVERSE))
    )


def test_linear_sequences_are_not_searched_across_the_end():
    entry = LibraryEntry("gene", "CDS", GENE)
    wrapped = GENE[250:] + SPACER[:1000] + GENE[:250]
    assert _detect(wrapped, entry, circular=False) == []


def test_identity_counts_substitutions_and_gaps():
    entry = LibraryEntry("gene", "CDS", GENE)
    substituted = _mutate(GENE, [50, 150, 250, 350, 450, 550])
    (hit,) = _detect(SPACER[:500] + substituted + SPACER[500:], entry)
    assert hit.location == Location.simple(500, 1100)
    assert hit.identity == pytest.approx(594 / 600)
    assert hit.coverage == 1.0
    assert not hit.is_exact

    # Two bases deleted in the middle: 598 matching columns out of 600.
    deleted = GENE[:300] + GENE[302:]
    (hit,) = _detect(SPACER[:500] + deleted + SPACER[500:], entry)
    assert hit.location == Location.simple(500, 1098)
    assert hit.identity == pytest.approx(598 / 600)


def test_minimum_identity_is_a_threshold():
    entry = LibraryEntry("gene", "CDS", GENE)
    # 30 substitutions in 600 bases: exactly 95 %.
    mutated = _mutate(GENE, list(range(10, 600, 20)))
    sequence = SPACER[:500] + mutated + SPACER[500:]
    (hit,) = _detect(sequence, entry, min_identity=0.95)
    assert hit.identity == pytest.approx(0.95)
    assert _detect(sequence, entry, min_identity=0.96) == []
    with pytest.raises(ValueError):
        _detect(sequence, entry, min_identity=0.5)


def test_truncated_copies_need_a_lower_minimum_coverage():
    entry = LibraryEntry("gene", "CDS", GENE)
    # Three changed bases right after the copy: otherwise a spacer base that happens to
    # continue the entry would lengthen the hit.
    sequence = SPACER[:500] + GENE[:450] + _mutate(GENE[450:453], [0, 1, 2]) + SPACER[500:]
    assert _detect(sequence, entry) == []
    (hit,) = _detect(sequence, entry, min_coverage=0.7)
    assert hit.location == Location.simple(500, 950)
    assert (hit.identity, hit.coverage) == (1.0, 0.75)
    assert "over 450 of 600 bases" in hit.to_feature().qualifier_values("note")[-1]


def test_short_entries_allow_substitutions_but_no_gaps():
    short = "GATTACAGG"  # shorter than one seed word
    assert len(short) < WORD
    entry = LibraryEntry("site", "misc_feature", short)
    sequence = SPACER[:100] + short + SPACER[100:200] + reverse_complement(short) + SPACER[200:]
    found = _detect(sequence, entry, min_identity=0.85)
    assert [d.location for d in found] == [
        Location.simple(100, 109),
        Location.simple(209, 218, Strand.REVERSE),
    ]
    # 1 of 9 bases changed: 88.9 %, found at 85 % but not at 95 %.
    changed = SPACER[:100] + _mutate(short, [4]) + SPACER[100:200]
    assert _detect(changed, entry, min_identity=0.95) == []
    (hit,) = _detect(changed, entry, min_identity=0.85)
    assert hit.identity == pytest.approx(8 / 9)


def test_entries_that_read_the_same_on_both_strands_are_found_once():
    palindrome = "GAATTCCGGATCCGGAATTC"
    assert reverse_complement(palindrome) == palindrome
    found = _detect(
        SPACER[:100] + palindrome + SPACER[100:], LibraryEntry("p", "misc_feature", palindrome)
    )
    assert [d.location for d in found] == [Location.simple(100, 120)]


def test_iupac_codes_in_entries_and_unknown_bases_in_the_sequence():
    # R in the entry allows A or G; N in the sequence is never taken for a base.
    entry = LibraryEntry("gene", "CDS", GENE[:299] + "R" + GENE[300:])
    with_a = GENE[:299] + "A" + GENE[300:]
    with_g = GENE[:299] + "G" + GENE[300:]
    for variant in (with_a, with_g):
        (hit,) = _detect(SPACER[:500] + variant + SPACER[500:], entry)
        assert hit.identity == 1.0
    with_n = GENE[:299] + "N" + GENE[300:]
    (hit,) = _detect(SPACER[:500] + with_n + SPACER[500:], LibraryEntry("g", "CDS", GENE))
    assert hit.identity == pytest.approx(599 / 600)


def test_several_copies_are_all_found():
    entry = LibraryEntry("gene", "CDS", GENE)
    sequence = GENE + SPACER[:300] + GENE + SPACER[300:600] + _mutate(GENE, [10, 20]) + SPACER[600:]
    found = _detect(sequence, entry)
    assert [d.location.start for d in found] == [0, 900, 1800]
    assert [d.is_exact for d in found] == [True, True, False]


def test_of_nested_hits_of_one_type_the_better_is_kept():
    whole = LibraryEntry("whole", "misc_recomb", GENE[:48])
    minimal = LibraryEntry("minimal", "misc_recomb", GENE[:34])
    promoter = LibraryEntry("promoter", "promoter", GENE[:30])
    sequence = SPACER[:200] + GENE[:48] + SPACER[200:400] + GENE[:34] + SPACER[400:]
    found = _detect(sequence, whole, minimal, promoter)
    assert [(d.entry.name, d.location.start) for d in found] == [
        ("whole", 200),
        ("promoter", 200),
        ("minimal", 448),
        ("promoter", 448),
    ]


def test_existing_features_are_recognised():
    entry = LibraryEntry("gene", "CDS", GENE)
    sequence = SPACER[:500] + GENE + SPACER[500:]
    existing = Feature("CDS", Location.simple(502, 1100), (Qualifier("label", "mine"),))
    other_type = Feature("gene", Location.simple(500, 1020))
    record = SequenceRecord("t", sequence, Topology.CIRCULAR, features=(existing, other_type))
    (hit,) = detect_features(record, [_library(entry)])
    assert hit.already_annotated

    record = dataclasses.replace(record, features=(other_type,))
    (hit,) = detect_features(record, [_library(entry)])
    assert not hit.already_annotated

    # A shorter version of the same element, or another type carrying the entry's name.
    shorter = Feature("CDS", Location.simple(560, 1060))
    named = Feature("gene", Location.simple(500, 1100), (Qualifier("label", "GENE"),))
    for feature in (shorter, named):
        record = dataclasses.replace(record, features=(feature,))
        (hit,) = detect_features(record, [_library(entry)])
        assert hit.already_annotated

    # A word of the name in common, or (almost) the same place whatever type and name.
    kan = dataclasses.replace(entry, name="KanR (Tn903)")
    for feature in (
        Feature("misc_feature", Location.simple(500, 1020), (Qualifier("label", "NeoR/KanR"),)),
        Feature("misc_feature", Location.simple(500, 1100), (Qualifier("label", "resistance"),)),
    ):
        record = dataclasses.replace(record, features=(feature,))
        (hit,) = detect_features(record, [_library(kan)])
        assert hit.already_annotated
    record = dataclasses.replace(
        record,
        features=(
            Feature("misc_feature", Location.simple(500, 1020), (Qualifier("label", "NeoR"),)),
        ),
    )
    (hit,) = detect_features(record, [_library(kan)])
    assert not hit.already_annotated

    # Too little shared: 400 of 600 bases.
    record = dataclasses.replace(record, features=(Feature("CDS", Location.simple(500, 900)),))
    (hit,) = detect_features(record, [_library(entry)])
    assert not hit.already_annotated


def test_annotate_adds_features_and_history():
    entry = LibraryEntry(
        "AmpR", "CDS", GENE, (Qualifier("gene", "bla"), Qualifier("label", "ignored")), "src"
    )
    sequence = SPACER[:500] + GENE + SPACER[500:1000] + _mutate(GENE, [5]) + SPACER[1000:]
    record = SequenceRecord("t", sequence, Topology.CIRCULAR)
    found = detect_features(record, [_library(entry, name="Lab")])
    annotated = annotate(record, found)

    assert annotated.features[0] == Feature(
        "CDS", Location.simple(500, 1100), (Qualifier("label", "AmpR"), Qualifier("gene", "bla"))
    )
    second = annotated.features[1]
    assert second.label == "AmpR"
    assert second.qualifier_values("note") == (
        "99.8% identical to library entry AmpR (Lab) over 600 of 600 bases",
    )
    assert annotated.extract(second.location) == _mutate(GENE, [5])
    assert annotated.history[-1].operation == OPERATION_ANNOTATE
    assert annotated.history[-1].inputs == ("Lab",)
    assert annotate(record, []) is record


def test_cancelling_stops_between_entries():
    entries = [LibraryEntry(f"e{i}", "CDS", _random(100, seed=10 + i)) for i in range(5)]
    sequence = "".join(entry.sequence for entry in entries)
    calls = []

    def cancelled() -> bool:
        calls.append(None)
        return len(calls) > 2

    found = _detect(sequence, *entries, cancelled=cancelled)
    assert [d.entry.name for d in found] == ["e0", "e1"]


# ---------------------------------------------------------------------- standard library


def test_standard_library_is_traceable_and_consistent():
    library = standard_library()
    assert library.name == "Standard"
    assert len(library) >= 40
    names = [entry.name for entry in library.entries]
    assert len(set(names)) == len(names)
    for entry in library.entries:
        assert entry.source.startswith("GenBank "), entry.name
        if entry.type == "CDS":
            protein = translate(entry.sequence, 11)
            assert len(entry.sequence) % 3 == 0, entry.name
            # One reading frame, with no stop codon inside it. The record of mScarlet
            # ends before the stop codon, so an entry may end without one.
            assert protein.count("*") == (1 if protein.endswith("*") else 0), entry.name


def _translated(sequence, entry):
    """The protein of a CDS that was annotated with ``entry``."""
    feature = Feature(entry.type, Location.simple(0, len(sequence)), entry.qualifiers)
    return translate_feature(SequenceRecord("x", sequence), feature).protein


def test_standard_library_coding_sequences_start_with_methionine():
    """rop and lacI begin with GTG, which is M only with the bacterial code."""
    for entry in standard_library().entries:
        if entry.type == "CDS":
            assert _translated(entry.sequence, entry).startswith("M"), entry.name


def test_standard_proteins_read_lacI_from_its_gtg_start():
    sequence = next(e for e in standard_library().entries if e.name == "lacI").sequence
    assert sequence.startswith("GTG")
    protein = next(e for e in standard_proteins().entries if e.name == "lacI")
    assert _translated(sequence, protein).startswith("MKPVTLYD")


def test_standard_library_finds_each_of_its_entries():
    """A construct of all entries, each between random spacers, at known places."""
    library = standard_library()
    parts = []
    places = {}
    position = 0
    for number, entry in enumerate(library.entries):
        spacer = _random(60, seed=100 + number)
        parts.append(spacer)
        position += len(spacer)
        places[entry.name] = position
        parts.append(entry.sequence)
        position += len(entry)
    record = SequenceRecord("all", "".join(parts), Topology.CIRCULAR)
    found = detect_features(record, [library])
    at_place = {
        d.entry.name
        for d in found
        if d.is_exact and d.location.on_top_strand().segments[0].start == places[d.entry.name]
    }
    # Some entries lie inside others of the same type (a primer site inside a gene is
    # a different type, so it is kept): every entry must be found at its own place.
    assert at_place == set(places)


# What the standard library has to find in the reference plasmids. pUC19 lies the other
# way round in L09137.2 than in M77789.2, and it is a submission of its own: the parts
# have to be found in both, whatever their numbering. The entries of the lac operon come
# from another record (J01636.1), those of the origin and of bla from pUC19 and pGL3.
_IN_REFERENCE_PLASMIDS = {
    "pUC19_M77789.2.gb": [
        ("CAP binding site", "94..131"),
        ("lac promoter", "132..177"),
        ("lac operator", "178..198"),
        ("lacZ-alpha", "286..435"),
        ("AmpR", "885..1745"),
        ("ori", "1952..2506"),
    ],
    "pUC19_L09137.2.gb": [
        ("lacZ-alpha", "complement(250..399)"),
        ("lac operator", "complement(487..507)"),
        ("lac promoter", "complement(508..553)"),
        ("CAP binding site", "complement(554..591)"),
        ("ori", "complement(865..1419)"),
        ("AmpR", "complement(1626..2486)"),
    ],
    "pBR322_J01749.1.gb": [
        ("TcR", "86..1276"),
        ("RVprimer4", "complement(702..721)"),
        ("rop", "1915..2106"),
        ("ori", "complement(2532..3086)"),
        ("AmpR", "complement(3293..4153)"),
    ],
}


@pytest.mark.parametrize(("file_name", "expected"), _IN_REFERENCE_PLASMIDS.items())
def test_standard_library_annotates_the_reference_plasmids(reference_dir, file_name, expected):
    record = read_file(reference_dir / file_name).records[0]
    found = detect_features(record, [standard_library()])
    assert [(d.entry.name, d.location.to_insdc()) for d in found] == expected
    assert all(d.identity >= 0.99 and d.coverage == 1.0 for d in found)
