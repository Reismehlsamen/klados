"""Multiple alignment with MAFFT: finding the program, the call, reading its output back
without losing a letter, consensus and identity.

Consensus and identity are worked out by hand below. Runs of the real MAFFT are skipped
where it is not installed; they check against public entries (pUC19 and pUC19c, the same
plasmid from both strands) and against sequences with differences put in at known places.
"""

from __future__ import annotations

import random
import re
import shutil
import sys
from pathlib import Path

import pytest

from core.align import (
    AlignSource,
    MafftMethod,
    MafftProgram,
    MultipleAlignmentError,
    SequenceKind,
    find_mafft,
    run_mafft,
    source_from_record,
)
from core.align.multiple import (
    INPUT_NAME,
    MultipleAlignment,
    input_text,
    mafft_arguments,
    parse_output,
    prepare_sources,
)
from core.io import read_file
from core.model import reverse_complement
from tests.conftest import REFERENCE_DIR

DNA = SequenceKind.DNA
PROTEIN = SequenceKind.PROTEIN
needs_mafft = pytest.mark.skipif(shutil.which("mafft") is None, reason="MAFFT is not installed")


def _dna(*sequences: str) -> list[AlignSource]:
    return [AlignSource(f"seq {i}", s, DNA) for i, s in enumerate(sequences)]


def _alignment(rows: list[str], kind: SequenceKind = DNA) -> MultipleAlignment:
    sources = [AlignSource(f"r{i}", r.replace("-", ""), kind) for i, r in enumerate(rows)]
    return MultipleAlignment(tuple(sources), tuple(rows), kind)


# ---------------------------------------------------------------------- reading the output


def test_the_output_gets_the_letters_of_the_input_back() -> None:
    sources = _dna("ACGTRYNACGU", "ACGTACGU")
    # MAFFT writes lower case and lists the sequences in its own order.
    output = ">s1\nacgt---acgu\n>s0 extra words\nacgtrynacgu\n"
    alignment = parse_output(output, sources, DNA)
    assert alignment.rows == ("ACGTRYNACGU", "ACGT---ACGU")
    assert alignment.residue_indices(1) == (0, 1, 2, 3, -1, -1, -1, 4, 5, 6, 7)


@pytest.mark.parametrize(
    "output",
    [
        ">s0\nACGT\n",  # a sequence missing
        ">s0\nACGT\n>s1\nAC-\n",  # rows of different length
        ">s0\nACGT\n>s1\nA-CG\n",  # a residue missing
        ">s0\nACGT\n>s2\nACGT\n",  # a name it was not given
        "",
    ],
)
def test_anything_but_an_alignment_of_the_input_is_refused(output: str) -> None:
    with pytest.raises(MultipleAlignmentError):
        parse_output(output, _dna("ACGT", "ACGT"), DNA)


def test_the_input_names_sequences_by_number_only() -> None:
    text = input_text(_dna("ACGT", "GGCC"))
    assert text == ">s0\nACGT\n>s1\nGGCC\n"
    assert mafft_arguments(DNA) == ["--auto", "--quiet", "--thread", "-1", "--nuc", INPUT_NAME]
    assert "--anysymbol" in mafft_arguments(PROTEIN)
    # The options of the methods as MAFFT's manual names them.
    assert mafft_arguments(DNA, MafftMethod.LOCAL)[:3] == ["--localpair", "--maxiterate", "1000"]
    assert mafft_arguments(DNA, MafftMethod.GLOBAL)[:3] == ["--globalpair", "--maxiterate", "1000"]
    assert mafft_arguments(DNA, MafftMethod.LARGE_GAPS)[:5] == [
        "--ep",
        "0",
        "--genafpair",
        "--maxiterate",
        "1000",
    ]
    assert "--adjustdirection" in mafft_arguments(DNA, adjust_direction=True)
    assert "--adjustdirection" not in mafft_arguments(PROTEIN, adjust_direction=True)


def test_a_turned_row_turns_its_source() -> None:
    circle = AlignSource("ring", "AACCGGTACG", DNA, circular=True).oriented(3, False)
    output = ">s0\nacgtacgtac\n>_R_s1\n" + reverse_complement(circle.sequence).lower() + "\n"
    alignment = parse_output(output, [*_dna("ACGTACGTAC"), circle], DNA)
    turned = alignment.sources[1]
    assert (turned.rotation, turned.reverse) == (3, True)
    assert alignment.rows[1] == reverse_complement(circle.sequence)
    assert turned.original == "AACCGGTACG"
    # Turned twice is where it was.
    again = parse_output(
        f">s0\nacgtacgtac\n>_R_s1\n{circle.sequence}\n", [*_dna("ACGTACGTAC"), turned], DNA
    )
    assert again.sources[1] == circle
    with pytest.raises(MultipleAlignmentError):
        parse_output(
            ">s0\nMK\n>_R_s1\nMK\n", [AlignSource(n, "MK", PROTEIN) for n in "ab"], PROTEIN
        )


# ---------------------------------------------------------------------- consensus


def test_consensus_takes_the_majority_and_codes_for_ties() -> None:
    alignment = _alignment(["ACGTA-", "ACGAA-", "ACCTT-", "AC-TTA"])
    # Column 2: G G C - -> G has 2 of 4, no majority: S (C or G).
    # Column 3: T A T T -> T. Column 4: A A T T -> W. Column 5: three gaps -> -.
    assert alignment.consensus() == "ACSTW-"
    assert alignment.conservation() == "**    "
    assert alignment.conserved_columns == 2
    assert alignment.differs_from_consensus(1) == (False, False, True, True, True, False)


def test_protein_consensus_has_x_where_no_residue_wins() -> None:
    alignment = _alignment(["MKLW", "MKIW", "MRVW"], PROTEIN)
    assert alignment.consensus() == "MKXW"
    assert alignment.conservation() == "*  *"


def test_identity_counts_columns_where_either_has_a_residue() -> None:
    alignment = _alignment(["ACGTACGT", "ACGAAC--", "--------"])
    # Row 0 has a residue in all 8 columns; 5 of them are identical in row 1 (A C G A C).
    assert alignment.identity(0, 1) == pytest.approx(5 / 8)
    assert alignment.identity(0, 0) == 1
    assert alignment.identity(1, 2) == 0


# ---------------------------------------------------------------------- preparing


def test_sources_must_be_two_or_more_and_of_one_kind() -> None:
    with pytest.raises(ValueError, match="at least two"):
        prepare_sources(_dna("ACGT"), DNA)
    mixed = [*_dna("ACGT"), AlignSource("p", "MKV", PROTEIN)]
    with pytest.raises(ValueError, match="all sequences must be DNA"):
        prepare_sources(mixed, DNA)


def test_circular_plasmids_are_turned_onto_the_first() -> None:
    puc19c = read_file(REFERENCE_DIR / "pUC19_L09137.2.gb").records[0]
    puc19 = read_file(REFERENCE_DIR / "pUC19_M77789.2.gb").records[0]
    linear = AlignSource("insert", puc19.sequence[100:400], DNA)
    sources = [source_from_record(puc19c), source_from_record(puc19), linear]
    prepared, notes = prepare_sources(sources, DNA)
    assert prepared[0] is sources[0]
    assert prepared[1].sequence == puc19c.sequence and prepared[1].reverse
    assert prepared[2] is linear  # not circular: left as it is
    assert len(notes) == 1 and "other strand" in notes[0]
    unturned, notes = prepare_sources(sources, DNA, match_origins=False)
    assert unturned == sources and not notes


# ---------------------------------------------------------------------- finding MAFFT


def _package(folder: Path) -> Path:
    root = folder / "mafft-win"
    (root / "usr" / "bin").mkdir(parents=True)
    (root / "usr" / "bin" / "bash.exe").write_bytes(b"")
    (root / "usr" / "bin" / "mafft").write_text("#!/bin/sh\n", encoding="utf-8")
    (root / "mafft.bat").write_text("@echo off\n", encoding="utf-8")
    return root


def test_the_windows_package_is_found_next_to_the_program(tmp_path: Path) -> None:
    root = _package(tmp_path)
    program = find_mafft(None, [tmp_path])
    assert program == MafftProgram(root / "mafft.bat", root)
    command = program.command(["--auto", INPUT_NAME])
    assert command == [
        str(root / "usr" / "bin" / "bash.exe"),
        "/usr/bin/mafft",
        "--auto",
        INPUT_NAME,
    ]
    environment = program.environment({"PATH": "C:\\Windows"})
    assert environment["PATH"].startswith("/usr/bin/")
    assert environment["MAFFT_BINARIES"] == "/usr/lib/mafft"


def test_a_configured_program_comes_first(tmp_path: Path) -> None:
    root = _package(tmp_path)
    assert find_mafft(root / "mafft.bat").root == root
    assert find_mafft(root).root == root
    executable = tmp_path / "my-mafft"
    executable.write_text("", encoding="utf-8")
    assert find_mafft(executable, [tmp_path]) == MafftProgram(executable)
    assert find_mafft(executable).command(["x"]) == [str(executable), "x"]


def test_without_mafft_there_is_none(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setenv("PATH", str(tmp_path))
    monkeypatch.setattr("core.align.multiple.HOMEBREW_PATH", str(tmp_path))
    assert find_mafft(tmp_path / "missing", [tmp_path]) is None


@pytest.mark.skipif(sys.platform != "darwin", reason="Homebrew's folders are looked at on macOS")
def test_mafft_of_homebrew_is_found_without_the_search_path(tmp_path: Path, monkeypatch) -> None:
    homebrew = tmp_path / "homebrew"
    homebrew.mkdir()
    (homebrew / "mafft").touch(mode=0o755)
    monkeypatch.setenv("PATH", str(tmp_path))
    monkeypatch.setattr("core.align.multiple.HOMEBREW_PATH", str(homebrew))
    assert find_mafft() == MafftProgram(homebrew / "mafft")


def test_a_failing_program_is_reported(tmp_path: Path) -> None:
    sources = _dna("ACGTACGT", "ACGTTACGT")
    # Python started with MAFFT's arguments stops with an error.
    with pytest.raises(MultipleAlignmentError, match="stopped"):
        run_mafft(MafftProgram(Path(sys.executable)), sources, DNA)
    with pytest.raises(MultipleAlignmentError, match="could not be started"):
        run_mafft(MafftProgram(tmp_path / "missing.exe"), sources, DNA)


# ---------------------------------------------------------------------- the real MAFFT


@needs_mafft
def test_mafft_aligns_plasmids_from_both_strands() -> None:
    records = [
        read_file(REFERENCE_DIR / name).records[0]
        for name in ("pUC19_L09137.2.gb", "pUC19_M77789.2.gb", "pBR322_J01749.1.gb")
    ]
    alignment = run_mafft(find_mafft(), [source_from_record(r) for r in records], DNA)
    assert alignment.identity(0, 1) == 1
    assert 0.3 < alignment.identity(0, 2) < 0.7
    for row, source in zip(alignment.rows, alignment.sources, strict=True):
        assert row.replace("-", "") == source.sequence


@needs_mafft
def test_mafft_puts_known_deletions_where_they_are() -> None:
    rng = random.Random(11)
    base = "".join(rng.choice("ACGT") for _ in range(600))
    deleted = base[:200] + base[212:]  # 12 bases missing after base 200
    changed = base[:400] + ("A" if base[400] != "A" else "C") + base[401:]
    alignment = run_mafft(find_mafft(), _dna(base, deleted, changed), DNA)
    assert len(alignment) == 600
    assert alignment.rows[1][200:212] == "-" * 12
    assert alignment.rows[0] == base
    assert alignment.consensus() == base
    assert alignment.conserved_columns == 600 - 12 - 1


@needs_mafft
def test_mafft_aligns_proteins_with_unusual_letters() -> None:
    sources = [
        AlignSource("a", "MKVLAAGIWUO*", PROTEIN),
        AlignSource("b", "MKVLAGIW", PROTEIN),
        AlignSource("c", "MKVLAAGIW", PROTEIN),
    ]
    alignment = run_mafft(find_mafft(), sources, PROTEIN)
    assert alignment.rows[0] == "MKVLAAGIWUO*"
    assert alignment.rows[2].startswith("MKVLAAGIW")


@needs_mafft
@pytest.mark.parametrize("method", list(MafftMethod))
def test_every_method_puts_a_known_deletion_where_it_is(method: MafftMethod) -> None:
    rng = random.Random(11)
    base = "".join(rng.choice("ACGT") for _ in range(600))
    deleted = base[:200] + base[212:]
    alignment = run_mafft(find_mafft(), _dna(base, deleted, base), DNA, method=method)
    assert alignment.rows == (base, base[:200] + "-" * 12 + base[212:], base)


@needs_mafft
def test_the_method_for_large_gaps_finds_the_exons_of_a_cdna() -> None:
    # Four exons of 150 bases in 2.4 kb of genomic sequence; the introns are other bases,
    # so that the gaps of the cDNA are known but for bases shared at their ends.
    rng = random.Random(3)
    parts = ["".join(rng.choice("ACGT") for _ in range(n)) for n in (150, 600) * 3 + (150,)]
    genome = "".join(parts)
    cdna = "".join(parts[::2])
    alignment = run_mafft(find_mafft(), _dna(genome, cdna), DNA, method=MafftMethod.LARGE_GAPS)
    identical = sum(x == y for x, y in zip(*alignment.rows, strict=True))
    assert identical >= len(cdna) - 10
    gaps = [len(run) for run in re.findall("-+", alignment.rows[1])]
    assert sum(n > 500 for n in gaps) == 3


@needs_mafft
def test_a_sequence_from_the_other_strand_is_turned() -> None:
    rng = random.Random(7)
    base = "".join(rng.choice("ACGT") for _ in range(500))
    part = reverse_complement(base[100:400])
    alignment = run_mafft(find_mafft(), _dna(base, part), DNA, adjust_direction=True)
    assert alignment.rows == (base, "-" * 100 + base[100:400] + "-" * 100)
    turned = alignment.sources[1]
    assert turned.reverse
    assert turned.original == part
    # The first base shown is the last of the sequence as it came.
    assert turned.original_index(0) == 299
    assert alignment.notes == ("seq 1 is read on its other strand",)
    plain = run_mafft(find_mafft(), _dna(base, part), DNA)
    assert not plain.sources[1].reverse
