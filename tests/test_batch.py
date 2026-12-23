"""Annotating and converting a whole folder of sequence files (``core/batch.py``).

The batch is checked against a second, independent path: every feature it adds to a record
is compared with a direct ``detect_features`` call on the same record.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from core.annotation import FeatureLibrary, LibraryEntry, detect_features, standard_library
from core.batch import FileOutcome, process_files, readable_files
from core.io import FileFormat, read_file

COPIED = (
    "pUC19_L09137.2.gb",
    "pBR322_J01749.1.gb",
    "synthetic_circular.embl",
    "two_fragments.fasta",
)

# Bases 81..110 of tests/reference/synthetic_circular.embl, the only stretch of that
# construct no feature covers.
EMBL_FREE_STRETCH = "CGTCGTTTTACAACGTCGTGACTGGGAAAA"


@pytest.fixture
def folder(tmp_path: Path, reference_dir: Path) -> Path:
    """A folder of copies of the reference files, plus a file Klados does not read."""
    source = tmp_path / "plasmids"
    source.mkdir()
    for name in COPIED:
        shutil.copy(reference_dir / name, source / name)
    (source / "notes.txt").write_text("not a sequence\n", encoding="utf-8")
    return source


@pytest.fixture
def library() -> FeatureLibrary:
    """A library with one entry that occurs in pUC19: the lac operator."""
    return FeatureLibrary(
        "Test", (LibraryEntry("lac operator", "protein_bind", "GGAATTGTGAGCGGATAACAATT"),)
    )


def test_readable_files_lists_the_sequence_files_and_names_the_rest(folder: Path) -> None:
    files, skipped = readable_files(folder)

    assert [path.name for path in files] == sorted(COPIED, key=str.lower)
    assert [path.name for path in skipped] == ["notes.txt"]


def test_readable_files_leaves_folders_out(folder: Path) -> None:
    (folder / "old").mkdir()

    files, skipped = readable_files(folder)

    assert all(path.is_file() for path in files + skipped)
    assert "old" not in [path.name for path in files + skipped]


def test_annotation_matches_a_direct_search(folder: Path, tmp_path: Path) -> None:
    """Every feature the batch adds is one a direct ``detect_features`` finds as well."""
    target = tmp_path / "annotated"
    libraries = [standard_library()]

    outcomes = list(
        process_files(
            readable_files(folder)[0],
            libraries=libraries,
            write_format=FileFormat.GENBANK,
            destination=target,
        )
    )

    assert [outcome.error for outcome in outcomes] == [None] * len(COPIED)
    total = 0
    for outcome in outcomes:
        before = read_file(outcome.source).records
        after = read_file(outcome.written).records
        assert outcome.records == len(before) == len(after)
        expected = 0
        for record, written in zip(before, after, strict=True):
            wanted = [
                detection
                for detection in detect_features(record, libraries)
                if not detection.already_annotated
            ]
            expected += len(wanted)
            added = written.features[len(record.features) :]
            assert [feature.label for feature in added] == [
                detection.entry.name for detection in wanted
            ]
            assert [feature.location.to_insdc() for feature in added] == [
                detection.location.to_insdc() for detection in wanted
            ]
        assert outcome.added == expected
        total += expected
    assert total > 0  # the standard library finds its parts in the reference plasmids


def test_writing_into_another_folder_leaves_the_originals_untouched(
    folder: Path, tmp_path: Path, library: FeatureLibrary
) -> None:
    before = {path.name: path.read_bytes() for path in folder.iterdir()}
    target = tmp_path / "annotated"

    outcomes = list(
        process_files(
            readable_files(folder)[0],
            libraries=[library],
            write_format=FileFormat.GENBANK,
            destination=target,
        )
    )

    assert {path.name: path.read_bytes() for path in folder.iterdir()} == before
    assert sorted(path.name for path in target.iterdir()) == sorted(
        Path(name).stem + ".gb" for name in COPIED
    )
    assert all(outcome.written is not None for outcome in outcomes)
    assert all(outcome.written.parent == target for outcome in outcomes)


def test_writing_back_into_the_files_changes_them(folder: Path, library: FeatureLibrary) -> None:
    source = folder / "pUC19_L09137.2.gb"
    before = source.read_bytes()

    outcome = next(iter(process_files([source], libraries=[library], destination=None)))

    assert outcome.written == source
    assert outcome.added == 1
    assert source.read_bytes() != before
    assert "lac operator" in [feature.label for feature in read_file(source).records[0].features]


def test_an_unreadable_file_is_reported_and_does_not_stop_the_run(
    folder: Path, tmp_path: Path, library: FeatureLibrary
) -> None:
    broken = folder / "broken.gb"
    broken.write_text("this is not a GenBank file at all\n", encoding="utf-8")
    target = tmp_path / "out"

    outcomes = list(
        process_files(
            readable_files(folder)[0],
            libraries=[library],
            write_format=FileFormat.GENBANK,
            destination=target,
        )
    )

    failed = [outcome for outcome in outcomes if outcome.error is not None]
    assert [outcome.source for outcome in failed] == [broken]
    assert failed[0].written is None
    assert len(outcomes) == len(COPIED) + 1
    assert not (target / "broken.gb").exists()
    assert len(list(target.iterdir())) == len(COPIED)


def test_two_files_falling_on_one_name_are_refused(tmp_path: Path, reference_dir: Path) -> None:
    folder = tmp_path / "plasmids"
    folder.mkdir()
    shutil.copy(reference_dir / "pUC19_L09137.2.gb", folder / "clone.gb")
    shutil.copy(reference_dir / "two_fragments.fasta", folder / "clone.fasta")
    target = tmp_path / "out"

    outcomes = list(
        process_files(
            readable_files(folder)[0], write_format=FileFormat.GENBANK, destination=target
        )
    )

    assert [outcome.written for outcome in outcomes] == [None, None]
    assert all("clone.gb" in str(outcome.error) for outcome in outcomes)
    assert not target.exists() or not list(target.iterdir())


def test_a_format_that_cannot_be_written_is_reported(folder: Path) -> None:
    embl = folder / "synthetic_circular.embl"
    library = FeatureLibrary(
        "Test", (LibraryEntry("free block", "misc_feature", EMBL_FREE_STRETCH),)
    )
    before = embl.read_bytes()

    outcome = next(iter(process_files([embl], libraries=[library], destination=None)))

    assert outcome.added == 1
    assert outcome.written is None
    assert "EMBL" in str(outcome.error)
    assert embl.read_bytes() == before


def test_annotating_without_a_hit_writes_nothing(folder: Path, tmp_path: Path) -> None:
    library = FeatureLibrary(
        "Test", (LibraryEntry("nowhere", "misc_feature", "ACGTACGTACGTAAACCCGGGTTTAAACCCGGGTTT"),)
    )
    target = tmp_path / "out"

    outcomes = list(
        process_files(readable_files(folder)[0], libraries=[library], destination=target)
    )

    assert [outcome.added for outcome in outcomes] == [0] * len(COPIED)
    assert all(outcome.written is None and outcome.error is None for outcome in outcomes)
    assert not target.exists() or not list(target.iterdir())


def test_converting_writes_every_file_whatever_it_found(folder: Path, tmp_path: Path) -> None:
    target = tmp_path / "out"

    outcomes = list(
        process_files(readable_files(folder)[0], write_format=FileFormat.FASTA, destination=target)
    )

    assert all(outcome.written is not None for outcome in outcomes)
    assert all(outcome.written_as is FileFormat.FASTA for outcome in outcomes)
    assert all(outcome.added == 0 for outcome in outcomes)


def test_warnings_of_reading_and_writing_are_passed_on(folder: Path, tmp_path: Path) -> None:
    outcome = next(
        iter(
            process_files(
                [folder / "pUC19_L09137.2.gb"],
                write_format=FileFormat.FASTA,
                destination=tmp_path / "out",
            )
        )
    )

    assert any("FASTA" in str(warning) for warning in outcome.warnings)


def test_cancelling_stops_the_run(folder: Path, tmp_path: Path, library: FeatureLibrary) -> None:
    seen: list[Path] = []

    def cancelled() -> bool:
        return len(seen) >= 2

    for outcome in process_files(
        readable_files(folder)[0],
        libraries=[library],
        write_format=FileFormat.GENBANK,
        destination=tmp_path / "out",
        cancelled=cancelled,
    ):
        seen.append(outcome.source)

    assert len(seen) == 2


def test_a_run_without_anything_to_do_is_refused(folder: Path) -> None:
    with pytest.raises(ValueError, match="nothing to do"):
        list(process_files(readable_files(folder)[0], destination=None))


def test_an_outcome_says_nothing_happened_by_default() -> None:
    outcome = FileOutcome(Path("a.gb"))

    assert (outcome.records, outcome.added, outcome.written, outcome.error) == (0, 0, None, None)


def test_names_that_differ_only_in_case_are_one_target(tmp_path: Path, reference_dir: Path) -> None:
    """On Windows, the target platform, Clone.gb and clone.gb are one file."""
    folder = tmp_path / "plasmids"
    folder.mkdir()
    shutil.copy(reference_dir / "pUC19_L09137.2.gb", folder / "Clone.gb")
    shutil.copy(reference_dir / "two_fragments.fasta", folder / "clone.fasta")
    target = tmp_path / "out"

    outcomes = list(
        process_files(
            readable_files(folder)[0], write_format=FileFormat.GENBANK, destination=target
        )
    )

    assert [outcome.written for outcome in outcomes] == [None, None]
    assert all(outcome.error is not None for outcome in outcomes)


def test_a_file_that_cannot_be_looked_at_does_not_hide_the_folder(
    folder: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """One locked file on a share must not cost the other two hundred."""
    locked = "pUC19_L09137.2.gb"
    real_is_file = Path.is_file

    def is_file(self: Path) -> bool:
        if self.name == locked:
            raise PermissionError(13, "Permission denied")
        return real_is_file(self)

    monkeypatch.setattr(Path, "is_file", is_file)

    readable, skipped = readable_files(folder)

    assert locked not in [path.name for path in readable]
    assert "pBR322_J01749.1.gb" in [path.name for path in readable]
    assert locked in [path.name for path in skipped]
