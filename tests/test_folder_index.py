"""The folder index and the search over it (core/index.py).

Every hit is recomputed without the index, with ``read_file`` plus ``find_matches``, so
a wrong index cannot agree with itself. The folder holds copies of the reference files
(tests/reference/README.md).
"""

from __future__ import annotations

import os
import re
import shutil
from pathlib import Path

import pytest

from core.analysis.search import find_matches
from core.index import FolderIndex, FolderIndexError
from core.io import read_file
from core.model import Topology

FILES = ("pUC19_L09137.2.gb", "pBR322_J01749.1.gb", "synthetic_circular.gb")


@pytest.fixture
def folder(reference_dir: Path, tmp_path: Path) -> Path:
    plasmids = tmp_path / "plasmids"
    plasmids.mkdir()
    for name in FILES:
        shutil.copy(reference_dir / name, plasmids / name)
    return plasmids


@pytest.fixture
def index(tmp_path: Path):
    with FolderIndex(tmp_path / "folder-index.sqlite3") as open_index:
        yield open_index


def _files_read(folder: Path) -> dict[tuple[str, int], object]:
    """Every record of the folder, read without the index, by file and number."""
    return {
        (path.relative_to(folder).as_posix(), number): record
        for path in sorted(folder.rglob("*"))
        if path.is_file()
        for number, record in enumerate(read_file(path).records)
    }


def _found(hits, folder: Path) -> dict[tuple[str, int], object]:
    return {(hit.path.relative_to(folder).as_posix(), hit.record_index): hit for hit in hits}


def _words(text: str) -> list[str]:
    return re.findall(r"[0-9A-Za-z]+", text.casefold())


def _text_expected(folder: Path, query: str) -> set[tuple[str, int]]:
    """Which records start a word with every word of the query, computed without the
    index: the same question the full-text search answers."""
    wanted = _words(query)
    expected = set()
    for key, record in _files_read(folder).items():
        words = _words(
            " ".join(
                [
                    key[0],
                    record.name,
                    record.description,
                    *(f"{feature.label} {feature.type}" for feature in record.features),
                ]
            )
        )
        if wanted and all(any(word.startswith(part) for word in words) for part in wanted):
            expected.add(key)
    return expected


def _bases_expected(folder: Path, pattern: str) -> dict[tuple[str, int], list]:
    """Where the pattern sits in each record, computed without the index."""
    expected = {}
    for key, record in _files_read(folder).items():
        matches = find_matches(record.sequence, pattern, circular=record.is_circular)
        if matches:
            expected[key] = matches
    return expected


def _age(path: Path, seconds: int) -> None:
    """Move a file's time stamp, so a second scan cannot miss the change."""
    when = path.stat().st_mtime + seconds
    os.utime(path, (when, when))


def test_scan_stores_the_facts_of_every_record(index, folder) -> None:
    report = index.scan(folder)

    assert (report.added, report.updated, report.removed) == (len(FILES), 0, 0)
    assert report.problems == ()
    for key, record in _files_read(folder).items():
        hit = _found(index.search_text(record.name), folder)[key]
        assert (hit.name, hit.length, hit.topology) == (record.name, len(record), record.topology)
        assert hit.description == record.description


def test_a_second_scan_reads_nothing(index, folder) -> None:
    index.scan(folder)

    report = index.scan(folder)

    assert (report.added, report.updated, report.removed) == (0, 0, 0)
    assert report.unchanged == len(FILES)


def test_a_changed_file_is_read_again(index, folder, reference_dir) -> None:
    index.scan(folder)
    changed = folder / "synthetic_circular.gb"
    shutil.copy(reference_dir / "pUC19_M77789.2.gb", changed)  # SYNPUC19V instead of SYNTH_CIRC
    _age(changed, 10)

    report = index.scan(folder)

    assert (report.added, report.updated, report.removed) == (0, 1, 0)
    assert set(_found(index.search_text("SYNPUC19V"), folder)) == {("synthetic_circular.gb", 0)}
    assert index.search_text("SYNTH_CIRC") == []


def test_a_removed_file_disappears(index, folder) -> None:
    index.scan(folder)
    (folder / "pBR322_J01749.1.gb").unlink()

    report = index.scan(folder)

    assert (report.added, report.updated, report.removed) == (0, 0, 1)
    assert index.search_text("SYNPBR322") == []


def test_an_unreadable_file_is_a_problem_and_the_others_are_read(index, folder) -> None:
    (folder / "broken.gb").write_text("LOCUS this is not a GenBank file\n", encoding="utf-8")

    report = index.scan(folder)

    assert report.added == len(FILES)
    (problem,) = report.problems
    assert "broken.gb" in problem
    assert len(index.search_text("SYNPBR322")) == 1


def test_an_unreadable_file_is_tried_again_in_the_next_scan(index, folder) -> None:
    (folder / "broken.gb").write_text("LOCUS this is not a GenBank file\n", encoding="utf-8")
    index.scan(folder)

    report = index.scan(folder)

    assert len(report.problems) == 1


def test_files_in_subfolders_are_indexed(index, folder, reference_dir) -> None:
    deeper = folder / "project"
    deeper.mkdir()
    shutil.copy(reference_dir / "pUC19_M77789.2.gb", deeper / "pUC19_M77789.2.gb")

    report = index.scan(folder)

    assert report.added == len(FILES) + 1
    assert ("project/pUC19_M77789.2.gb", 0) in _found(index.search_text("SYNPUC19V"), folder)


def test_another_folder_replaces_the_one_indexed(index, folder, reference_dir, tmp_path) -> None:
    index.scan(folder)
    other = tmp_path / "other"
    other.mkdir()
    shutil.copy(reference_dir / "pUC19_M77789.2.gb", other / "pUC19_M77789.2.gb")

    report = index.scan(other)

    assert report.added == 1
    assert index.folder == other
    assert index.search_text("SYNPBR322") == []


def test_what_was_indexed_is_still_found_after_reopening(tmp_path, folder) -> None:
    database = tmp_path / "folder-index.sqlite3"
    with FolderIndex(database) as index:
        index.scan(folder)

    with FolderIndex(database) as index:
        assert index.folder == folder
        assert len(index.search_text("SYNPBR322")) == 1


def test_text_search_finds_a_feature_name(index, folder) -> None:
    index.scan(folder)

    found = _found(index.search_text("bla"), folder)

    assert set(found) == _text_expected(folder, "bla") == {("pBR322_J01749.1.gb", 0)}


def test_text_search_finds_a_feature_type(index, folder) -> None:
    index.scan(folder)

    found = _found(index.search_text("rep_origin"), folder)

    assert set(found) == _text_expected(folder, "rep_origin") == {("pBR322_J01749.1.gb", 0)}


def test_text_search_finds_the_file_name(index, folder) -> None:
    index.scan(folder)

    found = _found(index.search_text("synthetic_circular"), folder)

    assert set(found) == _text_expected(folder, "synthetic_circular")
    assert set(found) == {("synthetic_circular.gb", 0)}


def test_text_search_finds_the_description(index, folder) -> None:
    index.scan(folder)

    found = _found(index.search_text("cloning vector"), folder)

    assert set(found) == _text_expected(folder, "cloning vector")
    assert len(found) == 2  # the two reference vectors, not the synthetic construct


def test_text_search_wants_every_word(index, folder) -> None:
    index.scan(folder)

    assert index.search_text("cloning vector elephant") == []


def test_text_search_says_what_matched(index, folder) -> None:
    index.scan(folder)

    hits = index.search_text("rep_origin")

    assert hits and all("rep_origin" in hit.snippet for hit in hits)


def test_a_query_without_a_word_finds_nothing(index, folder) -> None:
    index.scan(folder)

    assert index.search_text(' " * ') == []


def test_punctuation_in_a_query_is_not_full_text_syntax(index, folder) -> None:
    index.scan(folder)

    assert _found(index.search_text('bla" *'), folder) == _found(index.search_text("bla"), folder)


def test_base_search_agrees_with_find_matches(index, folder) -> None:
    index.scan(folder)
    expected = _bases_expected(folder, "GAATTC")

    found = _found(index.search_bases("GAATTC"), folder)

    assert expected
    assert {key: list(hit.matches) for key, hit in found.items()} == expected


def test_base_search_crosses_the_origin(index, folder, reference_sequence) -> None:
    index.scan(folder)
    pattern = reference_sequence[-6:] + reference_sequence[:6]
    expected = _bases_expected(folder, pattern)

    found = _found(index.search_bases(pattern), folder)

    assert len(expected) == 1  # the circular construct, and only across its origin
    assert {key: list(hit.matches) for key, hit in found.items()} == expected


def test_base_search_finds_the_bottom_strand(index, folder) -> None:
    index.scan(folder)
    pattern = "TCGACCTGCAGGCATGCAAG"  # bases 21-40 of the construct, read on the bottom
    expected = _bases_expected(folder, pattern)

    found = _found(index.search_bases(pattern), folder)

    assert expected
    assert {key: list(hit.matches) for key, hit in found.items()} == expected


def test_base_search_takes_iupac_codes(index, folder) -> None:
    index.scan(folder)
    expected = _bases_expected(folder, "GGATCY")

    found = _found(index.search_bases("GGATCY"), folder)

    assert expected
    assert {key: list(hit.matches) for key, hit in found.items()} == expected


def test_base_search_reports_the_facts_of_the_record(index, folder) -> None:
    index.scan(folder)
    records = _files_read(folder)

    found = _found(index.search_bases("GAATTC"), folder)

    for key, hit in found.items():
        assert (hit.name, hit.length, hit.topology) == (
            records[key].name,
            len(records[key]),
            records[key].topology,
        )
    assert Topology.CIRCULAR in {hit.topology for hit in found.values()}


def test_the_index_makes_its_own_folder(tmp_path, folder) -> None:
    """On a fresh install %APPDATA%\\Klados does not exist yet."""
    with FolderIndex(tmp_path / "new" / "folder-index.sqlite3") as index:
        assert index.scan(folder).added == len(FILES)


def test_an_index_that_cannot_be_opened_is_reported(tmp_path) -> None:
    in_the_way = tmp_path / "file"
    in_the_way.write_text("not a folder", encoding="utf-8")

    with pytest.raises(FolderIndexError):
        FolderIndex(in_the_way / "folder-index.sqlite3")


def test_a_broken_index_is_built_again(tmp_path, folder) -> None:
    database = tmp_path / "folder-index.sqlite3"
    database.write_bytes(b"this is not a database")

    with FolderIndex(database) as index:
        assert index.scan(folder).added == len(FILES)


def test_a_folder_that_is_not_there_leaves_the_index_alone(index, folder) -> None:
    """A network drive that is not mounted must not empty the index: the answer
    "this sequence is not in my collection" would be wrong."""
    index.scan(folder)
    gone = folder.parent / "gone"

    report = index.scan(gone)

    assert report.problems and str(gone) in report.problems[0]
    assert (report.added, report.updated, report.removed) == (0, 0, 0)
    assert index.folder == folder
    assert len(index.search_text("SYNPBR322")) == 1


def test_a_file_whose_time_cannot_be_read_leaves_the_index(index, folder, monkeypatch) -> None:
    index.scan(folder)
    real_stat = Path.stat

    def refuse(self, *args, **kwargs):
        if self.name == "pBR322_J01749.1.gb":
            raise PermissionError(13, "Permission denied")
        return real_stat(self, *args, **kwargs)

    monkeypatch.setattr(Path, "stat", refuse)

    report = index.scan(folder)

    assert len(report.problems) == 1
    assert index.search_text("SYNPBR322") == []
