"""Files written before the rename (the program was called Virga until 04.12.2026) still open."""

from __future__ import annotations

import json

from core.analysis.enzyme_sets import FORMAT_TAG as SETS
from core.analysis.ladder import FORMAT_TAG as LADDERS
from core.analysis.ladder import ladders_from_json, ladders_to_json
from core.annotation import standard_library
from core.annotation.library import FORMAT_TAG as LIBRARY
from core.annotation.library import library_from_json, library_to_json


def _legacy(text: str, tag: str) -> str:
    assert tag.startswith("klados-")
    data = json.loads(text)
    data["format"] = "virga-" + tag.removeprefix("klados-")
    return json.dumps(data)


def test_ladders_of_the_old_name_are_read() -> None:
    from core.analysis import standard_ladders

    ladders = standard_ladders()[:2]
    assert ladders_from_json(_legacy(ladders_to_json(ladders), LADDERS)) == tuple(ladders)


def test_a_feature_library_of_the_old_name_is_read() -> None:
    library = standard_library()
    again = library_from_json(_legacy(library_to_json(library), LIBRARY), "old.json")
    assert again.name == library.name and len(again.entries) == len(library.entries)


def test_the_tags_carry_the_new_name() -> None:
    assert (
        LADDERS.startswith("klados-")
        and SETS.startswith("klados-")
        and LIBRARY.startswith("klados-")
    )


def test_a_file_of_map_edits_of_the_old_name_is_read(tmp_path) -> None:
    from gui.map_editor_edits import MapEdits
    from gui.map_editor_files import EditsFile, read_edits, write_edits

    path = tmp_path / "old.virgamap"
    write_edits(path, EditsFile(MapEdits(), "pTest", 100, True))
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["format"] == "klados-map-edits"
    data["format"] = "virga-map-edits"
    path.write_text(json.dumps(data), encoding="utf-8")
    assert read_edits(path).name == "pTest"
