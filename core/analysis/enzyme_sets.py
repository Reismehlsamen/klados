"""The user's own enzyme sets: named lists of enzymes, for example those in the freezer.

All sets of a user live in one UTF-8 JSON file::

    {
      "format": "klados-enzyme-sets",
      "version": 1,
      "sets": [
        {"name": "Our freezer", "enzymes": ["BamHI", "EcoRI", "XhoI"]}
      ]
    }

A set stores enzyme names, not enzyme data: the sites and cuts always come from the
enzyme data of the program. A name that the data no longer know, for example after a
REBASE update, is reported by :func:`resolve_set` and not dropped from the file.
"""

from __future__ import annotations

import json
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from pathlib import Path

from core.analysis.restriction import Enzyme, EnzymeDatabase
from core.io.formats import SequenceFileError
from core.io.writer import write_text_atomically

FORMAT_TAG = "klados-enzyme-sets"
# The name before 04.12.2026 (the program was called Virga): files written then are still read.
_LEGACY_FORMAT_TAG = "virga-enzyme-sets"
FORMAT_VERSION = 1


class EnzymeSetError(ValueError):
    """The set file cannot be read or written, or a set is not valid."""


@dataclass(frozen=True, slots=True)
class EnzymeSet:
    name: str
    enzymes: tuple[str, ...]

    def __post_init__(self) -> None:
        name = self.name.strip()
        if not name:
            raise EnzymeSetError("an enzyme set needs a name")
        names: list[str] = []
        seen: set[str] = set()
        for enzyme in self.enzymes:
            enzyme = enzyme.strip()
            if enzyme and enzyme.casefold() not in seen:
                seen.add(enzyme.casefold())
                names.append(enzyme)
        object.__setattr__(self, "name", name)
        object.__setattr__(self, "enzymes", tuple(names))


def resolve_set(enzyme_set: EnzymeSet, database: EnzymeDatabase) -> tuple[list[Enzyme], list[str]]:
    """The enzymes of a set, sorted by name, and the names the data do not know."""
    found = []
    missing = []
    for name in enzyme_set.enzymes:
        enzyme = database.get(name)
        if enzyme is None:
            missing.append(name)
        else:
            found.append(enzyme)
    found.sort(key=lambda enzyme: enzyme.name.casefold())
    return found, missing


def sets_to_json(sets: Iterable[EnzymeSet]) -> str:
    data = {
        "format": FORMAT_TAG,
        "version": FORMAT_VERSION,
        "sets": [{"name": s.name, "enzymes": list(s.enzymes)} for s in sets],
    }
    return json.dumps(data, indent=2, ensure_ascii=False) + "\n"


def sets_from_json(text: str, what: str) -> list[EnzymeSet]:
    try:
        data = json.loads(text)
    except ValueError as exc:
        raise EnzymeSetError(f"{what} is not a valid JSON file: {exc}") from exc
    if not isinstance(data, dict) or data.get("format") not in (
        FORMAT_TAG,
        _LEGACY_FORMAT_TAG,
    ):
        raise EnzymeSetError(f"{what} is not an enzyme set file.")
    if data.get("version") != FORMAT_VERSION:
        raise EnzymeSetError(
            f"{what} has version {data.get('version')!r}; this program reads version "
            f"{FORMAT_VERSION}."
        )
    try:
        sets = [
            EnzymeSet(str(item["name"]), tuple(str(name) for name in item["enzymes"]))
            for item in data["sets"]
        ]
    except (KeyError, TypeError) as exc:
        raise EnzymeSetError(f"{what} is damaged: {exc!r} is missing or wrong.") from exc
    names = [s.name.casefold() for s in sets]
    duplicates = sorted({s.name for s in sets if names.count(s.name.casefold()) > 1})
    if duplicates:
        raise EnzymeSetError(f"{what} holds two sets called {duplicates[0]!r}.")
    return sets


def read_enzyme_sets(path: Path | str) -> list[EnzymeSet]:
    """The sets stored in a file; no file means no sets. Raises ``EnzymeSetError``."""
    path = Path(path)
    if not path.exists():
        return []
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        raise EnzymeSetError(f"Cannot read {path.name}: {exc}.") from exc
    return sets_from_json(text, path.name)


def write_enzyme_sets(sets: Sequence[EnzymeSet], path: Path | str) -> None:
    """Write all sets to a file, replacing it. Raises ``EnzymeSetError``."""
    path = Path(path)
    names = [s.name.casefold() for s in sets]
    if len(set(names)) != len(names):
        raise EnzymeSetError("Two enzyme sets must not have the same name.")
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        write_text_atomically(path, sets_to_json(sets))
    except (OSError, SequenceFileError) as exc:
        raise EnzymeSetError(str(exc)) from exc
