"""The files opened last, for the start page and the File menu.

The list lives in the settings file (``gui/settings.py``) as JSON, newest first. Each
entry keeps a small summary of the file as it was when last opened: name, length,
topology and the largest features, enough to draw a preview without reading the file
again. The summary may be out of date; the file itself is the truth and is read only
when the user opens it. A file that has gone missing stays in the list and is shown as
missing, until the user opens something else in its place or clears the list.

A value that cannot be read, for example after the file was edited by hand, is skipped.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

from core.model import SequenceRecord, Strand
from gui.feature_style import FeatureClass, class_of, is_displayed
from gui.settings import settings

MAX_RECENT = 12
# Enough for a recognisable preview; small files keep the settings file short.
MAX_PREVIEW_FEATURES = 16
_KEY = "recent/files"


@dataclass(frozen=True)
class PreviewFeature:
    """One feature of the preview: colour class and span, 0-based and half-open."""

    feature_class: FeatureClass
    start: int
    end: int
    reverse: bool


@dataclass(frozen=True)
class RecentFile:
    path: Path
    name: str
    length: int
    circular: bool
    record_count: int
    opened: datetime
    features: tuple[PreviewFeature, ...] = ()

    def exists(self) -> bool:
        return self.path.is_file()


def summarise(path: Path, records: tuple[SequenceRecord, ...] | list[SequenceRecord]) -> RecentFile:
    """The entry for a file that was just opened or saved. ``records`` must not be empty."""
    first = records[0]
    spans: list[PreviewFeature] = []
    for feature in first.features:
        if not is_displayed(feature):
            continue
        segments = feature.location.segments
        reverse = segments[0].strand is Strand.REVERSE
        for segment in segments:
            spans.append(PreviewFeature(class_of(feature), segment.start, segment.end, reverse))
    # The largest features say most about a construct at thumbnail size.
    spans.sort(key=lambda span: span.end - span.start, reverse=True)
    return RecentFile(
        path=path,
        name=first.name or path.stem,
        length=len(first),
        circular=first.is_circular,
        record_count=len(records),
        opened=datetime.now().replace(microsecond=0),
        features=tuple(spans[:MAX_PREVIEW_FEATURES]),
    )


def recent_files() -> list[RecentFile]:
    """The list, newest first."""
    raw = settings().value(_KEY, "")
    try:
        entries = json.loads(raw) if isinstance(raw, str) and raw else []
    except json.JSONDecodeError:
        return []
    if not isinstance(entries, list):
        return []
    files = []
    for entry in entries:
        recent = _from_json(entry)
        if recent is not None:
            files.append(recent)
    return files[:MAX_RECENT]


def remember(recent: RecentFile) -> list[RecentFile]:
    """Put a file at the top of the list. Returns the new list."""
    files = [entry for entry in recent_files() if not _same_file(entry.path, recent.path)]
    files.insert(0, recent)
    files = files[:MAX_RECENT]
    _store(files)
    return files


def forget(path: Path) -> list[RecentFile]:
    """Take one file off the list. Returns the new list."""
    files = [entry for entry in recent_files() if not _same_file(entry.path, path)]
    _store(files)
    return files


def clear() -> None:
    settings().remove(_KEY)


def _same_file(first: Path, second: Path) -> bool:
    # Windows paths are case-insensitive; comparing case-folded is safe on the others too,
    # at worst two files differing only in case share one entry.
    return str(first).casefold() == str(second).casefold()


def _store(files: list[RecentFile]) -> None:
    settings().setValue(_KEY, json.dumps([_to_json(entry) for entry in files]))


def _to_json(recent: RecentFile) -> dict:
    return {
        "path": str(recent.path),
        "name": recent.name,
        "length": recent.length,
        "circular": recent.circular,
        "records": recent.record_count,
        "opened": recent.opened.isoformat(),
        "features": [
            [span.feature_class.value, span.start, span.end, span.reverse]
            for span in recent.features
        ],
    }


def _from_json(entry: object) -> RecentFile | None:
    if not isinstance(entry, dict):
        return None
    try:
        features = tuple(
            PreviewFeature(FeatureClass(kind), int(start), int(end), bool(reverse))
            for kind, start, end, reverse in entry.get("features", [])
        )
        return RecentFile(
            path=Path(str(entry["path"])),
            name=str(entry["name"]),
            length=int(entry["length"]),
            circular=bool(entry["circular"]),
            record_count=int(entry["records"]),
            opened=datetime.fromisoformat(str(entry["opened"])),
            features=features,
        )
    except (KeyError, TypeError, ValueError):
        return None
