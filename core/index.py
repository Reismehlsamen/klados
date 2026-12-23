"""An index over a folder of sequence files, and the search over it.

The index is a SQLite database with an FTS5 table for the text of a record (file name,
record name, description, feature names and types) and an ordinary table for its facts
and bases. The bases stay out of the full text: a base search reads the sequences from the index and
runs :func:`core.analysis.search.find_matches` over them, which knows IUPAC codes, both
strands and the origin of a circular molecule.

The index holds one folder, with its subfolders; scanning another one replaces it. A
scan reads only files that are new or whose time stamp or size has changed, and drops
what is gone. A file that cannot be read is reported and left out, so the next scan
tries it again.

The database is derived data: a broken file or one from an older format version is
deleted and built again, never repaired. ``gui/`` says where it lives
(``%APPDATA%\\Klados``), as it does for enzyme sets and libraries.
"""

from __future__ import annotations

import re
import sqlite3
from dataclasses import dataclass
from pathlib import Path
from stat import S_ISREG

from core.analysis.search import Match, find_matches
from core.io import SequenceFileError, read_file, readable_formats
from core.messages import Message
from core.model import SequenceRecord, Topology


class FolderIndexError(Exception):
    """The index cannot be used at all; carries a :class:`~core.messages.Message`."""


FORMAT_VERSION = "1"

#: How many hits a search returns at most; a folder of thousands fills no table.
DEFAULT_LIMIT = 500

_SCHEMA = (
    "CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT NOT NULL)",
    "CREATE TABLE files(path TEXT PRIMARY KEY, mtime_ns INTEGER NOT NULL, size INTEGER NOT NULL)",
    "CREATE TABLE records(id INTEGER PRIMARY KEY, path TEXT NOT NULL, "
    "record_index INTEGER NOT NULL, name TEXT NOT NULL, description TEXT NOT NULL, "
    "length INTEGER NOT NULL, topology TEXT NOT NULL, sequence TEXT NOT NULL)",
    "CREATE INDEX records_path ON records(path)",
    "CREATE VIRTUAL TABLE search USING fts5(file, name, description, features)",
)

# Qualified, because the full-text table has columns of the same name.
_FACTS = (
    "records.path, records.record_index, records.name, records.description, "
    "records.length, records.topology"
)
_FACT_COLUMNS = "path, record_index, name, description, length, topology"

#: Words of a search query; everything else is punctuation of FTS5, not of a plasmid.
_WORD = re.compile(r"[^\W_]+(?:_[^\W_]+)*", re.UNICODE)


def readable_suffixes() -> frozenset[str]:
    """The file extensions a scan reads, lower case and with their dot."""
    return frozenset(ext.lower() for fmt in readable_formats() for ext in fmt.extensions)


@dataclass(frozen=True, slots=True)
class IndexHit:
    """One record of the index that a search found."""

    path: Path
    record_index: int
    name: str
    description: str
    length: int
    topology: Topology
    #: What matched in the text, as a piece of it; empty for a base search.
    snippet: str = ""
    #: Where the pattern sits; empty for a text search.
    matches: tuple[Match, ...] = ()


@dataclass(frozen=True, slots=True)
class ScanReport:
    """What one scan did. ``problems`` are files that could not be read."""

    added: int = 0
    updated: int = 0
    removed: int = 0
    unchanged: int = 0
    problems: tuple[Message, ...] = ()


class FolderIndex:
    """The index database. Use it as a context manager, or call :meth:`close`."""

    def __init__(self, database: Path | str) -> None:
        self.database = Path(database)
        self._connection = self._connect()

    def __enter__(self) -> FolderIndex:
        return self

    def __exit__(self, *_exception: object) -> None:
        self.close()

    def close(self) -> None:
        self._connection.close()

    @property
    def folder(self) -> Path | None:
        """The folder the index holds, or ``None`` while it is empty."""
        row = self._connection.execute("SELECT value FROM meta WHERE key = 'folder'").fetchone()
        return Path(row["value"]) if row else None

    def scan(self, folder: Path | str) -> ScanReport:
        """Bring the index up to date with ``folder`` and say what changed."""
        folder = Path(folder)
        if not folder.is_dir():
            # A folder that is not there (a network drive that is not mounted) must not
            # empty the index: "that sequence is not in my collection" would be a lie.
            return ScanReport(problems=(Message("index.folder_missing", folder=str(folder)),))
        if folder != self.folder:
            self._clear()
            self._connection.execute(
                "INSERT OR REPLACE INTO meta(key, value) VALUES ('folder', ?)", (str(folder),)
            )
        known = {
            row["path"]: (row["mtime_ns"], row["size"])
            for row in self._connection.execute("SELECT path, mtime_ns, size FROM files")
        }
        suffixes = readable_suffixes()
        added = updated = unchanged = 0
        problems: list[Message] = []
        seen: set[str] = set()
        for path in sorted(folder.rglob("*")):
            if path.suffix.lower() not in suffixes:
                continue
            name = path.relative_to(folder).as_posix()
            try:
                status = path.stat()  # also says whether it is a file; is_file() raises
            except OSError as exc:
                seen.add(name)
                problems.append(self._unreadable(path, exc.strerror or str(exc)))
                self._forget(name)  # what cannot be read must not stay in the index
                continue
            if not S_ISREG(status.st_mode):
                continue
            seen.add(name)
            if known.get(name) == (status.st_mtime_ns, status.st_size):
                unchanged += 1
                continue
            try:
                records = read_file(path).records
            except SequenceFileError as exc:
                problems.append(self._unreadable(path, str(exc)))
                self._forget(name)  # what cannot be read must not stay in the index
                continue
            self._store(name, status.st_mtime_ns, status.st_size, records)
            if name in known:
                updated += 1
            else:
                added += 1
        removed = 0
        for name in known.keys() - seen:
            self._forget(name)
            removed += 1
        self._connection.commit()
        return ScanReport(added, updated, removed, unchanged, tuple(problems))

    def search_text(self, query: str, *, limit: int = DEFAULT_LIMIT) -> list[IndexHit]:
        """Records whose file, name, description or features hold every word of ``query``."""
        match = self._full_text_query(query)
        if not match:
            return []
        rows = self._connection.execute(
            f"SELECT {_FACTS}, snippet(search, -1, '', '', '…', 12) AS snippet "
            "FROM search JOIN records ON records.id = search.rowid "
            "WHERE search MATCH ? ORDER BY rank LIMIT ?",
            (match, limit),
        )
        return [self._hit(row, snippet=row["snippet"]) for row in rows]

    def search_bases(self, pattern: str, *, limit: int = DEFAULT_LIMIT) -> list[IndexHit]:
        """Records that hold ``pattern``, which may contain IUPAC codes.

        Raises:
            ValueError: if the pattern is not a nucleotide sequence.
        """
        if not pattern.strip():
            return []
        hits = []
        rows = self._connection.execute(
            f"SELECT {_FACTS}, records.sequence FROM records "
            "ORDER BY records.path, records.record_index"
        )
        for row in rows:
            topology = Topology(row["topology"])
            matches = find_matches(row["sequence"], pattern, circular=topology is Topology.CIRCULAR)
            if matches:
                hits.append(self._hit(row, matches=tuple(matches)))
                if len(hits) >= limit:
                    break
        return hits

    def _connect(self) -> sqlite3.Connection:
        """The database, built anew if it is missing, broken or of an older version."""
        try:
            self.database.parent.mkdir(parents=True, exist_ok=True)
            connection = self._open()
            try:
                if self._version(connection) == FORMAT_VERSION:
                    return connection
            except sqlite3.DatabaseError:
                pass  # not a database, or one that cannot be read: build it again
            connection.close()
            self.database.unlink(missing_ok=True)
            connection = self._open()
        except (OSError, sqlite3.Error) as exc:
            raise FolderIndexError(
                Message("index.no_database", file=str(self.database), reason=str(exc))
            ) from exc
        try:
            for statement in _SCHEMA:
                connection.execute(statement)
        except sqlite3.OperationalError as exc:
            connection.close()
            raise FolderIndexError(Message("index.no_full_text", reason=str(exc))) from exc
        connection.execute("INSERT INTO meta(key, value) VALUES ('version', ?)", (FORMAT_VERSION,))
        connection.commit()
        return connection

    def _open(self) -> sqlite3.Connection:
        connection = sqlite3.connect(self.database)
        connection.row_factory = sqlite3.Row
        return connection

    @staticmethod
    def _version(connection: sqlite3.Connection) -> str | None:
        """The format version of the database; raises if there is no index in it."""
        row = connection.execute("SELECT value FROM meta WHERE key = 'version'").fetchone()
        return row["value"] if row else None

    @staticmethod
    def _unreadable(path: Path, reason: str) -> Message:
        return Message("index.file_unreadable", file=path.name, reason=reason)

    def _clear(self) -> None:
        """Everything the index holds, but not what meta says about the index itself."""
        for table in ("files", "records", "search"):
            self._connection.execute(f"DELETE FROM {table}")

    def _forget(self, name: str) -> None:
        self._connection.execute(
            "DELETE FROM search WHERE rowid IN (SELECT id FROM records WHERE path = ?)", (name,)
        )
        self._connection.execute("DELETE FROM records WHERE path = ?", (name,))
        self._connection.execute("DELETE FROM files WHERE path = ?", (name,))

    def _store(
        self, name: str, mtime_ns: int, size: int, records: tuple[SequenceRecord, ...]
    ) -> None:
        self._forget(name)
        self._connection.execute(
            "INSERT INTO files(path, mtime_ns, size) VALUES (?, ?, ?)", (name, mtime_ns, size)
        )
        for number, record in enumerate(records):
            cursor = self._connection.execute(
                f"INSERT INTO records({_FACT_COLUMNS}, sequence) VALUES (?, ?, ?, ?, ?, ?, ?)",
                (
                    name,
                    number,
                    record.name,
                    record.description,
                    len(record),
                    record.topology.value,
                    record.sequence,
                ),
            )
            self._connection.execute(
                "INSERT INTO search(rowid, file, name, description, features) "
                "VALUES (?, ?, ?, ?, ?)",
                (
                    cursor.lastrowid,
                    name,
                    record.name,
                    record.description,
                    _feature_text(record),
                ),
            )

    def _hit(self, row: sqlite3.Row, **extra: object) -> IndexHit:
        folder = self.folder or Path()
        return IndexHit(
            path=folder / row["path"],
            record_index=row["record_index"],
            name=row["name"],
            description=row["description"],
            length=row["length"],
            topology=Topology(row["topology"]),
            **extra,  # type: ignore[arg-type]
        )

    @staticmethod
    def _full_text_query(query: str) -> str:
        """``query`` as FTS5 syntax: every word a prefix to look for, nothing else.

        What users type is not a query language. A quotation mark or an ``AND`` would
        either break the query or search for something else than it says.
        """
        return " ".join(f'"{word}"*' for word in _WORD.findall(query))


def _feature_text(record: SequenceRecord) -> str:
    """The names and types of the features, each once, in the order they appear."""
    words = (part for feature in record.features for part in (feature.label, feature.type))
    return " ".join(dict.fromkeys(words))
