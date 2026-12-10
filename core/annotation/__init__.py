"""Annotating sequences from feature libraries.

A feature library is a collection of known elements (resistance genes, origins,
promoters, tags ...). ``detect_features`` finds them in a sequence; the user decides
which hits become features. The program ships one library built from public GenBank
records (``standard_library``); users keep their own in a folder (``LibraryFolder``).
"""

from core.annotation.detect import (
    DEFAULT_MIN_COVERAGE,
    DEFAULT_MIN_IDENTITY,
    LOWEST_MIN_IDENTITY,
    Detection,
    annotate,
    detect_features,
)
from core.annotation.folder import LibraryFolder, StoredLibrary
from core.annotation.library import (
    MIN_ENTRY_LENGTH,
    STANDARD_LIBRARY_NAME,
    FeatureLibrary,
    LibraryEntry,
    LibraryError,
    entries_from_records,
    entry_from_feature,
    read_library,
    standard_library,
    write_library,
)

__all__ = [
    "DEFAULT_MIN_COVERAGE",
    "DEFAULT_MIN_IDENTITY",
    "LOWEST_MIN_IDENTITY",
    "MIN_ENTRY_LENGTH",
    "STANDARD_LIBRARY_NAME",
    "Detection",
    "FeatureLibrary",
    "LibraryEntry",
    "LibraryError",
    "LibraryFolder",
    "StoredLibrary",
    "annotate",
    "detect_features",
    "entries_from_records",
    "entry_from_feature",
    "read_library",
    "standard_library",
    "write_library",
]
