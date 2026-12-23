"""The user's settings, kept between sessions.

They live in an INI file in the per-user configuration folder, on Windows
``%APPDATA%\\Klados\\Klados.ini``. An INI file rather than the registry, so that it can be
read, copied and deleted like any other file.

A value that makes no sense, for example after the file was edited by hand, never stops
the program: the default applies instead.
"""

from __future__ import annotations

import math
from dataclasses import replace

from PySide6.QtCore import QByteArray, QSettings, QSize
from PySide6.QtWidgets import QDialog

from core.analysis import LadderDefaults, LadderError
from core.analysis.orf import (
    MIN_CODONS_FLOOR,
    START_MODES,
    OrfSettings,
)
from core.analysis.primer import BindingRules, DesignSettings
from core.analysis.sequencing_primers import WalkSettings
from core.cloning.assembly import DEFAULT_OVERLAP, MAX_OVERLAP, MIN_OVERLAP
from gui.appinfo import APP_NAME
from gui.enzymes import DEFAULT_NAME_SUPPLIER

# What a gel loads until the user says otherwise: the two ladders most labs have.
DEFAULT_LADDERS = LadderDefaults(
    small="NEB 100 bp DNA Ladder", large="NEB 1 kb DNA Ladder", boundary=1000
)
_SMALL_LADDER_KEY = "ladders/for_short_fragments"
_LARGE_LADDER_KEY = "ladders/for_long_fragments"
_LADDER_BOUNDARY_KEY = "ladders/short_below_bp"


def settings() -> QSettings:
    return QSettings(QSettings.Format.IniFormat, QSettings.Scope.UserScope, APP_NAME, APP_NAME)


def remember_size(dialog: QDialog) -> None:
    """Show a size grip on ``dialog`` and open it at the size its kind had when last
    closed (within the screen); call after its own ``resize``."""
    dialog.setSizeGripEnabled(True)
    key = f"dialog_sizes/{type(dialog).__name__}"
    size = settings().value(key)
    if isinstance(size, QSize) and size.isValid():
        screen = dialog.screen()
        dialog.resize(size.boundedTo(screen.availableSize()) if screen else size)
    dialog.finished.connect(lambda _result: settings().setValue(key, dialog.size()))


def ladder_defaults() -> LadderDefaults:
    """Which ladders a gel shows by default, by the size of the fragments on it.

    A ladder saved as an empty name means that none is wanted.
    """
    store = settings()
    small = str(store.value(_SMALL_LADDER_KEY, DEFAULT_LADDERS.small or ""))
    large = str(store.value(_LARGE_LADDER_KEY, DEFAULT_LADDERS.large or ""))
    try:
        boundary = int(store.value(_LADDER_BOUNDARY_KEY, DEFAULT_LADDERS.boundary))
        return LadderDefaults(small or None, large or None, boundary)
    except (TypeError, ValueError, LadderError):
        return LadderDefaults(small or None, large or None, DEFAULT_LADDERS.boundary)


def save_ladder_defaults(defaults: LadderDefaults) -> None:
    store = settings()
    store.setValue(_SMALL_LADDER_KEY, defaults.small or "")
    store.setValue(_LARGE_LADDER_KEY, defaults.large or "")
    store.setValue(_LADDER_BOUNDARY_KEY, defaults.boundary)


ORF_TABLES = (1, 11)  # standard code, and bacteria and plastids
_ORFS_SHOWN_KEY = "orfs/shown"
_ORF_MIN_CODONS_KEY = "orfs/min_codons"
_ORF_STARTS_KEY = "orfs/start_codons"
_ORF_TABLE_KEY = "orfs/genetic_code"
_ORF_OPEN_ENDS_KEY = "orfs/include_open_ends"


def orfs_shown() -> bool:
    return _flag(settings().value(_ORFS_SHOWN_KEY, False))


def save_orfs_shown(shown: bool) -> None:
    settings().setValue(_ORFS_SHOWN_KEY, bool(shown))


def orf_settings() -> OrfSettings:
    """The ORF settings; each value that makes no sense falls back to its default."""
    store = settings()
    default = OrfSettings()
    try:
        min_codons = int(store.value(_ORF_MIN_CODONS_KEY, default.min_codons))
    except (TypeError, ValueError):
        min_codons = default.min_codons
    if not MIN_CODONS_FLOOR <= min_codons <= 100_000:
        min_codons = default.min_codons
    starts = str(store.value(_ORF_STARTS_KEY, default.starts))
    if starts not in START_MODES:
        starts = default.starts
    try:
        table = int(store.value(_ORF_TABLE_KEY, default.table))
    except (TypeError, ValueError):
        table = default.table
    if table not in ORF_TABLES:
        table = default.table
    open_ends = _flag(store.value(_ORF_OPEN_ENDS_KEY, default.include_open_ends))
    return OrfSettings(min_codons, starts, table, open_ends)


def save_orf_settings(orf: OrfSettings) -> None:
    store = settings()
    store.setValue(_ORF_MIN_CODONS_KEY, orf.min_codons)
    store.setValue(_ORF_STARTS_KEY, orf.starts)
    store.setValue(_ORF_TABLE_KEY, orf.table)
    store.setValue(_ORF_OPEN_ENDS_KEY, orf.include_open_ends)


def _flag(value: object) -> bool:
    """A yes/no value as QSettings returns it from an INI file: a bool or a string."""
    if isinstance(value, str):
        return value.strip().lower() in ("true", "1", "yes")
    return bool(value)


# Which methylation the DNA carries. Most plasmids come from Dam+ Dcm+ E. coli strains.
METHYLATION_CHOICES = (
    frozenset({"Dam", "Dcm"}),
    frozenset({"Dam"}),
    frozenset({"Dcm"}),
    frozenset(),
)
DEFAULT_METHYLATION = frozenset({"Dam", "Dcm"})
_METHYLATION_KEY = "enzymes/methylation"


def methylation() -> frozenset[str]:
    """The methylases assumed to have modified the DNA, Dam and Dcm by default."""
    value = settings().value(_METHYLATION_KEY, None)
    if value is None:
        return DEFAULT_METHYLATION
    names = frozenset(part.strip() for part in str(value).split(",") if part.strip())
    return names if names in METHYLATION_CHOICES else DEFAULT_METHYLATION


def save_methylation(methylases: frozenset[str]) -> None:
    settings().setValue(_METHYLATION_KEY, ",".join(sorted(methylases)))


_LANGUAGE_KEY = "general/language"


def language() -> str:
    """``"system"`` (the default), ``"de"`` or ``"en"``; takes effect at the next start."""
    value = str(settings().value(_LANGUAGE_KEY, "system"))
    return value if value in ("de", "en") else "system"


def set_language(value: str) -> None:
    settings().setValue(_LANGUAGE_KEY, value)


_NAME_SUPPLIER_KEY = "enzymes/names_as_sold_by"


def name_supplier() -> str:
    """REBASE code of the supplier whose names isoschizomers get, New England Biolabs by
    default. An unknown code is passed on; ``EnzymeSets`` then uses the prototype names."""
    return str(settings().value(_NAME_SUPPLIER_KEY, DEFAULT_NAME_SUPPLIER))


def save_name_supplier(code: str) -> None:
    settings().setValue(_NAME_SUPPLIER_KEY, code)


# Primers: the polymerase profile whose buffer and annealing rule apply, and when a
# primer binds.
_POLYMERASE_KEY = "primers/polymerase_profile"
DEFAULT_POLYMERASE = "GoTaq Master Mix"
_BINDING_RULE_KEYS = {
    "three_prime_matches": "primers/three_prime_matches",
    "min_annealed": "primers/min_annealed",
    "max_mismatches": "primers/max_mismatches",
}
_PRIMER_SITES_SHOWN_KEY = "primers/shown"


def polymerase_profile_name() -> str:
    """The name of the profile in use, GoTaq Master Mix by default; the caller
    falls back to the default if no profile has that name any more."""
    return str(settings().value(_POLYMERASE_KEY, DEFAULT_POLYMERASE))


def save_polymerase_profile_name(name: str) -> None:
    settings().setValue(_POLYMERASE_KEY, name)


def binding_rules() -> BindingRules:
    """When a primer counts as binding; the defaults if the file has none or nonsense."""
    store = settings()
    default = BindingRules()
    try:
        values = {
            name: int(store.value(key, getattr(default, name)))
            for name, key in _BINDING_RULE_KEYS.items()
        }
        return BindingRules(**values)
    except (TypeError, ValueError):
        return default


def save_binding_rules(rules: BindingRules) -> None:
    store = settings()
    for name, key in _BINDING_RULE_KEYS.items():
        store.setValue(key, getattr(rules, name))


def primer_sites_shown() -> bool:
    return _flag(settings().value(_PRIMER_SITES_SHOWN_KEY, True))


def save_primer_sites_shown(shown: bool) -> None:
    settings().setValue(_PRIMER_SITES_SHOWN_KEY, bool(shown))


# What the primer planning dialogs remember: how to design (lengths, Tm, flank), how to walk,
# the overlap and the extra bases. What a run chose, such as regions, enzymes, the vector or
# the change to make, belongs to one record and is not kept.
_DESIGN_FIELDS: tuple[tuple[str, type], ...] = (
    ("min_length", int),
    ("opt_length", int),
    ("max_length", int),
    ("min_tm", float),
    ("opt_tm", float),
    ("max_tm", float),
    ("flank", int),
)


def design_settings(group: str, default: DesignSettings | None = None) -> DesignSettings:
    """What primer3 aims for in one dialog (``group`` names it); ``default`` for a value
    that is missing, and for all of them if together they make no sense or one of them is
    not a finite number (``nan`` or ``inf`` typed into the file)."""
    default = default or DesignSettings()
    store = settings()
    try:
        values = {
            name: kind(store.value(f"primer_planning/{group}/{name}", getattr(default, name)))
            for name, kind in _DESIGN_FIELDS
        }
        if not all(math.isfinite(value) for value in values.values()):
            return default
        return replace(default, **values)
    except (TypeError, ValueError, OverflowError):  # OverflowError: isfinite on a huge int
        return default


def save_design_settings(group: str, value: DesignSettings) -> None:
    store = settings()
    for name, _ in _DESIGN_FIELDS:
        store.setValue(f"primer_planning/{group}/{name}", getattr(value, name))


_BATCH_GROUP = "batch"
_BATCH_EXACT_KEY = "primer_planning/batch/exact_ends"
_WALK_GROUP = "sequencing"
_WALK_FIELDS = ("min_spacing", "max_spacing", "skip", "read_length", "overlap")
# Forward and reverse reads share a region and overlap by this much (see WalkSettings).
DEFAULT_WALK_SETTINGS = WalkSettings(overlap=100)
_WALK_USE_LIST_KEY = "primer_planning/sequencing/use_primer_list"
_CLONING_GROUP = "cloning"
_OVERLAP_KEY = "primer_planning/cloning/overlap"
_EXTRA_BASES_KEYS = (
    "primer_planning/cloning/forward_extra_bases",
    "primer_planning/cloning/reverse_extra_bases",
)
DEFAULT_EXTRA_BASES = 6
MAX_EXTRA_BASES = 20


def batch_design_settings() -> tuple[DesignSettings, bool]:
    """The settings of the batch dialog, one pair per region, and whether its primers
    start exactly at the ends of the region."""
    exact = _flag(settings().value(_BATCH_EXACT_KEY, False))
    return design_settings(_BATCH_GROUP, DesignSettings(pairs=1)), exact


def save_batch_design_settings(value: DesignSettings, exact_ends: bool) -> None:
    save_design_settings(_BATCH_GROUP, value)
    settings().setValue(_BATCH_EXACT_KEY, bool(exact_ends))


def walk_settings() -> WalkSettings:
    """How sequencing primers are walked along a construct; the defaults if the file has
    none or values that contradict each other."""
    default = DEFAULT_WALK_SETTINGS
    store = settings()
    design = design_settings(_WALK_GROUP, default.design)
    try:
        values = {
            name: int(store.value(f"primer_planning/{_WALK_GROUP}/{name}", getattr(default, name)))
            for name in _WALK_FIELDS
        }
        flags = {
            name: _flag(
                store.value(f"primer_planning/{_WALK_GROUP}/{name}", getattr(default, name))
            )
            for name in ("forward", "reverse")
        }
        return WalkSettings(**values, **flags, design=design)
    except (TypeError, ValueError):
        return replace(default, design=design)


def save_walk_settings(value: WalkSettings) -> None:
    store = settings()
    for name in (*_WALK_FIELDS, "forward", "reverse"):
        store.setValue(f"primer_planning/{_WALK_GROUP}/{name}", getattr(value, name))
    save_design_settings(_WALK_GROUP, value.design)


def walk_uses_primer_list() -> bool:
    """Whether sequencing primers are taken from the primer list first."""
    return _flag(settings().value(_WALK_USE_LIST_KEY, True))


def save_walk_uses_primer_list(use: bool) -> None:
    settings().setValue(_WALK_USE_LIST_KEY, bool(use))


def cloning_design_settings() -> DesignSettings:
    """What primer3 aims for in the three cloning primer dialogs, which share it."""
    return design_settings(_CLONING_GROUP)


def save_cloning_design_settings(value: DesignSettings) -> None:
    save_design_settings(_CLONING_GROUP, value)


def assembly_overlap() -> int:
    try:
        overlap = int(settings().value(_OVERLAP_KEY, DEFAULT_OVERLAP))
    except (TypeError, ValueError):
        return DEFAULT_OVERLAP
    return overlap if MIN_OVERLAP <= overlap <= MAX_OVERLAP else DEFAULT_OVERLAP


def save_assembly_overlap(overlap: int) -> None:
    settings().setValue(_OVERLAP_KEY, overlap)


def restriction_extra_bases() -> tuple[int, int]:
    """Protective bases in front of the enzyme site: forward end, reverse end."""
    store = settings()
    result = []
    for key in _EXTRA_BASES_KEYS:
        try:
            value = int(store.value(key, DEFAULT_EXTRA_BASES))
        except (TypeError, ValueError):
            value = DEFAULT_EXTRA_BASES
        result.append(value if 0 <= value <= MAX_EXTRA_BASES else DEFAULT_EXTRA_BASES)
    return result[0], result[1]


def save_restriction_extra_bases(forward: int, reverse: int) -> None:
    store = settings()
    store.setValue(_EXTRA_BASES_KEYS[0], forward)
    store.setValue(_EXTRA_BASES_KEYS[1], reverse)


# Where the main window was last closed, as Qt saves it; none before the first close.
_WINDOW_GEOMETRY_KEY = "window/geometry"


def window_geometry() -> QByteArray | None:
    value = settings().value(_WINDOW_GEOMETRY_KEY)
    return value if isinstance(value, QByteArray) and not value.isEmpty() else None


def save_window_geometry(geometry: QByteArray) -> None:
    settings().setValue(_WINDOW_GEOMETRY_KEY, geometry)


_MAFFT_KEY = "alignment/mafft"


def mafft_path() -> str:
    """The MAFFT the user chose (a program or the folder of the Windows package); empty
    for the one that comes with Klados or is on the search path."""
    return str(settings().value(_MAFFT_KEY, "") or "")


def save_mafft_path(path: str) -> None:
    settings().setValue(_MAFFT_KEY, path)


_MAP_STYLE_KEY = "maps/editor_style"
_MAP_DETAILS_KEY = "maps/editor_details_shown"
_MAP_LINES_KEY = "maps/editor_lines_shown"


def map_style() -> str:
    """The style a new map editor starts with; "" for none."""
    return str(settings().value(_MAP_STYLE_KEY, ""))


def save_map_style(name: str) -> None:
    settings().setValue(_MAP_STYLE_KEY, name)


def map_details_shown() -> bool:
    """Whether the map editor shows size, font and layout."""
    return _flag(settings().value(_MAP_DETAILS_KEY, False))


def save_map_details_shown(shown: bool) -> None:
    settings().setValue(_MAP_DETAILS_KEY, bool(shown))


def map_lines_shown() -> bool:
    """Whether the map editor shows outline and leader of a feature."""
    return _flag(settings().value(_MAP_LINES_KEY, False))


def save_map_lines_shown(shown: bool) -> None:
    settings().setValue(_MAP_LINES_KEY, bool(shown))


_UPDATE_CHECK_KEY = "updates/check_at_start"
_UPDATE_INSTALL_KEY = "updates/install"
_UPDATE_LAST_CHECK_KEY = "updates/last_check"
_UPDATE_LAST_VERSION_KEY = "updates/last_version"
# Ask before installing an update, or install it when Klados closes.
UPDATE_INSTALL_MODES = ("ask", "on_exit")


def update_settings() -> tuple[bool, str]:
    """Whether Klados checks for updates at start, and the install mode."""
    store = settings()
    mode = str(store.value(_UPDATE_INSTALL_KEY, "ask"))
    check = _flag(store.value(_UPDATE_CHECK_KEY, True))
    return check, mode if mode in UPDATE_INSTALL_MODES else "ask"


def save_update_settings(check_at_start: bool, mode: str) -> None:
    store = settings()
    store.setValue(_UPDATE_CHECK_KEY, bool(check_at_start))
    store.setValue(_UPDATE_INSTALL_KEY, mode)


def last_update_check() -> str:
    """The day of the last check at start, ISO, or ``""``."""
    return str(settings().value(_UPDATE_LAST_CHECK_KEY, ""))


def save_last_update_check(day: str) -> None:
    settings().setValue(_UPDATE_LAST_CHECK_KEY, day)


def last_started_version() -> str:
    """The version that ran at the last start, or ``""``."""
    return str(settings().value(_UPDATE_LAST_VERSION_KEY, ""))


def save_last_started_version(version: str) -> None:
    settings().setValue(_UPDATE_LAST_VERSION_KEY, version)
