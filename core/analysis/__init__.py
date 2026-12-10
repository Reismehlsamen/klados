"""Sequence analysis.

So far: pattern search and translation, guessing whether a sequence is a primer or a
sequencing read, restriction sites with enzyme data from REBASE, Dam/Dcm methylation,
the virtual digest with size ladders for the gel, ORFs, GC content and molecular weight,
and the primer tools: Tm, hairpins and dimers, binding sites and PCR primer design, checked
on the whole template (``primer_check``, ``primer_plan``), and sequencing primers along a
construct (``sequencing_primers``). The submodules ``orf``, ``composition``,
``methylation``, ``primer`` and the primer planning modules are imported directly;
``primer`` is the only module that uses primer3.
"""

from core.analysis.classify import Classification, RecordKind, classify
from core.analysis.digest import Digest, Fragment, cut_into_fragments, digest, standard_lanes
from core.analysis.enzyme_sets import (
    EnzymeSet,
    EnzymeSetError,
    read_enzyme_sets,
    resolve_set,
    write_enzyme_sets,
)
from core.analysis.ladder import (
    Ladder,
    LadderDefaults,
    LadderError,
    parse_sizes,
    read_ladders,
    standard_ladders,
    write_ladders,
)
from core.analysis.restriction import (
    Cut,
    CutFilter,
    CutSite,
    CutSiteSearch,
    EndKind,
    Enzyme,
    EnzymeDatabase,
    EnzymeDataError,
    cut_counts,
    filter_cuts,
    find_cut_sites,
    one_per_specificity,
    rebase_enzymes,
    select_enzymes,
)
from core.analysis.search import Match, find_matches
from core.analysis.translation import FRAMES, FrameTranslation, translate, translate_frame

__all__ = [
    "FRAMES",
    "Classification",
    "Cut",
    "CutFilter",
    "CutSite",
    "CutSiteSearch",
    "Digest",
    "EndKind",
    "Enzyme",
    "EnzymeDataError",
    "EnzymeDatabase",
    "EnzymeSet",
    "EnzymeSetError",
    "Fragment",
    "FrameTranslation",
    "Ladder",
    "LadderDefaults",
    "LadderError",
    "Match",
    "RecordKind",
    "classify",
    "cut_counts",
    "cut_into_fragments",
    "digest",
    "filter_cuts",
    "find_cut_sites",
    "find_matches",
    "one_per_specificity",
    "parse_sizes",
    "read_enzyme_sets",
    "read_ladders",
    "rebase_enzymes",
    "resolve_set",
    "select_enzymes",
    "standard_ladders",
    "standard_lanes",
    "translate",
    "translate_frame",
    "write_enzyme_sets",
    "write_ladders",
]
