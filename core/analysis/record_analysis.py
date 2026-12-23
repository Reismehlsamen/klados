"""Everything the views show about one record besides the record itself: cut sites,
the enzymes that pass the cut filter, ORFs and the lanes of the virtual digest.

:func:`analyse` takes a record and :class:`AnalysisSettings` and returns a
:class:`RecordAnalysis`; both are immutable, so an analysis may be computed anywhere,
also outside the main thread. Given the analysis of the record before an edit,
:func:`analyse` redoes only what the edit or the changed settings touch: cut sites are
searched again near the change only (``CutSiteSearch``), ORFs only when the sequence or
the ORF settings changed, the reading frames of the CDS features only when the sequence or
the features changed, digests are cut from the cut sites already found.

Which records are analysed:

- Restriction enzymes cut double-stranded DNA: no cut sites and digests for RNA,
  single-stranded DNA, primers and sequencing reads (``cuts_apply``).
- ORFs are searched in plain sequences on both strands, in single-stranded molecules on
  their own strand only; primers and reads have none.
- One search serves the enzyme table and every lane: it covers the chosen enzymes and
  those of the lanes, and each takes its own enzymes from it.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from core.analysis.classify import RecordKind
from core.analysis.digest import Digest, digest_from_cuts
from core.analysis.frames import FrameProblem, check_frames
from core.analysis.orf import Orf, OrfSettings, find_orfs_and_open_frames
from core.analysis.restriction import (
    CutFilter,
    CutSite,
    CutSiteSearch,
    Enzyme,
    filter_cuts,
)
from core.model import SequenceRecord, Strand

DEFAULT_METHYLATION = frozenset({"Dam", "Dcm"})


@dataclass(frozen=True, slots=True)
class AnalysisSettings:
    """What to look for: the chosen enzymes, how often they must cut to be listed, the
    methylation of the DNA, how ORFs are searched (``None``: not at all) and the lanes
    of the digest (the enzymes of each, none for the uncut molecule)."""

    enzymes: tuple[Enzyme, ...] = ()
    cut_filter: CutFilter = CutFilter.UNIQUE
    methylation: frozenset[str] = DEFAULT_METHYLATION
    orfs: OrfSettings | None = field(default_factory=OrfSettings)
    lanes: tuple[tuple[Enzyme, ...], ...] = ()

    def __post_init__(self) -> None:
        object.__setattr__(self, "enzymes", tuple(self.enzymes))
        object.__setattr__(self, "methylation", frozenset(self.methylation))
        object.__setattr__(self, "lanes", tuple(tuple(lane) for lane in self.lanes))

    @property
    def searched_enzymes(self) -> tuple[Enzyme, ...]:
        """The chosen enzymes and those of the lanes, each once."""
        names = {enzyme.name for enzyme in self.enzymes}
        extra = {}
        for lane in self.lanes:
            for enzyme in lane:
                if enzyme.name not in names:
                    extra.setdefault(enzyme.name, enzyme)
        return (*self.enzymes, *extra.values())


@dataclass(frozen=True, slots=True)
class RecordAnalysis:
    """The analysis of one record under some settings; see the module docstring.

    ``cut_sites`` are all cuts of the chosen enzymes, blocked ones included; ``listed``
    the enzymes that pass the cut filter with how often they cut, and ``shown_cuts``
    their cuts. ``open_frames`` names the frames of a circle without any stop codon,
    which therefore have no ORF (numbered as ``core.analysis.translation.FRAMES``).
    ``frame_problems`` are the CDS features that no longer read in frame.
    """

    record: SequenceRecord | None
    kind: RecordKind
    settings: AnalysisSettings
    search: CutSiteSearch | None = None
    cut_sites: tuple[CutSite, ...] = ()
    listed: tuple[tuple[Enzyme, int], ...] = ()
    shown_cuts: tuple[CutSite, ...] = ()
    orfs: tuple[Orf, ...] = ()
    open_frames: tuple[int, ...] = ()
    digests: tuple[Digest, ...] = ()
    frame_problems: tuple[FrameProblem, ...] = ()

    @property
    def cuts_apply(self) -> bool:
        return cuts_apply(self.record, self.kind)


def cuts_apply(record: SequenceRecord | None, kind: RecordKind) -> bool:
    """Whether restriction enzymes cut this record: double-stranded plain sequence."""
    return record is not None and not record.is_single_stranded and kind is RecordKind.SEQUENCE


def analyse(
    record: SequenceRecord | None,
    kind: RecordKind,
    settings: AnalysisSettings,
    previous: RecordAnalysis | None = None,
) -> RecordAnalysis:
    """Analyse a record, reusing from ``previous`` what is still valid.

    ``previous`` may belong to any record and settings: what does not fit is computed
    anew, so passing the analysis of another record is merely slower, never wrong.
    """
    if record is None:
        return RecordAnalysis(None, kind, settings)

    search = _search(record, kind, settings, previous)
    cut_sites: tuple[CutSite, ...] = ()
    listed: tuple[tuple[Enzyme, int], ...] = ()
    shown: tuple[CutSite, ...] = ()
    digests: tuple[Digest, ...] = ()
    if search is not None:
        if (
            previous is not None
            and previous.search is search
            and previous.settings.enzymes == (settings.enzymes)
        ):
            cut_sites = previous.cut_sites
        elif len(settings.searched_enzymes) == len(settings.enzymes):
            cut_sites = search.cuts
        else:
            chosen = {enzyme.name for enzyme in settings.enzymes}
            cut_sites = tuple(cut for cut in search.cuts if cut.enzyme.name in chosen)
        if (
            previous is not None
            and previous.cut_sites is cut_sites
            and previous.settings.cut_filter is settings.cut_filter
        ):
            listed, shown = previous.listed, previous.shown_cuts
        else:
            found = filter_cuts(settings.enzymes, cut_sites, settings.cut_filter)
            listed, shown = tuple(found[0]), tuple(found[1])
        if (
            previous is not None
            and previous.search is search
            and (previous.settings.lanes == settings.lanes)
        ):
            digests = previous.digests
        else:
            digests = tuple(
                digest_from_cuts(len(record), lane, search.cuts, circular=record.is_circular)
                for lane in settings.lanes
            )

    orfs, open_frames = _orfs(record, kind, settings, previous)
    return RecordAnalysis(
        record,
        kind,
        settings,
        search,
        cut_sites,
        listed,
        shown,
        orfs,
        open_frames,
        digests,
        _frame_problems(record, previous),
    )


def _search(
    record: SequenceRecord,
    kind: RecordKind,
    settings: AnalysisSettings,
    previous: RecordAnalysis | None,
) -> CutSiteSearch | None:
    if not cuts_apply(record, kind):
        return None
    enzymes = settings.searched_enzymes
    old = previous.search if previous is not None else None
    if (
        old is not None
        and old.enzymes == enzymes
        and old.methylation == settings.methylation
        and old.circular == record.is_circular
    ):
        return old.for_sequence(record.sequence)
    return CutSiteSearch.run(
        record.sequence, enzymes, circular=record.is_circular, methylation=settings.methylation
    )


def _orfs(
    record: SequenceRecord,
    kind: RecordKind,
    settings: AnalysisSettings,
    previous: RecordAnalysis | None,
) -> tuple[tuple[Orf, ...], tuple[int, ...]]:
    if kind is not RecordKind.SEQUENCE or settings.orfs is None:
        return (), ()
    if (
        previous is not None
        and previous.record is not None
        and previous.kind is kind
        and previous.settings.orfs == settings.orfs
        and previous.record.sequence == record.sequence
        and previous.record.topology is record.topology
        and previous.record.is_single_stranded == record.is_single_stranded
    ):
        return previous.orfs, previous.open_frames
    return find_record_orfs(record, settings.orfs)


def _frame_problems(
    record: SequenceRecord, previous: RecordAnalysis | None
) -> tuple[FrameProblem, ...]:
    if (
        previous is not None
        and previous.record is not None
        and previous.record.sequence == record.sequence
        and previous.record.features == record.features
        and previous.record.topology is record.topology
    ):
        return previous.frame_problems
    return check_frames(record)


def find_record_orfs(
    record: SequenceRecord, orf_settings: OrfSettings
) -> tuple[tuple[Orf, ...], tuple[int, ...]]:
    """The ORFs of a plain sequence and the frames of a circle without a stop codon;
    a single-stranded molecule only on its own strand."""
    orfs, open_frames = find_orfs_and_open_frames(
        record.sequence,
        record.is_circular,
        table=orf_settings.table,
        min_codons=orf_settings.min_codons,
        starts=orf_settings.starts,
        include_open_ends=orf_settings.include_open_ends,
    )
    if record.is_single_stranded:
        orfs = tuple(orf for orf in orfs if orf.strand is Strand.FORWARD)
        open_frames = tuple(frame for frame in open_frames if frame > 0)
    return orfs, open_frames
