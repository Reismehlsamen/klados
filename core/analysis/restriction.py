"""Restriction enzymes: where they cut a sequence and what ends they leave.

The enzymes come from REBASE (http://rebase.neb.com). ``tools/build_enzyme_data.py``
turns the REBASE files for EMBOSS into ``core/analysis/data/enzymes.json``; only enzymes
whose cut positions are known are kept.

How a cut is described: two positions between bases, counted from the first base of
the recognition site as written 5'->3' on the top strand. ``top`` is where the strand
that carries the site is cut, ``bottom`` where the complementary strand is cut, in the
same coordinates. So EcoRI (G^AATT_C) cuts at (1, 5), KpnI (G_GTAC^C) at (5, 1), BsaI
(GGTCTC(1/5)) at (7, 11), and BaeI, which cuts on both sides of its site, at (-10, -15)
and (23, 18). When the site is found on the bottom strand the cut is mirrored. The
convention is the one of Biopython (``fst5``, and ``fst3`` counted from the site's end).

Which cuts are reported:

- The recognition site lies entirely in the sequence; on a circular sequence it may run
  across the origin.
- On a linear sequence a cut counts only if both strands are cut inside the molecule. A
  site near an end whose cut would fall beyond that end is not reported.
- Two sites that lead to the very same cut (possible for sites that overlap their own
  reverse complement) count as one cut.
- Bases are compared as in the search (``core.analysis.search``): ``N`` in a site matches
  any base, ``N`` in the sequence only ``N``. Unknown bases never make a site.
- Methylation is taken into account only when asked for (``methylation={"Dam", "Dcm"}``,
  or an empty set for DNA without any). The rules are in ``core.analysis.methylation``:
  a site that Dam or Dcm methylation blocks according to REBASE is still reported, but
  marked as blocked (:attr:`CutSite.methylation`), and :func:`cut_counts` leaves it out.
  DpnI, which cuts only Dam-methylated DNA, is blocked when Dam is off. Without the
  argument every site is reported as if methylation did not matter, as before; REBASE
  also lists enzymes that cut only methylated DNA (DpnI, MspJI, LpnPI, GlaI, ...), and
  they are then reported like any other enzyme. Their sites are short, so the built-in
  selections with at least six specific bases leave them out.
"""

from __future__ import annotations

import enum
import json
import math
import re
from bisect import insort
from collections import Counter
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field, replace
from functools import cache, cached_property
from importlib import resources

from core.analysis.methylation import (
    NOT_AFFECTED,
    SequenceMethylation,
    SiteMethylation,
    methylases_from,
)
from core.analysis.search import MATCHED_BY
from core.model.alphabet import normalize_nucleotides, reverse_complement
from core.model.location import Location, Segment, Strand

FORMAT_TAG = "klados-enzymes"
FORMAT_VERSION = 1


class EnzymeDataError(ValueError):
    """The enzyme data are not valid."""


class EndKind(enum.Enum):
    """The ends a cut leaves."""

    BLUNT = "blunt"
    FIVE_PRIME = "5'"  # the 5' end of a strand protrudes
    THREE_PRIME = "3'"


@dataclass(frozen=True, slots=True)
class Cut:
    """One double-strand cut, relative to the start of the recognition site."""

    top: int
    bottom: int

    @property
    def end_kind(self) -> EndKind:
        if self.top == self.bottom:
            return EndKind.BLUNT
        return EndKind.FIVE_PRIME if self.top < self.bottom else EndKind.THREE_PRIME

    @property
    def overhang(self) -> int:
        """Number of unpaired bases at each new end."""
        return abs(self.bottom - self.top)


@dataclass(frozen=True, slots=True)
class Enzyme:
    """A restriction enzyme: its recognition site and where it cuts.

    ``suppliers`` holds the REBASE supplier codes (see :attr:`EnzymeDatabase.suppliers`);
    an enzyme without suppliers cannot be bought. ``prototype`` marks the enzyme REBASE
    names as the first one found with its recognition site.
    """

    name: str
    site: str
    cuts: tuple[Cut, ...]
    suppliers: str = ""
    organism: str = ""
    prototype: bool = False

    def __post_init__(self) -> None:
        if not self.name.strip():
            raise EnzymeDataError("an enzyme needs a name")
        try:
            site = normalize_nucleotides(self.site).replace("U", "T")
        except ValueError as exc:
            raise EnzymeDataError(f"{self.name}: {exc}") from exc
        if not site:
            raise EnzymeDataError(f"{self.name}: the recognition site is empty")
        cuts = tuple(self.cuts)
        if len(cuts) not in (1, 2):
            raise EnzymeDataError(f"{self.name}: an enzyme cuts once or twice, not {len(cuts)}")
        object.__setattr__(self, "site", site)
        object.__setattr__(self, "cuts", cuts)

    def __hash__(self) -> int:
        # Names are unique within the enzyme data; hashing every field is slow, and
        # cut sites are counted per enzyme by the ten thousand.
        return hash(self.name)

    @property
    def is_palindromic(self) -> bool:
        """True if the site reads the same on both strands."""
        return self.site == reverse_complement(self.site)

    @property
    def is_commercial(self) -> bool:
        return bool(self.suppliers)

    @property
    def specific_bases(self) -> int:
        """Bases of the site that are not ``N``: 6 for EcoRI and for BglI (GCCNNNNNGGC)."""
        return sum(base != "N" for base in self.site)

    @property
    def end_kind(self) -> EndKind:
        return self.cuts[0].end_kind

    @property
    def overhang(self) -> int:
        return self.cuts[0].overhang

    @property
    def notation(self) -> str:
        """The site with its cuts, as REBASE writes it.

        Cuts within the site are marked ``^`` (top strand) and ``_`` (bottom strand):
        ``G^AATT_C``, ``CCC^GGG``. Cuts beyond the site are written as distances in
        brackets: ``GGTCTC(1/5)``, ``(10/15)ACNNNNGTAYC(12/7)``.
        """
        length = len(self.site)
        if all(0 <= p <= length for cut in self.cuts for p in (cut.top, cut.bottom)):
            marks = {}
            for cut in self.cuts:
                marks.setdefault(cut.top, []).append("^")
                if cut.bottom != cut.top:
                    marks.setdefault(cut.bottom, []).append("_")
            return "".join(
                "".join(marks.get(i, ())) + (self.site[i] if i < length else "")
                for i in range(length + 1)
            )
        before = after = ""
        for cut in self.cuts:
            if cut.top <= 0 and cut.bottom <= 0:
                before = f"({-cut.top}/{-cut.bottom})"
            else:
                after = f"({cut.top - length}/{cut.bottom - length})"
        return f"{before}{self.site}{after}"


@dataclass(frozen=True)
class CutSite:
    """One cut of an enzyme in a sequence.

    ``top`` and ``bottom`` are positions between bases (0 = before the first base) where
    the two strands are cut; on a circular sequence they lie in ``[0, length)``.
    ``overhang`` holds the top-strand bases between the two cuts, read 5'->3'; for a
    blunt cut it is empty. ``site`` is the recognition site, on the strand it reads on;
    it is stored as its first top-strand base (``site_start``), its size and strand, and
    for a site across the origin of a circle the length of the molecule (``wraps_at``,
    0 otherwise); the :class:`Location` is made only when asked for, because a large
    construct has many thousand cut sites. An enzyme that cuts on both sides of its site
    gives two cut sites with the same ``site``.

    ``methylation`` says what Dam or Dcm methylation does to the site; it is
    :data:`~core.analysis.methylation.NOT_AFFECTED` unless methylation was asked for.
    A blocked site is not cut (:attr:`is_blocked`).
    """

    enzyme: Enzyme
    site_start: int
    site_size: int
    site_strand: Strand
    top: int
    bottom: int
    overhang: str
    end_kind: EndKind
    methylation: SiteMethylation = NOT_AFFECTED
    wraps_at: int = 0

    @cached_property
    def site(self) -> Location:
        """The recognition site; two segments if it runs across the origin."""
        start, end, length = self.site_start, self.site_start + self.site_size, self.wraps_at
        if not length:
            location = Location.simple(start, end)
        else:
            location = Location((Segment(start, length), Segment(0, end - length)))
        return location.on_strand(self.site_strand)

    @property
    def is_blocked(self) -> bool:
        """True if methylation keeps the enzyme from cutting here."""
        return self.methylation.is_blocked


# Regular expressions run in C, which keeps hundreds of enzymes on 200 kb fast.
_CLASSES = {code: "[" + "".join(sorted(matched)) + "]" for code, matched in MATCHED_BY.items()}
# Bases on either side of a site that its methylation depends on: a Dam or Dcm motif
# (at most five bases) that overlaps the site begins or ends at most four bases away.
_METHYLATION_REACH = 4


@cache
def _site_pattern(site: str) -> re.Pattern[str]:
    # A lookahead finds overlapping sites as well.
    return re.compile("(?=" + "".join(_CLASSES[code] for code in site) + ")")


def find_cut_sites(
    sequence: str,
    enzymes: Iterable[Enzyme],
    *,
    circular: bool = False,
    methylation: Iterable[str] | None = None,
) -> list[CutSite]:
    """All cuts the enzymes make in a double-stranded sequence.

    Args:
        methylation: The methylases that have modified the DNA, ``"Dam"`` and ``"Dcm"``
            (any case); an empty set for unmethylated DNA such as a PCR product. ``None``
            leaves methylation out of account altogether. Blocked sites are reported
            too, marked in :attr:`CutSite.methylation`.

    Returns:
        The cuts, ordered by the position of the top-strand cut, then by enzyme name.
    """
    return list(
        CutSiteSearch.run(sequence, enzymes, circular=circular, methylation=methylation).cuts
    )


def _sort_key(cut: CutSite) -> tuple[int, str, int]:
    # ``site.start`` without building the location: 0 for a site across the origin.
    return (cut.top, cut.enzyme.name, 0 if cut.wraps_at else cut.site_start)


def _scan(
    text: str,
    enzymes: list[Enzyme],
    *,
    circular: bool,
    methylated: SequenceMethylation | None,
    first_pass: bool = True,
) -> list[CutSite]:
    """The cut sites in ``text``, which is the whole molecule.

    With ``first_pass`` false, two sites that make the same cut are both reported; the
    caller then picks one (:func:`_one_per_cut`).
    """
    length = len(text)
    if length == 0 or not enzymes:
        return []
    longest = max(len(enzyme.site) for enzyme in enzymes)
    if circular:
        # Long enough that a site starting at any position can be read to its end.
        searched = (text * (1 + math.ceil(longest / length)))[: length + longest - 1]
    else:
        searched = text

    found = []
    append = found.append
    for enzyme in enzymes:
        seen: set[tuple[int, int]] = set()
        size = len(enzyme.site)
        if size > length:
            continue
        name = enzyme.name
        searches = [(enzyme.site, Strand.FORWARD)]
        if not enzyme.is_palindromic:
            searches.append((reverse_complement(enzyme.site), Strand.REVERSE))
        for wanted, strand in searches:
            forward = strand is Strand.FORWARD
            for match in _site_pattern(wanted).finditer(searched):
                start = match.start()
                if start >= length:
                    break
                effect = (
                    NOT_AFFECTED if methylated is None else methylated.effect(name, start, size)
                )
                for cut in enzyme.cuts:
                    if forward:
                        top, bottom = start + cut.top, start + cut.bottom
                    else:
                        top, bottom = start + size - cut.bottom, start + size - cut.top
                    if not circular and not (0 < top < length and 0 < bottom < length):
                        continue
                    # A site and an overlapping one on the other strand may cut at the
                    # same place; that is one cut.
                    key = (top % length, bottom % length)
                    if first_pass:
                        if key in seen:
                            continue
                        seen.add(key)
                    low, high = (top, bottom) if top < bottom else (bottom, top)
                    if low >= 0 and high <= length:
                        overhang = text[low:high]
                    else:
                        overhang = "".join(text[i % length] for i in range(low, high))
                    append(
                        CutSite(
                            enzyme,
                            start,
                            size,
                            strand,
                            *key,
                            overhang,
                            cut.end_kind,
                            effect,
                            length if start + size > length else 0,
                        )
                    )
    return found


def _reach(enzymes: Iterable[Enzyme]) -> int:
    """How far from the start of a site the bases lie that decide about it: the site,
    its cuts, the overhang and the methylation around it."""
    reach = 0
    for enzyme in enzymes:
        size = len(enzyme.site)
        offsets = [p for cut in enzyme.cuts for p in (cut.top, cut.bottom)]
        reach = max(reach, size + max(map(abs, offsets)) + size)
    return reach + _METHYLATION_REACH + 1


def _common_prefix(a: str, b: str, limit: int) -> int:
    """Length of the common start of ``a`` and ``b``, at most ``limit``."""
    low, high = 0, limit
    while low < high:  # a[:low] == b[:low] holds throughout
        middle = (low + high + 1) // 2
        if a[low:middle] == b[low:middle]:
            low = middle
        else:
            high = middle - 1
    return low


def _common_suffix(a: str, b: str, limit: int) -> int:
    low, high = 0, limit
    len_a, len_b = len(a), len(b)
    while low < high:
        middle = (low + high + 1) // 2
        if a[len_a - middle : len_a - low] == b[len_b - middle : len_b - low]:
            low = middle
        else:
            high = middle - 1
    return low


def _one_per_cut(cuts: list[CutSite]) -> list[CutSite]:
    """Of sites of one enzyme that make the very same cut, the one a full search keeps:
    a top-strand site before a bottom-strand one, then the one further left."""
    best: dict[tuple[str, int, int], CutSite] = {}
    for cut in cuts:
        key = (cut.enzyme.name, cut.top, cut.bottom)
        other = best.get(key)
        if other is None or _rank(cut) < _rank(other):
            best[key] = cut
    return list(best.values())


def _rank(cut: CutSite) -> tuple[bool, int]:
    return (cut.site_strand is not Strand.FORWARD, cut.site_start)


@dataclass(frozen=True)
class CutSiteSearch:
    """The cut sites of one sequence, with what is needed to find them again quickly
    after an edit (:meth:`for_sequence`).

    ``cuts`` are exactly what :func:`find_cut_sites` returns for the same arguments.
    After an edit only the sites near the changed bases are searched again; the others
    are moved by the number of bases inserted or removed. Every site depends on the bases
    within :func:`_reach` of its start, so a site further away from the change cannot
    have changed.
    """

    sequence: str
    enzymes: tuple[Enzyme, ...]
    circular: bool
    methylation: frozenset[str] | None
    cuts: tuple[CutSite, ...]

    @classmethod
    def run(
        cls,
        sequence: str,
        enzymes: Iterable[Enzyme],
        *,
        circular: bool = False,
        methylation: Iterable[str] | None = None,
    ) -> CutSiteSearch:
        """Search the whole sequence."""
        text = sequence.upper().replace("U", "T")
        enzymes = tuple(enzymes)
        methylases = None if methylation is None else methylases_from(methylation)
        methylated = (
            None
            if methylases is None or not text
            else SequenceMethylation(text, methylases, circular=circular)
        )
        cuts = _scan(text, list(enzymes), circular=circular, methylated=methylated)
        cuts.sort(key=_sort_key)
        return cls(text, enzymes, circular, methylases, tuple(cuts))

    def for_sequence(self, sequence: str, *, circular: bool | None = None) -> CutSiteSearch:
        """The same search on an edited sequence, searching only around the change.

        Falls back to a full search when the topology changes or the change is large.
        """
        circular = self.circular if circular is None else circular
        text = sequence.upper().replace("U", "T")
        if circular != self.circular or not self.enzymes:
            return self.run(text, self.enzymes, circular=circular, methylation=self.methylation)
        old = self.sequence
        if text == old:
            return self
        n_old, n_new = len(old), len(text)
        limit = min(n_old, n_new)
        prefix = _common_prefix(old, text, limit)
        suffix = _common_suffix(old, text, limit - prefix)
        reach = _reach(self.enzymes)
        # Sites starting in these ranges are found again; the others are moved. Twice
        # the reach: a site next to an affected one may make the same cut, and which of
        # the two is kept must be decided anew.
        low = prefix - 2 * reach
        old_high = n_old - suffix + 2 * reach
        new_high = n_new - suffix + 2 * reach
        if (
            not n_old
            or not n_new
            or new_high - low + 2 * reach >= n_new
            or (old_high - low >= n_old)
        ):
            return self.run(text, self.enzymes, circular=circular, methylation=self.methylation)
        delta = n_new - n_old

        def inside(position: int, high: int, length: int) -> bool:
            if circular:
                return (position - low) % length < high - low
            return low <= position < high

        def moved(position: int) -> int:
            return position if position < prefix else position + delta

        kept = []
        for cut in self.cuts:
            if inside(cut.site_start, old_high, n_old):
                continue
            if (
                cut.site_start < prefix
                and cut.top < prefix
                and cut.bottom < prefix
                and not cut.wraps_at
            ):
                # Before the change, and so are its cuts: nothing moves.
                kept.append(cut)
                continue
            site_start = moved(cut.site_start)
            kept.append(
                CutSite(
                    cut.enzyme,
                    site_start,
                    cut.site_size,
                    cut.site_strand,
                    moved(cut.top),
                    moved(cut.bottom),
                    cut.overhang,
                    cut.end_kind,
                    cut.methylation,
                    n_new if site_start + cut.site_size > n_new else 0,
                )
            )

        # The bases a search of the range needs: up to one reach beyond it either way.
        start = low - reach
        size = new_high + reach - start
        if circular:
            start %= n_new
            window = (
                (text + text)[start : start + size]
                if start + size > n_new
                else text[start : start + size]
            )
        else:
            start = max(start, 0)
            window = text[start : min(new_high + reach, n_new)]
        methylated = (
            None
            if self.methylation is None
            else SequenceMethylation(window, self.methylation, circular=False)
        )
        found = []
        for cut in _scan(
            window, list(self.enzymes), circular=False, methylated=methylated, first_pass=False
        ):
            site_start = start + cut.site_start
            top, bottom = start + cut.top, start + cut.bottom
            if circular:
                site_start, top, bottom = site_start % n_new, top % n_new, bottom % n_new
            elif not (0 < top < n_new and 0 < bottom < n_new):
                continue
            if not inside(site_start, new_high, n_new):
                continue
            wraps_at = n_new if circular and site_start + cut.site_size > n_new else 0
            found.append(
                replace(cut, site_start=site_start, top=top, bottom=bottom, wraps_at=wraps_at)
            )
        # Sites in the window are scanned without picking one per cut; pick now, among
        # them and the moved sites next to them.
        found = _one_per_cut(found)
        if found:
            keys = {(cut.enzyme.name, cut.top, cut.bottom) for cut in found}
            clashing = [c for c in kept if (c.enzyme.name, c.top, c.bottom) in keys]
            if clashing:
                ids = {id(c) for c in clashing}
                kept = [c for c in kept if id(c) not in ids]
                found = _one_per_cut(found + clashing)
        # The moved sites keep their order: positions before the change stay, those after
        # it all move by the same amount.
        for cut in found:
            insort(kept, cut, key=_sort_key)
        return CutSiteSearch(text, self.enzymes, circular, self.methylation, tuple(kept))


def cut_counts(enzymes: Iterable[Enzyme], cut_sites: Iterable[CutSite]) -> dict[Enzyme, int]:
    """How often each enzyme cuts, including the enzymes that do not cut at all.

    Sites blocked by methylation do not count.
    """
    # By name: a large construct has many thousand cut sites, and names hash fastest.
    cut_sites = list(cut_sites)
    tally = Counter(
        cut.enzyme.name
        for cut in cut_sites
        if cut.methylation is NOT_AFFECTED or not cut.methylation.is_blocked
    )
    counts = dict.fromkeys(enzymes, 0)
    known = {enzyme.name for enzyme in counts}
    for name, enzyme in {cut.enzyme.name: cut.enzyme for cut in cut_sites}.items():
        if name not in known:
            counts[enzyme] = 0
    for enzyme in counts:
        counts[enzyme] = tally[enzyme.name]
    return counts


class CutFilter(enum.Enum):
    """Which enzymes of a set are listed and drawn, by how often they cut."""

    UNIQUE = 1
    UP_TO_TWO = 2
    UP_TO_THREE = 3
    ALL = 0
    NONE = -1  # the enzymes that do not cut

    def accepts(self, count: int) -> bool:
        if self is CutFilter.NONE:
            return count == 0
        if self is CutFilter.ALL:
            return count > 0
        return 0 < count <= self.value


def filter_cuts(
    enzymes: Iterable[Enzyme], cut_sites: Iterable[CutSite], cut_filter: CutFilter
) -> tuple[list[tuple[Enzyme, int]], list[CutSite]]:
    """The enzymes that pass the filter with their number of cuts, and their cuts.

    Blocked sites do not count, but the cuts returned include them, so that they can be
    drawn as blocked.
    """
    enzymes = list(enzymes)
    counts = cut_counts(enzymes, cut_sites)
    listed = [(enzyme, counts[enzyme]) for enzyme in enzymes if cut_filter.accepts(counts[enzyme])]
    shown = {enzyme.name for enzyme, _ in listed}
    return listed, [cut for cut in cut_sites if cut.enzyme.name in shown]


# --------------------------------------------------------------------------- choosing


def one_per_specificity(enzymes: Iterable[Enzyme], *, preferred_supplier: str = "") -> list[Enzyme]:
    """One enzyme for each site and cut, in the order given.

    Isoschizomers that cut the same site at the same place (BsaI and Eco31I) would be
    shown twice. Which name stays, in this order: the one ``preferred_supplier`` (a REBASE
    supplier code) sells, because labs use the names of the catalogue they order from;
    the prototype; the one most suppliers sell; the first by name. So with ``"N"`` (New
    England Biolabs) BsaI stays, with ``"B"`` (Thermo Fisher) Eco31I.
    Enzymes that recognise the same site but cut elsewhere (SmaI and XmaI) are kept,
    because they leave different ends.
    """
    enzymes = list(enzymes)
    best: dict[tuple, Enzyme] = {}
    for enzyme in enzymes:
        key = _specificity(enzyme)
        current = best.get(key)
        if current is None or _preference(enzyme, preferred_supplier) < _preference(
            current, preferred_supplier
        ):
            best[key] = enzyme
    kept = set(best.values())
    return [enzyme for enzyme in enzymes if enzyme in kept]


def _specificity(enzyme: Enzyme) -> tuple:
    size = len(enzyme.site)
    forward = (enzyme.site, tuple(sorted((c.top, c.bottom) for c in enzyme.cuts)))
    mirrored = (
        reverse_complement(enzyme.site),
        tuple(sorted((size - c.bottom, size - c.top) for c in enzyme.cuts)),
    )
    return min(forward, mirrored)


def _preference(enzyme: Enzyme, supplier: str) -> tuple:
    return (
        bool(supplier) and supplier not in enzyme.suppliers,
        not enzyme.prototype,
        -len(enzyme.suppliers),
        enzyme.name.casefold(),
    )


def select_enzymes(
    enzymes: Iterable[Enzyme],
    *,
    commercial_only: bool = True,
    min_specific_bases: int = 0,
    one_name_per_site: bool = True,
    preferred_supplier: str = "",
) -> list[Enzyme]:
    """Enzymes picked by rules rather than by name, sorted by name.

    ``preferred_supplier`` decides which isoschizomer names stay (see
    :func:`one_per_specificity`).
    """
    picked = [
        enzyme
        for enzyme in enzymes
        if (enzyme.is_commercial or not commercial_only)
        and enzyme.specific_bases >= min_specific_bases
    ]
    picked.sort(key=lambda enzyme: enzyme.name.casefold())
    if not one_name_per_site:
        return picked
    return one_per_specificity(picked, preferred_supplier=preferred_supplier)


# --------------------------------------------------------------------------- the data


@dataclass(frozen=True)
class EnzymeDatabase:
    """The enzymes that come with the program, with where they come from."""

    enzymes: tuple[Enzyme, ...]
    suppliers: Mapping[str, str] = field(default_factory=dict)
    source: str = ""
    citation: str = ""

    def __post_init__(self) -> None:
        object.__setattr__(self, "enzymes", tuple(self.enzymes))
        object.__setattr__(self, "_by_name", {e.name.casefold(): e for e in self.enzymes})

    def get(self, name: str) -> Enzyme | None:
        """The enzyme of that name, ignoring case, or ``None``."""
        return self._by_name.get(name.strip().casefold())  # type: ignore[attr-defined]


def enzymes_to_json(database: EnzymeDatabase) -> str:
    data = {
        "format": FORMAT_TAG,
        "version": FORMAT_VERSION,
        "source": database.source,
        "citation": database.citation,
        "suppliers": dict(database.suppliers),
        "enzymes": [
            {
                "name": enzyme.name,
                "site": enzyme.site,
                "cuts": [[cut.top, cut.bottom] for cut in enzyme.cuts],
                "suppliers": enzyme.suppliers,
                "organism": enzyme.organism,
                "prototype": enzyme.prototype,
            }
            for enzyme in database.enzymes
        ],
    }
    return json.dumps(data, indent=1, ensure_ascii=False) + "\n"


def enzymes_from_json(text: str, what: str = "enzyme data") -> EnzymeDatabase:
    """Read enzyme data written by :func:`enzymes_to_json`. Raises ``EnzymeDataError``."""
    try:
        data = json.loads(text)
        if data.get("format") != FORMAT_TAG or data.get("version") != FORMAT_VERSION:
            raise EnzymeDataError(f"{what} is not in the expected format")
        enzymes = tuple(
            Enzyme(
                name=item["name"],
                site=item["site"],
                cuts=tuple(Cut(int(top), int(bottom)) for top, bottom in item["cuts"]),
                suppliers=item.get("suppliers", ""),
                organism=item.get("organism", ""),
                prototype=bool(item.get("prototype", False)),
            )
            for item in data["enzymes"]
        )
    except (KeyError, TypeError, ValueError) as exc:
        if isinstance(exc, EnzymeDataError):
            raise
        raise EnzymeDataError(f"{what} cannot be read: {exc}") from exc
    return EnzymeDatabase(
        enzymes,
        dict(data.get("suppliers", {})),
        data.get("source", ""),
        data.get("citation", ""),
    )


@cache
def rebase_enzymes() -> EnzymeDatabase:
    """The enzymes that come with the program, taken from REBASE."""
    text = resources.files(__package__).joinpath("data/enzymes.json").read_text(encoding="utf-8")
    return enzymes_from_json(text, "the enzyme data")
