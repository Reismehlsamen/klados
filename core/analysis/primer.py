"""Primers: melting temperature, secondary structures, binding sites and design.

This module is the only place that imports ``primer3`` (primer3-py,
GPL-2.0-or-later). Everything it returns is one of the frozen dataclasses
below, never a primer3 object, so that the library can be replaced.

Conditions
==========

Every calculation takes the reaction conditions as an explicit :class:`Conditions`. The
defaults are those of primer3 (and of its web interface), which suit a standard PCR:

- oligo concentration 50 nM (``oligo_nm``),
- monovalent cations (Na+, K+) 50 mM (``monovalent_mm``),
- Mg2+ 1.5 mM (``divalent_mm``),
- dNTPs 0.6 mM in total (``dntp_mm``).

Melting temperature
===================

Tm is the temperature at which half of the primer is bound to its complement. It is
computed by nearest neighbours with the unified parameters of SantaLucia (1998, PNAS 95,
1460), including the initiation terms for terminal G·C and A·T pairs and the symmetry
term for self-complementary oligos, and the salt correction of the same paper: the
entropy gains 0.368 * (N - 1) * ln[Na+], where N is the length. Mg2+ is converted to an
equivalent amount of Na+ as von Ahsen et al. (2001, Clin. Chem. 47, 1956) suggest,
[Na+] + 120 * sqrt([Mg2+] - [dNTP]): dNTPs bind Mg2+ and take it away. This is primer3's
``tm_method="santalucia"`` with ``salt_corrections_method="santalucia"``, the same
formula primer3 uses when it designs primers, so the Tm shown and the Tm primer3 aims for
agree.

The oligo concentration enters as primer3 uses it: C / 4 for two different strands, C
for a self-complementary oligo. Biopython's ``Tm_NN`` gives the same numbers with
``dnac1 = dnac2 = C / 2`` (or ``dnac1 = C, selfcomp=True``), the SantaLucia table
``DNA_NN3`` and ``saltcorr=5``; the tests check that. Sequences longer than 60 bases are
computed by nearest neighbours as well (primer3 otherwise switches to a GC formula).

Limits: the Tm is that of the primer on its perfect complement in solution. It says
nothing about mismatches, and polymerase buffers with additives (DMSO, betaine, the
proprietary buffers of high-fidelity enzymes) shift it; the annealing temperature a
supplier recommends for its polymerase follows the supplier's own rules and is not
modelled. Degenerate primers (IUPAC codes other than A, C, G, T) have no single Tm, and
none is given.

For a primer with a 5' tail, the Tm that matters in the first cycles is that of the part
that anneals to the template; :class:`BindingSite` gives it.

Secondary structures
====================

Hairpins, self-dimers and heterodimers are computed by primer3's thermodynamic alignment
(ntthal, SantaLucia & Hicks 2004 parameters with loops), under the same conditions. Each
result gives the free energy ΔG at 37 °C (kcal/mol, negative is stable) and the Tm of the
structure. As in primer3, a structure is a concern when its Tm reaches
``STRUCTURE_TM_LIMIT`` (47 °C, primer3's default for ``PRIMER_MAX_HAIRPIN_TH``,
``PRIMER_MAX_SELF_ANY_TH`` and ``PRIMER_MAX_SELF_END_TH``). Dimers are computed twice:
anywhere along the oligos, and anchored at the 3' end (primer3's ``END`` mode), because a
paired 3' end can be extended by the polymerase and makes primer-dimer products.

primer3's alignment takes oligos of up to ``LONGEST_STRUCTURE_OLIGO`` (60) bases, of a
pair at least one. A longer primer (a cloning primer with a long tail) therefore gets no
structures at all, never a value computed from a part of it, which would not be the
structure of this primer.

Binding sites
=============

A primer binds where its 3' end pairs with the template; the polymerase starts there.
:func:`find_binding_sites` looks on both strands and, on circular templates, across the
origin. The rules (:class:`BindingRules`):

- The last ``three_prime_matches`` bases of the primer must pair perfectly.
- From there the annealed part is extended towards the 5' end, base by base, as far as
  it pays: a pairing base adds 1, a mismatch costs ``MISMATCH_PENALTY`` (3). The annealed
  part ends on the last pairing base of the best-scoring extension, with at most
  ``max_mismatches`` mismatches inside. The rest of the primer is its 5' tail, which hangs
  over (restriction sites, overlaps for Gibson assembly, promoters).
- The annealed part must be at least ``min_annealed`` bases long.
- Only substitutions are considered, no gaps (bulges).
- Codes compare as in the search (``core/analysis/search.py``): a template base pairs with
  a primer code if every base it can stand for is allowed by the code. A degenerate
  primer therefore binds wherever one of its variants does; an ``N`` in the template never
  pairs with a specific primer base.
- A primer that would run past the end of a linear template binds with what is left; the
  rest becomes tail.

A site records where the 3' end lies (:attr:`BindingSite.three_prime_end`), so that a
PCR product follows directly: the forward primer, the template between the two 3' ends,
and the reverse complement of the reverse primer.

Design
======

:func:`design_pcr_primers` asks primer3 for primer pairs around a region of the template.
The product contains the whole region; the primers lie in the flanks. With
``exact_ends`` the primers start exactly at the region's ends (to amplify a gene from its
first to its last base, say) and primer3 only chooses their length; then primers are
returned even if they break the rules, with the rules they break. The results are
candidates, ranked by primer3's penalty, not verified primers. On circular templates the
region may cross the origin.

:func:`design_primer_candidates` asks primer3 for single primers whose 3' end lies in a
window, for sequencing primers and walks along a construct
(``core/analysis/sequencing_primers.py``). Whether designed primers bind elsewhere on the
template is checked in ``core/analysis/primer_check.py``; :class:`BindingSiteIndex`
prepares a template once for many such searches.
"""

from __future__ import annotations

import enum
import math
import re
from collections.abc import Iterable, Iterator, Sequence
from dataclasses import dataclass, field

import primer3

from core.analysis.search import MATCHED_BY
from core.messages import Message
from core.model.alphabet import normalize_nucleotides, reverse_complement
from core.model.feature import Feature, Qualifier
from core.model.location import Location, Segment, Strand

STRUCTURE_TM_LIMIT = 47.0
STRUCTURE_TEMPERATURE = 37.0
# The longest oligo primer3's thermodynamic alignment takes; of two oligos one must be
# this short. Longer primers get no structures, never a value from a part of them.
LONGEST_STRUCTURE_OLIGO = 60
MISMATCH_PENALTY = 3
# How many pairs primer3 may return at most.
MAX_PAIRS = 50
# More sites than this are not looked for: a primer that binds so often is useless, and a
# degenerate one like NNNN... would otherwise take seconds.
MAX_SITES = 1000

_ACGT = frozenset("ACGT")


@dataclass(frozen=True, slots=True)
class Conditions:
    """Reaction conditions for Tm and structures (defaults as in primer3)."""

    oligo_nm: float = 50.0
    monovalent_mm: float = 50.0
    divalent_mm: float = 1.5
    dntp_mm: float = 0.6

    def __post_init__(self) -> None:
        for name in ("oligo_nm", "monovalent_mm", "divalent_mm", "dntp_mm"):
            value = float(getattr(self, name))
            if not math.isfinite(value) or value < 0:
                raise ValueError(f"{name} must be a non-negative number, got {value!r}")
            object.__setattr__(self, name, value)
        if self.oligo_nm <= 0:
            raise ValueError(Message("primer.oligo_concentration"))
        if self.monovalent_mm <= 0 and self.divalent_mm <= self.dntp_mm:
            raise ValueError(Message("primer.no_free_cations"))

    def _primer3(self) -> dict[str, float]:
        return {
            "mv_conc": self.monovalent_mm,
            "dv_conc": self.divalent_mm,
            "dntp_conc": self.dntp_mm,
            "dna_conc": self.oligo_nm,
        }


def _dna(sequence: str) -> str:
    sequence = normalize_nucleotides("".join(sequence.split())).replace("U", "T")
    if not sequence:
        raise ValueError(Message("primer.empty_sequence"))
    return sequence


def is_degenerate(sequence: str) -> bool:
    """True if the sequence contains codes other than A, C, G and T."""
    return not set(_dna(sequence)) <= _ACGT


def _plain(sequence: str) -> str:
    sequence = _dna(sequence)
    if not set(sequence) <= _ACGT:
        raise ValueError(Message("primer.degenerate"))
    return sequence


def melting_temperature(sequence: str, conditions: Conditions | None = None) -> float:
    """Tm in °C of ``sequence`` on its perfect complement (see the module header).

    Raises:
        ValueError: if the sequence is empty, not DNA, or degenerate.
    """
    sequence = _plain(sequence)
    conditions = conditions or Conditions()
    return primer3.calc_tm(
        sequence,
        **conditions._primer3(),
        max_nn_length=max(60, len(sequence)),
        tm_method="santalucia",
        salt_corrections_method="santalucia",
    )


def gc_percent(sequence: str) -> float:
    """Share of G and C in percent (S counts as G or C, other codes count as not GC)."""
    sequence = _dna(sequence)
    return 100.0 * sum(base in "GCS" for base in sequence) / len(sequence)


# --- Secondary structures -------------------------------------------------------------


class StructureKind(enum.Enum):
    HAIRPIN = "hairpin"
    SELF_DIMER = "self_dimer"
    SELF_DIMER_3_PRIME = "self_dimer_3_prime"
    HETERODIMER = "heterodimer"
    HETERODIMER_3_PRIME = "heterodimer_3_prime"


@dataclass(frozen=True, slots=True)
class Structure:
    """The most stable structure of one kind, or none (``found`` is False).

    ``delta_g`` is in kcal/mol at ``temperature`` °C, ``tm`` in °C. ``drawing`` is the
    structure as lines of text from primer3, for display in a fixed-width font.
    """

    kind: StructureKind
    found: bool
    delta_g: float
    tm: float
    temperature: float
    drawing: tuple[str, ...] = ()

    @property
    def is_concern(self) -> bool:
        return self.found and self.tm >= STRUCTURE_TM_LIMIT


def _structure(kind: StructureKind, result, temperature: float) -> Structure:
    lines = getattr(result, "ascii_structure_lines", None) or ()
    if not result.structure_found:
        return Structure(kind, False, 0.0, 0.0, temperature)
    return Structure(
        kind,
        True,
        result.dg / 1000.0,
        result.tm,
        temperature,
        tuple(line.replace("\t", " ") for line in lines),
    )


def _thermo_args(conditions: Conditions | None, temperature: float) -> dict[str, float]:
    return {**(conditions or Conditions())._primer3(), "temp_c": temperature}


def _structure_lengths(*sequences: str) -> None:
    """primer3's alignment needs at least one oligo of at most
    ``LONGEST_STRUCTURE_OLIGO`` bases; it reports longer ones as a RuntimeError with a
    bytes message."""
    if min(len(sequence) for sequence in sequences) > LONGEST_STRUCTURE_OLIGO:
        raise ValueError(Message("primer.structure_too_long", longest=LONGEST_STRUCTURE_OLIGO))


def hairpin(
    sequence: str,
    conditions: Conditions | None = None,
    temperature: float = STRUCTURE_TEMPERATURE,
) -> Structure:
    """The most stable hairpin of a primer.

    Raises:
        ValueError: if the primer is degenerate or longer than
            :data:`LONGEST_STRUCTURE_OLIGO`.
    """
    sequence = _plain(sequence)
    _structure_lengths(sequence)
    result = primer3.calc_hairpin(
        sequence, **_thermo_args(conditions, temperature), output_structure=True
    )
    return _structure(StructureKind.HAIRPIN, result, temperature)


def dimer(
    first: str,
    second: str | None = None,
    conditions: Conditions | None = None,
    temperature: float = STRUCTURE_TEMPERATURE,
) -> Structure:
    """The most stable duplex of two primers, or of one with itself (``second=None``).

    Raises:
        ValueError: if a primer is degenerate, or if both are longer than
            :data:`LONGEST_STRUCTURE_OLIGO`.
    """
    args = _thermo_args(conditions, temperature)
    first = _plain(first)
    if second is None:
        _structure_lengths(first)
        result = primer3.calc_homodimer(first, **args, output_structure=True)
        return _structure(StructureKind.SELF_DIMER, result, temperature)
    second = _plain(second)
    _structure_lengths(first, second)
    result = primer3.calc_heterodimer(first, second, **args, output_structure=True)
    return _structure(StructureKind.HETERODIMER, result, temperature)


def three_prime_dimer(
    first: str,
    second: str | None = None,
    conditions: Conditions | None = None,
    temperature: float = STRUCTURE_TEMPERATURE,
) -> Structure:
    """The most stable duplex in which the 3' end of ``first`` is paired.

    With ``second=None`` this is the primer with itself.

    Raises:
        ValueError: if a primer is degenerate, or if both are longer than
            :data:`LONGEST_STRUCTURE_OLIGO`.
    """
    args = _thermo_args(conditions, temperature)
    first = _plain(first)
    other = first if second is None else _plain(second)
    _structure_lengths(first, other)
    result = primer3.calc_end_stability(first, other, **args)
    kind = StructureKind.SELF_DIMER_3_PRIME if second is None else StructureKind.HETERODIMER_3_PRIME
    return _structure(kind, result, temperature)


@dataclass(frozen=True, slots=True)
class PrimerReport:
    """Everything about one primer on its own. ``tm`` is None for degenerate primers,
    and then no structures are computed either (``structures`` is empty).

    ``structures`` is empty as well for a primer longer than
    :data:`LONGEST_STRUCTURE_OLIGO`, which primer3 cannot fold: an empty tuple means
    not computed, not "none found" (a structure that was looked for and not found is a
    :class:`Structure` with ``found`` False)."""

    sequence: str
    length: int
    gc_percent: float
    tm: float | None
    structures: tuple[Structure, ...]

    @property
    def concerns(self) -> tuple[Structure, ...]:
        return tuple(s for s in self.structures if s.is_concern)


def analyze_primer(sequence: str, conditions: Conditions | None = None) -> PrimerReport:
    """Tm, GC content, hairpin and self-dimers of a primer.

    A primer longer than :data:`LONGEST_STRUCTURE_OLIGO` (a cloning primer with a long
    tail) keeps its Tm and GC content but gets no structures.
    """
    sequence = _dna(sequence)
    if is_degenerate(sequence):
        return PrimerReport(sequence, len(sequence), gc_percent(sequence), None, ())
    structures: tuple[Structure, ...] = ()
    if len(sequence) <= LONGEST_STRUCTURE_OLIGO:
        structures = (
            hairpin(sequence, conditions),
            dimer(sequence, None, conditions),
            three_prime_dimer(sequence, None, conditions),
        )
    tm = melting_temperature(sequence, conditions)
    return PrimerReport(sequence, len(sequence), gc_percent(sequence), tm, structures)


def pair_structures(
    first: str, second: str, conditions: Conditions | None = None
) -> tuple[Structure, ...]:
    """Heterodimers of two primers: anywhere, and with either 3' end paired.

    Empty if one of them is degenerate, or if both are longer than
    :data:`LONGEST_STRUCTURE_OLIGO` (one short enough is all primer3 needs).
    """
    if is_degenerate(first) or is_degenerate(second):
        return ()
    if min(len(_dna(first)), len(_dna(second))) > LONGEST_STRUCTURE_OLIGO:
        return ()
    return (
        dimer(first, second, conditions),
        three_prime_dimer(first, second, conditions),
        three_prime_dimer(second, first, conditions),
    )


# --- Binding sites --------------------------------------------------------------------


@dataclass(frozen=True, slots=True)
class BindingRules:
    """When a primer counts as binding (see the module header)."""

    three_prime_matches: int = 12
    min_annealed: int = 15
    max_mismatches: int = 2

    def __post_init__(self) -> None:
        if self.three_prime_matches < 1:
            raise ValueError(Message("primer.three_prime_must_pair"))
        if self.min_annealed < self.three_prime_matches:
            raise ValueError(Message("primer.annealed_shorter_than_end"))
        if self.max_mismatches < 0:
            raise ValueError(Message("primer.negative_mismatches"))


@dataclass(frozen=True, slots=True)
class BindingSite:
    """Where a primer anneals to a template.

    ``location`` covers the annealed part on the template, on the forward strand if the
    primer reads along the top strand (it pairs with the bottom strand and is extended to
    the right), on the reverse strand otherwise. It has two segments if it runs across the
    origin.

    ``annealed`` is the annealed part of the primer (its 3' end) and ``tail`` the 5' rest
    that hangs over; ``tail + annealed`` is the primer. ``mismatches`` are positions in
    ``annealed`` (0-based from its 5' end) whose base does not pair with the template.

    ``three_prime_end`` is the position between two bases where the polymerase starts:
    after the last annealed base for a forward site, before the first one for a reverse
    site, in top-strand coordinates.
    """

    primer: str
    location: Location
    annealed: str
    tail: str
    mismatches: tuple[int, ...]
    three_prime_end: int

    @property
    def strand(self) -> Strand:
        return self.location.segments[0].strand

    @property
    def is_perfect(self) -> bool:
        """The whole primer pairs, without mismatches or tail."""
        return not self.tail and not self.mismatches

    def annealed_tm(self, conditions: Conditions | None = None) -> float | None:
        """Tm of the annealed part, as if it paired perfectly; None if degenerate."""
        if is_degenerate(self.annealed):
            return None
        return melting_temperature(self.annealed, conditions)


def binding_feature(name: str, site: BindingSite) -> Feature:
    """A ``primer_bind`` feature for a site, to keep it in the record.

    The feature covers the annealed part. Its note gives the whole primer 5'->3' with the
    tail in lower case, the usual way to write a tailed primer, so that the primer can be
    read back from the file.
    """
    qualifiers = [
        Qualifier("label", name),
        Qualifier("note", f"5'-{site.tail.lower()}{site.annealed}-3'"),
    ]
    if site.mismatches:
        positions = ", ".join(str(len(site.tail) + p + 1) for p in site.mismatches)
        qualifiers.append(Qualifier("note", f"mismatches at primer positions {positions}"))
    return Feature("primer_bind", site.location, tuple(qualifiers))


def _class_for(code: str) -> str:
    return "[" + "".join(sorted(MATCHED_BY[code])) + "]"


def find_binding_sites(
    template: str,
    primer: str,
    *,
    circular: bool = False,
    rules: BindingRules | None = None,
    limit: int = MAX_SITES,
) -> list[BindingSite]:
    """All places where ``primer`` (5'->3') anneals to ``template`` (top strand 5'->3').

    Returns:
        The sites ordered by the position of the 3' end; at the same position the
        forward strand first. At most ``limit`` + 1 sites: one more than ``limit`` says
        that there are more than that, and not all of them were looked for.

    Raises:
        ValueError: if template or primer are not nucleotide sequences.
    """
    rules = rules or BindingRules()
    primer = _dna(primer)
    target = _Template(template, circular, len(primer), None)
    return target.sites(primer, rules, limit)


def find_all_binding_sites(
    template: str,
    primers: Sequence[str],
    *,
    circular: bool = False,
    rules: BindingRules | None = None,
    limit: int = MAX_SITES,
) -> list[list[BindingSite]]:
    """:func:`find_binding_sites` for many primers on one template, in the same order.

    The template is indexed once by the words of ``rules.three_prime_matches`` bases, so
    that a long primer list on a long template stays fast.
    """
    rules = rules or BindingRules()
    cleaned = [_dna(primer) for primer in primers]
    if not cleaned:
        return []
    longest = max(len(primer) for primer in cleaned)
    index_size = rules.three_prime_matches if len(cleaned) > 4 else None
    target = _Template(template, circular, longest, index_size)
    return [target.sites(primer, rules, limit) for primer in cleaned]


class BindingSiteIndex:
    """A template prepared once for many calls of :func:`find_binding_sites`, for primers
    of at most ``longest`` bases, as when candidates are checked one after the other.

    The answers are those of :func:`find_binding_sites` with the same arguments.
    """

    def __init__(
        self,
        template: str,
        *,
        circular: bool = False,
        rules: BindingRules | None = None,
        longest: int = 60,
    ) -> None:
        self.rules = rules or BindingRules()
        self.circular = circular
        self.longest = longest
        self._target = _Template(template, circular, longest, self.rules.three_prime_matches)

    @property
    def length(self) -> int:
        return self._target.length

    def sites(self, primer: str, limit: int = MAX_SITES) -> list[BindingSite]:
        """Raises ``ValueError`` if the primer is longer than ``longest`` or not DNA."""
        primer = _dna(primer)
        if len(primer) > self.longest:
            raise ValueError(f"the index is for primers of at most {self.longest} bases")
        return self._target.sites(primer, self.rules, limit)


class _Template:
    """Both strands of a template, continued past the origin on a ring, and optionally an
    index of the positions of every word of ``index_size`` bases."""

    def __init__(self, template: str, circular: bool, longest: int, index_size: int | None):
        self.text = normalize_nucleotides(template).replace("U", "T")
        self.length = len(self.text)
        self.circular = circular
        reach = min(longest, self.length) - 1 if circular and self.length else 0
        self.strands = []
        for strand, haystack in (
            (Strand.FORWARD, self.text),
            (Strand.REVERSE, reverse_complement(self.text)),
        ):
            extended = haystack + haystack[:reach]
            index: dict[str, list[int]] | None = None
            if index_size is not None:
                index = {}
                for start in range(min(self.length, len(extended) - index_size + 1)):
                    index.setdefault(extended[start : start + index_size], []).append(start)
            self.strands.append((strand, haystack, extended, index))

    def sites(self, primer: str, rules: BindingRules, limit: int) -> list[BindingSite]:
        if len(primer) < rules.min_annealed or self.length == 0:
            return []
        found: list[BindingSite] = []
        for strand, haystack, extended, index in self.strands:
            anchor = primer[-rules.three_prime_matches :]
            if index is not None and set(anchor) <= _ACGT:
                starts: Iterable[int] = index.get(anchor, ())
            else:
                pattern = re.compile("(?=" + "".join(_class_for(code) for code in anchor) + ")")
                starts = (match.start() for match in pattern.finditer(extended))
            for site in _extend(haystack, extended, starts, primer, self.circular, rules):
                found.append(_place(site, strand, self.length, primer))
                if len(found) > limit:
                    break
            if len(found) > limit:
                break
        found.sort(key=lambda s: (s.three_prime_end, s.strand is Strand.REVERSE))
        return found


@dataclass(frozen=True, slots=True)
class _RawSite:
    start: int  # first annealed base on the haystack (may be >= length on a ring)
    end: int  # one past the 3' end, i.e. where extension starts (unwrapped)
    annealed_length: int
    mismatches: tuple[int, ...]


def _extend(
    haystack: str,
    extended: str,
    anchor_starts: Iterable[int],
    primer: str,
    circular: bool,
    rules: BindingRules,
) -> Iterator[_RawSite]:
    """Sites where the primer reads along ``haystack`` itself (5'->3'), given where its
    paired 3' end starts; ``extended`` continues the haystack past the origin."""
    length = len(haystack)
    anchor_length = rules.three_prime_matches
    accepted = [MATCHED_BY[code] for code in primer]
    for anchor_start in anchor_starts:
        if anchor_start >= length:
            break
        end = anchor_start + anchor_length
        # Extend towards the 5' end of the primer, scoring as in the module header.
        limit = len(primer) if circular else min(len(primer), end)
        limit = min(limit, length)
        best_length, score, best_score = anchor_length, 0, 0
        mismatches: list[int] = []
        best_mismatches: tuple[int, ...] = ()
        for size in range(anchor_length + 1, limit + 1):
            base = extended[end - size] if end - size >= 0 else haystack[end - size]
            if base in accepted[len(primer) - size]:
                score += 1
                if score > best_score:
                    best_score, best_length = score, size
                    best_mismatches = tuple(mismatches)
            else:
                if len(mismatches) == rules.max_mismatches:
                    break
                mismatches.append(len(primer) - size)
                score -= MISMATCH_PENALTY
        if best_length < rules.min_annealed:
            continue
        offset = len(primer) - best_length  # first annealed position in the primer
        yield _RawSite(
            end - best_length,
            end,
            best_length,
            tuple(sorted(position - offset for position in best_mismatches)),
        )


def _place(site: _RawSite, strand: Strand, length: int, primer: str) -> BindingSite:
    """Turn a site found on one strand into top-strand coordinates."""
    start, end = site.start, site.end
    if strand is Strand.REVERSE:
        start, end = length - site.end, length - site.start
    start %= length
    end = start + site.annealed_length
    if end <= length:
        location = Location.simple(start, end)
    else:
        location = Location((Segment(start, length), Segment(0, end - length)))
    three_prime = (end if end <= length else end - length) if strand is Strand.FORWARD else start
    tail_length = len(primer) - site.annealed_length
    return BindingSite(
        primer=primer,
        location=location.on_strand(strand),
        annealed=primer[tail_length:],
        tail=primer[:tail_length],
        mismatches=site.mismatches,
        three_prime_end=three_prime,
    )


# --- Design ---------------------------------------------------------------------------


@dataclass(frozen=True, slots=True)
class DesignSettings:
    """What primer3 aims for. Defaults are primer3's, product size aside."""

    min_length: int = 18
    opt_length: int = 20
    max_length: int = 27
    min_tm: float = 57.0
    opt_tm: float = 60.0
    max_tm: float = 63.0
    min_gc: float = 20.0
    max_gc: float = 80.0
    max_tm_difference: float = 5.0
    # How far the primers may lie outside the region, in bases on either side.
    flank: int = 250
    pairs: int = 5

    def __post_init__(self) -> None:
        if not 1 <= self.min_length <= self.opt_length <= self.max_length <= 35:
            raise ValueError(Message("primer.length_limits"))
        if not self.min_tm <= self.opt_tm <= self.max_tm:
            raise ValueError(Message("primer.tm_limits"))
        if not 0 <= self.min_gc <= self.max_gc <= 100:
            raise ValueError(Message("primer.gc_limits"))
        if self.flank < 0:
            raise ValueError(Message("primer.negative_flank"))
        if not 1 <= self.pairs <= MAX_PAIRS:
            raise ValueError(Message("primer.pair_count", most=MAX_PAIRS))


@dataclass(frozen=True, slots=True)
class DesignedPrimer:
    """One primer of a designed pair, with primer3's figures.

    ``location`` is where it binds on the template (forward strand for the left primer,
    reverse strand for the right one). ``problems`` lists rules it breaks, as primer3
    words them; it is only filled for primers at exact ends.
    """

    sequence: str
    location: Location
    tm: float
    gc_percent: float
    hairpin_tm: float
    self_dimer_tm: float
    self_dimer_3_prime_tm: float
    penalty: float
    problems: tuple[str, ...] = ()


@dataclass(frozen=True, slots=True)
class PrimerPair:
    forward: DesignedPrimer
    reverse: DesignedPrimer
    product_size: int
    product: Location
    heterodimer_tm: float
    heterodimer_3_prime_tm: float
    penalty: float


@dataclass(frozen=True, slots=True)
class DesignResult:
    """Pairs ranked best first, and primer3's account of what it considered."""

    pairs: tuple[PrimerPair, ...]
    explanation: tuple[str, ...] = field(default=())


def wrapped_location(
    top: int, size: int, strand: Strand = Strand.FORWARD, length: int | None = None
) -> Location:
    """The location of ``size`` bases from ``top`` (0 <= top < length) on a template of
    ``length`` bases, in two segments if it runs past the end (only possible on a ring).
    Without ``length`` it never runs past the end."""
    if length is None:
        length = top + size
    stop = top + size
    if stop <= length:
        location = Location.simple(top, stop)
    else:
        location = Location((Segment(top, length), Segment(0, stop - length)))
    return location.on_strand(strand)


def _designed_primer(data: dict, strand: Strand, place) -> DesignedPrimer:
    """A primer from one entry of primer3's result; ``place(left, size, strand)`` turns a
    position in the piece primer3 saw into a location on the template."""
    position, size = data["COORDS"]
    left = position if strand is Strand.FORWARD else position - size + 1
    problems = data.get("PROBLEMS", b"")
    if isinstance(problems, bytes):
        problems = problems.decode("utf-8", "replace")
    return DesignedPrimer(
        sequence=data["SEQUENCE"],
        location=place(left, size, strand),
        tm=data["TM"],
        gc_percent=data["GC_PERCENT"],
        hairpin_tm=data.get("HAIRPIN_TH", 0.0),
        self_dimer_tm=data.get("SELF_ANY_TH", 0.0),
        self_dimer_3_prime_tm=data.get("SELF_END_TH", 0.0),
        penalty=data["PENALTY"],
        problems=tuple(p.strip() for p in problems.split(";") if p.strip()),
    )


def _primer3_globals(settings: DesignSettings, conditions: Conditions) -> dict[str, object]:
    """The primer3 settings shared by all kinds of design."""
    return {
        "PRIMER_PICK_INTERNAL_OLIGO": 0,
        "PRIMER_MIN_SIZE": settings.min_length,
        "PRIMER_OPT_SIZE": settings.opt_length,
        "PRIMER_MAX_SIZE": settings.max_length,
        "PRIMER_MIN_TM": settings.min_tm,
        "PRIMER_OPT_TM": settings.opt_tm,
        "PRIMER_MAX_TM": settings.max_tm,
        "PRIMER_MIN_GC": settings.min_gc,
        "PRIMER_MAX_GC": settings.max_gc,
        "PRIMER_PAIR_MAX_DIFF_TM": settings.max_tm_difference,
        "PRIMER_TM_FORMULA": 1,  # SantaLucia 1998
        "PRIMER_SALT_CORRECTIONS": 1,  # SantaLucia 1998
        "PRIMER_SALT_MONOVALENT": conditions.monovalent_mm,
        "PRIMER_SALT_DIVALENT": conditions.divalent_mm,
        "PRIMER_DNTP_CONC": conditions.dntp_mm,
        "PRIMER_DNA_CONC": conditions.oligo_nm,
        "PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT": 1,
        "PRIMER_MAX_HAIRPIN_TH": STRUCTURE_TM_LIMIT,
        "PRIMER_MAX_SELF_ANY_TH": STRUCTURE_TM_LIMIT,
        "PRIMER_MAX_SELF_END_TH": STRUCTURE_TM_LIMIT,
        "PRIMER_PAIR_MAX_COMPL_ANY_TH": STRUCTURE_TM_LIMIT,
        "PRIMER_PAIR_MAX_COMPL_END_TH": STRUCTURE_TM_LIMIT,
    }


def design_pcr_primers(
    template: str,
    start: int,
    end: int,
    *,
    circular: bool = False,
    exact_ends: bool = False,
    settings: DesignSettings | None = None,
    conditions: Conditions | None = None,
) -> DesignResult:
    """Primer pairs whose product contains ``template[start:end]``.

    On a circular template ``end`` may be smaller than ``start``: the region then runs
    across the origin. ``start == end`` on a ring means the whole molecule, starting at
    ``start``.

    Raises:
        ValueError: if the region lies outside the template or the settings cannot work.
    """
    settings = settings or DesignSettings()
    conditions = conditions or Conditions()
    text = normalize_nucleotides(template).replace("U", "T")
    length = len(text)
    if not (0 <= start <= length and 0 <= end <= length):
        raise ValueError(Message("primer.region_outside"))
    if circular:
        region = (end - start) % length or length
    else:
        if end <= start:
            raise ValueError(Message("primer.region_empty"))
        region = end - start
    if region < 1:
        raise ValueError(Message("primer.region_empty"))

    # Cut out the piece primer3 sees: the region with its flanks. On a ring the piece is
    # rotated so that the region does not cross its ends.
    flank = settings.flank
    if circular:
        flank = min(flank, (length - region) // 2) if not exact_ends else 0
        offset = (start - flank) % length
        piece = (text + text)[offset : offset + region + 2 * flank]
    else:
        left = 0 if exact_ends else min(flank, start)
        right = 0 if exact_ends else min(flank, length - end)
        offset = start - left
        piece = text[offset : end + right]
        flank = left
    # primer3 knows A, C, G, T and N only; other codes cannot be primed on anyway.
    piece = "".join(base if base in _ACGT else "N" for base in piece)

    if exact_ends and region < settings.min_length:
        raise ValueError(Message("primer.region_too_short"))

    sequence_args: dict[str, object] = {"SEQUENCE_TEMPLATE": piece}
    global_args: dict[str, object] = {
        **_primer3_globals(settings, conditions),
        "PRIMER_TASK": "generic",
        "PRIMER_PICK_LEFT_PRIMER": 1,
        "PRIMER_PICK_RIGHT_PRIMER": 1,
        "PRIMER_NUM_RETURN": settings.pairs,
    }
    if exact_ends:
        sequence_args["SEQUENCE_FORCE_LEFT_START"] = 0
        sequence_args["SEQUENCE_FORCE_RIGHT_START"] = region - 1
        global_args["PRIMER_PRODUCT_SIZE_RANGE"] = [[region, region]]
        global_args["PRIMER_PICK_ANYWAY"] = 1
    else:
        sequence_args["SEQUENCE_TARGET"] = [flank, region]
        # A product is at least as long as a primer (primer3 insists), even around a
        # region of a few bases.
        shortest = max(region, settings.max_length)
        if shortest > len(piece):
            raise ValueError(Message("primer.region_and_flanks_too_short"))
        global_args["PRIMER_PRODUCT_SIZE_RANGE"] = [[shortest, len(piece)]]

    try:
        result = primer3.design_primers(sequence_args, global_args)
    except (OSError, ValueError) as error:  # primer3 reports bad input this way
        raise ValueError(str(error)) from error

    def place(left: int, size: int, strand: Strand) -> Location:
        top = (offset + left) % length if circular else offset + left
        return wrapped_location(top, size, strand, length)

    def primer(data: dict, strand: Strand) -> DesignedPrimer:
        return _designed_primer(data, strand, place)

    pairs: list[PrimerPair] = []
    seen: set[tuple[str, str]] = set()
    for pair, left, right in zip(
        result.get("PRIMER_PAIR", []),
        result.get("PRIMER_LEFT", []),
        result.get("PRIMER_RIGHT", []),
        strict=False,
    ):
        key = (left["SEQUENCE"], right["SEQUENCE"])
        if key in seen:  # primer3 repeats pairs when it picks anyway
            continue
        seen.add(key)
        forward, reverse = primer(left, Strand.FORWARD), primer(right, Strand.REVERSE)
        product_left = left["COORDS"][0]
        pairs.append(
            PrimerPair(
                forward=forward,
                reverse=reverse,
                product_size=pair["PRODUCT_SIZE"],
                product=place(product_left, pair["PRODUCT_SIZE"], Strand.FORWARD),
                heterodimer_tm=pair.get("COMPL_ANY_TH", 0.0),
                heterodimer_3_prime_tm=pair.get("COMPL_END_TH", 0.0),
                penalty=pair["PENALTY"],
            )
        )
    explanation = tuple(
        f"{side}: {result[key]}"
        for side, key in (
            ("Forward", "PRIMER_LEFT_EXPLAIN"),
            ("Reverse", "PRIMER_RIGHT_EXPLAIN"),
            ("Pair", "PRIMER_PAIR_EXPLAIN"),
        )
        if result.get(key)
    )
    return DesignResult(tuple(pairs), explanation)


def design_primer_candidates(
    template: str,
    strand: Strand,
    earliest: int,
    latest: int,
    *,
    circular: bool = False,
    settings: DesignSettings | None = None,
    conditions: Conditions | None = None,
    count: int = 50,
) -> list[DesignedPrimer]:
    """Single primers on ``strand`` whose 3' end lies between ``earliest`` and ``latest``.

    Positions are between bases, in top-strand coordinates, as in
    :attr:`BindingSite.three_prime_end`: the end of a forward primer, the start of a
    reverse one. The window is inclusive and on a ring may reach past either end of the
    template. On a linear template the part outside it is cut off, so the window may
    yield nothing.

    The primers come ranked by primer3's penalty, best first, at most ``count``. They are
    candidates for sequencing or for a walk along a template; ``settings.pairs`` and
    ``flank`` do not apply, and no partner is needed.

    Raises:
        ValueError: if the window is empty, ``strand`` is not a strand, or primer3 cannot
            work with the input.
    """
    settings = settings or DesignSettings()
    conditions = conditions or Conditions()
    strand = Strand(strand)
    text = normalize_nucleotides(template).replace("U", "T")
    length = len(text)
    if latest < earliest:
        raise ValueError(Message("primer.window_empty"))
    if count < 1:
        raise ValueError(Message("primer.none_asked_for"))
    forward = strand is Strand.FORWARD
    # The primer lies upstream of its 3' end on the forward strand, downstream on the
    # reverse strand; primer3 gets the stretch in which a primer with its 3' end in the
    # window can lie.
    first = earliest - settings.max_length if forward else earliest
    last = latest if forward else latest + settings.max_length
    if circular:
        if length == 0:
            return []
        wrapped = first % length
        copies = (last - first) // length + 2
        piece = (text * copies)[wrapped : wrapped + (last - first)]
        offset = first
    else:
        offset = max(first, 0)
        piece = text[offset : min(last, length)]
    if len(piece) < settings.min_length:
        return []
    piece = "".join(base if base in _ACGT else "N" for base in piece)

    global_args: dict[str, object] = {
        **_primer3_globals(settings, conditions),
        "PRIMER_TASK": "pick_primer_list",
        "PRIMER_PICK_LEFT_PRIMER": int(forward),
        "PRIMER_PICK_RIGHT_PRIMER": int(not forward),
        "PRIMER_NUM_RETURN": count,
    }
    try:
        result = primer3.design_primers({"SEQUENCE_TEMPLATE": piece}, global_args)
    except (OSError, ValueError) as error:
        raise ValueError(str(error)) from error

    def place(left: int, size: int, _strand: Strand) -> Location:
        position = offset + left
        return wrapped_location(position % length if circular else position, size, strand, length)

    found: list[DesignedPrimer] = []
    for data in result.get("PRIMER_LEFT" if forward else "PRIMER_RIGHT", []):
        candidate = _designed_primer(data, strand, place)
        # Unwrapped position of the 3' end; the window is given in unwrapped terms too.
        position, size = data["COORDS"]
        three_prime = offset + position + 1 if forward else offset + position - size + 1
        if earliest <= three_prime <= latest:
            found.append(candidate)
    return found
