"""PCR simulation: the products two primers make on a template, overhangs included.

The primers are looked for with the binding-site search of :mod:`core.analysis.primer` on
both strands and, on a ring, across the origin; two sites make a product as
:func:`core.analysis.primer_check.find_products` says: a site on the top strand and one on
the bottom strand downstream of it. A primer can be either partner (it reads forward where
it binds the top strand), and one that binds both strands pairs with itself.

What the product is
===================

The forward primer, the template between the two 3' ends, and the reverse complement of the
reverse primer: ``tail + template + reverse complement of tail``, with the primers as they
are. A 5' part of a primer that does not bind (a restriction site, a Gibson overlap, a tag)
is in the product and makes it longer than the stretch of template it amplifies, and a base
where a primer does not pair with the template is the primer's, not the template's. The
size counts both overhangs.

The product is a linear record. The features of the template that lie in the stretch from
the outer end of one annealed part to the outer end of the other come along, shifted behind
the overhang; one that the product cuts is partial there (``<``/``>``, no ``/translation``),
and one across the origin of a ring is one piece. The overhangs carry no features, and a
feature keeps its ``/translation`` even where a mismatch of a primer changed a base.

When there is no product
========================

Each reason is a :class:`~core.messages.Message`: a primer does not bind at all; the primers
read in the same direction; they point away from each other (only a ring has a product then,
across its origin); they are further apart than ``max_size``. Products of other pairs of
sites are still made when only one of these holds for some of them.

Limits: no temperature, cycles, yield or competition between products (a polymerase makes
the shorter product more often, but all are listed); only substitutions as in the binding
rules; the template is double-stranded DNA; ends carry no phosphate and no 3' A.
:data:`MAX_PRODUCT_SIZE` is the longest amplicon the data sheets of the polymerases in the
profiles claim (NEB Q5: 20 kb), enough for a backbone for Gibson assembly.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

from core.analysis.primer import BindingRules, BindingSite, find_all_binding_sites
from core.analysis.primer_check import find_products
from core.cloning.construct import clipped_features, shifted
from core.messages import Message
from core.model.alphabet import reverse_complement
from core.model.history import OPERATION_PCR, HistoryEntry
from core.model.location import Location, Strand
from core.model.primer import Primer
from core.model.record import SequenceRecord, Topology

MAX_PRODUCT_SIZE = 20_000


@dataclass(frozen=True, slots=True)
class PcrProduct:
    """One product: its record, the primers that made it and where they bind.

    ``forward`` binds the top strand of the template and ``reverse`` the bottom strand;
    ``location`` is the stretch of the template between the outer ends of their annealed
    parts, without the overhangs (two segments across the origin of a ring).
    """

    record: SequenceRecord
    forward: Primer
    reverse: Primer
    forward_site: BindingSite
    reverse_site: BindingSite
    location: Location

    @property
    def size(self) -> int:
        return len(self.record)

    @property
    def forward_overhang(self) -> str:
        """The 5' part of the forward primer that does not bind, as the primer reads."""
        return self.forward_site.tail

    @property
    def reverse_overhang(self) -> str:
        """The 5' part of the reverse primer that does not bind, as the primer reads."""
        return self.reverse_site.tail


@dataclass(frozen=True, slots=True)
class PcrResult:
    """The products, shortest first, and what went wrong (see the module header)."""

    products: tuple[PcrProduct, ...]
    problems: tuple[Message, ...]


def simulate_pcr(
    record: SequenceRecord,
    first: Primer,
    second: Primer,
    *,
    rules: BindingRules | None = None,
    max_size: int = MAX_PRODUCT_SIZE,
) -> PcrResult:
    """The products of ``first`` and ``second`` on ``record``.

    Raises:
        ValueError: if the template is not double-stranded DNA.
    """
    if record.is_single_stranded:
        raise ValueError(Message("pcr.single_stranded", record=record.name))
    # The same sequence twice would list every product four times.
    primers = [first] if second.sequence == first.sequence else [first, second]
    sites = find_all_binding_sites(
        record.sequence,
        [primer.sequence for primer in primers],
        circular=record.is_circular,
        rules=rules,
    )
    # Every pair, however far apart, so that "too far" can be told from "no pair".
    pairs = find_products(
        sites,
        [primer.sequence for primer in primers],
        len(record),
        circular=record.is_circular,
        max_size=len(record) + sum(len(primer) for primer in primers),
    )
    found = [pair for pair in pairs if pair.size <= max_size]
    products = tuple(
        _product(record, primers[pair.forward], primers[pair.reverse], pair) for pair in found
    )
    problems = [
        Message("pcr.no_binding_site", primer=primer.name, record=record.name)
        for primer, binding in zip(primers, sites, strict=True)
        if not binding
    ]
    if not products and not problems:
        problems.append(_why_none(record, first, second, sites, pairs, max_size))
    return PcrResult(products, tuple(problems))


def _why_none(
    record: SequenceRecord,
    first: Primer,
    second: Primer,
    sites: Sequence[Sequence[BindingSite]],
    pairs: Sequence,
    max_size: int,
) -> Message:
    first_name, second_name, name = first.name, second.name, record.name
    if pairs:
        return Message(
            "pcr.too_far_apart",
            first=first_name,
            second=second_name,
            record=name,
            size=pairs[0].size,
            limit=max_size,
        )
    strands = {site.strand for binding in sites for site in binding}
    if strands == {Strand.FORWARD, Strand.REVERSE}:
        return Message("pcr.facing_away", first=first_name, second=second_name, record=name)
    return Message("pcr.same_direction", first=first_name, second=second_name, record=name)


def _product(record: SequenceRecord, forward: Primer, reverse: Primer, pair) -> PcrProduct:
    forward_site, reverse_site = pair.forward_site, pair.reverse_site
    end = forward_site.three_prime_end
    gap = pair.size - len(forward_site.primer) - len(reverse_site.primer)
    # A second turn of the template, for a product across the origin of a ring.
    between = (record.sequence * 2)[end : end + gap]
    sequence = forward_site.primer + between + reverse_complement(reverse_site.primer)
    overhang = len(forward_site.tail)
    stretch = clipped_features(
        record, end - len(forward_site.annealed), end + gap + len(reverse_site.annealed)
    )
    summary = f"PCR with {forward.name} and {reverse.name} on {record.name}: {len(sequence)} bp"
    product = SequenceRecord(
        f"{record.name} PCR {len(sequence)} bp",
        sequence,
        Topology.LINEAR,
        features=tuple(shifted(feature, overhang) for feature in stretch),
        history=(
            HistoryEntry(OPERATION_PCR, summary, inputs=(record.name, forward.name, reverse.name)),
        ),
    )
    return PcrProduct(product, forward, reverse, forward_site, reverse_site, pair.location)
