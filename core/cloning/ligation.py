"""Classical ligation: which molecules a cut vector and cut inserts can make, and how much to use.

The seams and the products come from :mod:`core.cloning.construct` (``assemble``); this
module only decides which part lists to hand to it and says what each product is:

- **wanted**: the vector with every insert once, in the order and orientation the inserts
  were given. The caller passes each insert the way it should read in the product: the right
  end of the vector joins the left end of the first insert.
- **reoriented**: the vector with every insert once, but an insert turned round or the
  inserts in another order.
- **empty vector**: the vector closed on itself (it needs ends that fit and a 5' phosphate).
- **several inserts**: one insert more than wanted, in every arrangement (only on request).
- **linear**: listed only when no ring forms (one end fits, the other does not), as the
  linear molecule that does: it cannot be propagated, but it shows which end is missing.

Nothing is picked: every product that can form is returned, with its ends and nicks (see
``Product.warnings``). Blunt ends and TA cloning need no extra code: an end is blunt, or it
is a one-base 3' overhang (an A-tailed insert has ``End(THREE_PRIME, 1)`` at both ends, a
T-vector the complementary ends). A single-base overhang ligates poorly, which the plan says.

Dephosphorylation is judged by what it would do: it stops the vector from closing, but then
only the insert can bring the 5' phosphate, so a PCR product without one gives no product.
"""

from __future__ import annotations

import enum
from collections.abc import Sequence
from dataclasses import dataclass, replace

from core.analysis.restriction import EndKind
from core.cloning.construct import AssemblyError, Part, Product, assemble, joins

# Mean mass of a base pair of double-stranded DNA in g/mol (NEB: pmol = ng * 1000 / (bp * 650)).
BP_MASS = 650.0


class ProductKind(enum.Enum):
    WANTED = "wanted"
    REORIENTED = "reoriented"
    EMPTY_VECTOR = "empty vector"
    SEVERAL_INSERTS = "several inserts"
    LINEAR = "linear"


class Dephosphorylation(enum.Enum):
    NOT_NEEDED = "not needed"  # the vector's ends do not fit each other
    DONE = "done"  # the vector has no 5' phosphate and the insert brings one
    RECOMMENDED = "recommended"  # the vector closes on itself, an insert phosphate would remain
    PREVENTS_PRODUCT = "prevents the product"  # nothing would bring a phosphate


@dataclass(frozen=True, slots=True)
class LigationProduct:
    kind: ProductKind
    product: Product


@dataclass(frozen=True, slots=True)
class LigationPlan:
    """The products of a ligation, advice on dephosphorylation and notes (reasons why a
    product is missing, and things to know about the ends)."""

    products: tuple[LigationProduct, ...]
    dephosphorylation: Dephosphorylation
    notes: tuple[str, ...] = ()

    def of_kind(self, kind: ProductKind) -> tuple[Product, ...]:
        return tuple(p.product for p in self.products if p.kind is kind)


def pmol(ng: float, bp: int) -> float:
    """The amount of double-stranded DNA of ``bp`` base pairs in ``ng``, in pmol."""
    if ng < 0 or bp <= 0:
        raise ValueError("the mass cannot be negative and the length must be positive")
    return ng * 1000 / (bp * BP_MASS)


def insert_mass_ng(vector_ng: float, vector_bp: int, insert_bp: int, ratio: float = 3.0) -> float:
    """The mass of insert that is ``ratio`` times the vector's amount in moles (insert:vector)."""
    if ratio <= 0:
        raise ValueError("the molar ratio must be positive")
    # The mass per base pair is the same for both, so it drops out of the ratio.
    return ratio * pmol(vector_ng, vector_bp) * insert_bp * BP_MASS / 1000


def _rings(parts: Sequence[Part], name: str) -> tuple[Product, ...]:
    try:
        return assemble(parts, circular=True, name=name)
    except AssemblyError:
        return ()


def plan_ligation(
    vector: Part,
    inserts: Sequence[Part],
    *,
    name: str = "Construct",
    with_several_inserts: bool = False,
) -> LigationPlan:
    """Every molecule that ``vector`` and ``inserts`` can ligate to, and what each is.

    Raises:
        ValueError: if there are no inserts or two parts have the same name.
    """
    inserts = tuple(inserts)
    names = [vector.name, *(insert.name for insert in inserts)]
    if not inserts or len(set(names)) != len(names):
        raise ValueError("a ligation needs a vector and inserts, every part with its own name")

    notes: list[str] = []
    found: list[LigationProduct] = []
    wanted = (vector, *inserts)
    given = [(insert.name, False) for insert in inserts]
    rings = _rings(wanted, name)
    for ring in rings:
        arrangement = [(placed.name, placed.flipped) for placed in ring.placed[1:]]
        kind = ProductKind.WANTED if arrangement == given else ProductKind.REORIENTED
        found.append(LigationProduct(kind, ring))
    if not rings:
        try:
            found += [
                LigationProduct(ProductKind.LINEAR, product)
                for product in assemble(wanted, circular=False, name=name)
            ]
        except AssemblyError as error:
            notes.append(f"no molecule forms: {error}")
        else:
            notes.append(
                "no ring forms, only a linear molecule: one end of the vector fits nothing"
            )

    closed = _rings([vector], name)
    found += [LigationProduct(ProductKind.EMPTY_VECTOR, ring) for ring in closed]

    if with_several_inserts:
        seen: set[str] = set()
        for insert in inserts:
            extra = replace(insert, name=f"{insert.name} (second copy)")
            for ring in _rings([*wanted, extra], name):
                if ring.record.sequence not in seen:
                    seen.add(ring.record.sequence)
                    found.append(LigationProduct(ProductKind.SEVERAL_INSERTS, ring))

    if any(
        junction.kind is not EndKind.BLUNT and len(junction.shared) == 1
        for item in found
        for junction in item.product.junctions
    ):
        notes.append(
            "a one-base overhang (TA cloning) ligates poorly with T4 DNA ligase; "
            "a Blunt/TA ligase mix is the usual remedy"
        )

    could_close = joins(vector, vector)
    has_phosphate = vector.left.phosphate or vector.right.phosphate
    ring_without = bool(_rings([vector.with_phosphate(False), *inserts], name))
    # Whether the ends fit at all is a different problem (reported above), not a phosphate one.
    ends_fit = bool(_rings([part.with_phosphate(True) for part in wanted], name))
    if not could_close:
        advice = Dephosphorylation.NOT_NEEDED
    elif ends_fit and not ring_without:
        advice = Dephosphorylation.PREVENTS_PRODUCT
        notes.append(
            "without a 5' phosphate on the vector the insert must bring one "
            "(phosphorylate the insert, e.g. a PCR product, before ligation)"
        )
    else:
        advice = Dephosphorylation.RECOMMENDED if has_phosphate else Dephosphorylation.DONE
    return LigationPlan(tuple(found), advice, tuple(notes))


__all__ = [
    "BP_MASS",
    "Dephosphorylation",
    "LigationPlan",
    "LigationProduct",
    "ProductKind",
    "insert_mass_ng",
    "plan_ligation",
    "pmol",
]
