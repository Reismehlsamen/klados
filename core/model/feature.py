"""Annotated regions of a sequence."""

from __future__ import annotations

from dataclasses import dataclass

from core.model.location import Location

# Qualifiers that can serve as a display name, most specific first.
_LABEL_QUALIFIERS = ("label", "gene", "product", "locus_tag", "standard_name", "name", "note")


@dataclass(frozen=True, slots=True)
class Qualifier:
    """One ``/key="value"`` entry of a feature.

    ``value`` is the empty string for flags without a value such as ``/pseudo``.
    """

    key: str
    value: str = ""

    def __post_init__(self) -> None:
        if not self.key:
            raise ValueError("a qualifier needs a key")


@dataclass(frozen=True, slots=True)
class Feature:
    """An annotated region: a type (INSDC feature key), a location and qualifiers.

    Qualifiers are an ordered sequence rather than a mapping, because a key may occur
    several times (``/note`` or ``/db_xref``).
    """

    type: str
    location: Location
    qualifiers: tuple[Qualifier, ...] = ()

    def __post_init__(self) -> None:
        if not self.type:
            raise ValueError("a feature needs a type")
        object.__setattr__(self, "qualifiers", tuple(self.qualifiers))

    def qualifier_values(self, key: str) -> tuple[str, ...]:
        """All values stored under ``key``, in file order."""
        return tuple(q.value for q in self.qualifiers if q.key == key)

    def qualifier(self, key: str, default: str | None = None) -> str | None:
        """The first value stored under ``key``, or ``default``."""
        for q in self.qualifiers:
            if q.key == key:
                return q.value
        return default

    @property
    def label_key(self) -> str | None:
        """The qualifier the label is taken from, or ``None`` if there is none."""
        for key in _LABEL_QUALIFIERS:
            if self.qualifier(key):
                return key
        return None

    @property
    def label(self) -> str:
        """Name to show for this feature; falls back to the feature type."""
        key = self.label_key
        value = self.qualifier(key) if key else None
        return value or self.type
