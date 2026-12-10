"""What is currently selected, shared by the map, the sequence view and the table."""

from __future__ import annotations

from PySide6.QtCore import QObject, Signal

from core.model import Location


class Selection(QObject):
    """A selected stretch of the sequence, and the feature it belongs to, if any.

    Every view shows this one selection and changes it through the methods here, which
    is what keeps the views in step.
    """

    changed = Signal()

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._location: Location | None = None
        self._feature_index: int | None = None

    @property
    def location(self) -> Location | None:
        return self._location

    @property
    def feature_index(self) -> int | None:
        """Index into the record's features, or ``None`` for a free range or nothing."""
        return self._feature_index

    def select_feature(self, index: int, location: Location) -> None:
        self._set(location, index)

    def select_range(self, start: int, end: int) -> None:
        """Select the bases ``start`` up to, not including, ``end`` (0-based)."""
        self._set(Location.simple(start, end), None)

    def select_location(self, location: Location) -> None:
        """Select any stretch that is not a feature, for example a search hit."""
        self._set(location, None)

    def clear(self) -> None:
        self._set(None, None)

    def _set(self, location: Location | None, feature_index: int | None) -> None:
        if location == self._location and feature_index == self._feature_index:
            return
        self._location = location
        self._feature_index = feature_index
        self.changed.emit()
