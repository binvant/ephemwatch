"""The interface every light-curve source implements.

The pipeline depends only on this protocol, so it cannot tell live TESS data
(:mod:`.mast`) from local files (:mod:`.local`) or simulations
(:mod:`.synthetic`). That is what makes the whole pipeline testable offline.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Protocol, runtime_checkable

from ..models import LightCurve, Planet


@runtime_checkable
class LightCurveSource(Protocol):
    """A provider of per-sector light curves."""

    #: Recorded as the ``source`` of every timing measured from this provider.
    name: str

    def available_sectors(self) -> list[int]:
        """Sectors for which data can be requested now."""
        ...

    def targets_in_sector(self, sector: int, planets: Sequence[Planet]) -> list[Planet]:
        """The subset of ``planets`` observed in ``sector``."""
        ...

    def get_lightcurve(self, planet: Planet, sector: int) -> LightCurve | None:
        """Light curve with times in BJD_TDB, or None if unavailable."""
        ...


class NullSource:
    """A source with no light curves (for ephemeris-only work on stored timings)."""

    name = "TESS-SPOC"

    def available_sectors(self) -> list[int]:
        return []

    def targets_in_sector(self, sector: int, planets: Sequence[Planet]) -> list[Planet]:
        return []

    def get_lightcurve(self, planet: Planet, sector: int) -> LightCurve | None:
        return None
