"""The interface that each light-curve source implements.

The pipeline uses only this protocol, so it does not know if its data come from
live TESS (:mod:`.mast`), local files (:mod:`.local`) or simulations
(:mod:`.synthetic`). Because of this, the tests can run the full pipeline offline.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Protocol, runtime_checkable

from ..models import LightCurve, Planet


@runtime_checkable
class LightCurveSource(Protocol):
    """A provider of light curves, one for each sector."""

    #: The ``source`` value of each timing that the pipeline measures from this provider.
    name: str

    def available_sectors(self) -> list[int]:
        """Sectors that have data available now."""
        ...

    def targets_in_sector(self, sector: int, planets: Sequence[Planet]) -> list[Planet]:
        """The subset of ``planets`` observed in ``sector``."""
        ...

    def get_lightcurve(self, planet: Planet, sector: int) -> LightCurve | None:
        """Light curve with times in BJD_TDB, or None if there is no light curve."""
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
