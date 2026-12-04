"""Live TESS data from MAST (SPOC 2-minute light curves).

NOTE: This module must have network access to MAST. Nobody ran it against the
live archive yet, because MAST was not reachable from the build environment.
The tests for the pipeline after this module use
:class:`~ephemwatch.sources.local.LocalSource` and
:class:`~ephemwatch.sources.synthetic.SyntheticSource`. These classes implement
the same :class:`~ephemwatch.sources.base.LightCurveSource` protocol.
"""

from __future__ import annotations

import importlib
from collections.abc import Sequence
from types import ModuleType
from typing import Any

import numpy as np

from ..models import LightCurve, Planet
from ..timesys import BTJD_OFFSET

_QUERY_CHUNK = 400  # TIC IDs per MAST query


def _optional(module: str) -> ModuleType:
    """Import an optional dependency. If it is not installed, raise an error that tells how to install it."""
    try:
        return importlib.import_module(module)
    except ImportError as ex:  # pragma: no cover - depends on environment
        raise ImportError(
            f"{module} is necessary for live TESS data. Install it: pip install 'ephemwatch[mast]'"
        ) from ex


def _observations() -> Any:
    return _optional("astroquery.mast").Observations


def _as_array(q: Any) -> np.ndarray:
    v = q.value
    return np.asarray(v.filled(np.nan) if hasattr(v, "filled") else v, float)


class MastSource:
    """SPOC light curves from MAST.

    ``known_max`` is the highest sector that the pipeline processed. The search for
    new sectors starts after it, so a daily poll uses only a few queries.
    """

    name = "TESS-SPOC"

    def __init__(
        self,
        exptime: int = 120,
        first_sector: int = 1,
        max_probe_ahead: int = 4,
        known_max: int | None = None,
    ):
        self.exptime = exptime
        self.first_sector = first_sector
        self.max_probe_ahead = max_probe_ahead
        self.known_max = known_max

    @staticmethod
    def _sector_has_data(sector: int) -> bool:
        n = _observations().query_criteria_count(
            obs_collection="TESS",
            provenance_name="SPOC",
            dataproduct_type="timeseries",
            sequence_number=sector,
        )
        return bool(n > 0)

    def available_sectors(self) -> list[int]:
        """Return all sectors up to the newest sector with SPOC light curves on MAST.

        The search does not stop at a few empty sector numbers in sequence.
        """
        latest = self.known_max or (self.first_sector - 1)
        probe, misses = latest + 1, 0
        while misses < self.max_probe_ahead:
            if self._sector_has_data(probe):
                latest, misses = probe, 0
            else:
                misses += 1
            probe += 1
        return list(range(self.first_sector, latest + 1))

    def targets_in_sector(self, sector: int, planets: Sequence[Planet]) -> list[Planet]:
        by_tic = {str(p.tic): p for p in planets if p.tic}
        tics = list(by_tic)
        found: set[str] = set()
        for i in range(0, len(tics), _QUERY_CHUNK):
            obs = _observations().query_criteria(
                obs_collection="TESS",
                provenance_name="SPOC",
                dataproduct_type="timeseries",
                sequence_number=sector,
                target_name=tics[i : i + _QUERY_CHUNK],
            )
            found.update(str(t) for t in obs["target_name"])
        return [by_tic[t] for t in tics if t in found]

    def get_lightcurve(self, planet: Planet, sector: int) -> LightCurve | None:
        lk = _optional("lightkurve")
        sr = lk.search_lightcurve(
            f"TIC {planet.tic}", mission="TESS", author="SPOC", sector=sector, exptime=self.exptime
        )
        if len(sr) == 0:
            return None
        # quality_bitmask="default" removes the flagged cadences.
        lc = sr[0].download(flux_column="pdcsap_flux", quality_bitmask="default")
        return LightCurve(
            time=np.asarray(lc.time.value, float) + BTJD_OFFSET,  # SPOC TIME is BTJD (TDB)
            flux=_as_array(lc.flux),
            flux_err=_as_array(lc.flux_err),
            sector=sector,
            exptime_s=float(self.exptime),
            source=self.name,
            quality=None,
        )
