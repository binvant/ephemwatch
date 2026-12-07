"""Live TESS data from MAST (SPOC 2-minute light curves).

The live tests in ``validation/run_live.py`` run this module against the real
archive on a GitHub runner (the ``live-archives`` workflow). They make sure that
the light curves agree with the reference files of Ivshina & Winn (2022).
"""

from __future__ import annotations

import importlib
import logging
import tempfile
import time
from collections.abc import Callable, Sequence
from types import ModuleType
from typing import Any, TypeVar

import numpy as np

from ..models import LightCurve, Planet
from ..timesys import BTJD_OFFSET

_QUERY_CHUNK = 400  # TIC IDs per MAST query
_SECTOR_1_START_JD = 2458324.5  # 2018-07-25, the start of TESS sector 1
_SECTOR_DAYS = 27.4  # mean length of a sector
_RELEASE_LAG_SECTORS = 3  # SPOC light curves come to MAST some weeks after a sector ends
_UNIX_EPOCH_JD = 2440587.5
# Names of exception classes for network faults that can go away when you try again.
# astroquery.exceptions.TimeoutError is not the builtin TimeoutError. Because of this,
# the check uses names.
_TRANSIENT_NAMES = {
    "TimeoutError",
    "ConnectionError",
    "ProtocolError",
    "RemoteDisconnected",
    "ReadTimeout",
    "ConnectTimeout",
    "ChunkedEncodingError",
    "RemoteServiceError",  # astroquery: "Request failed" from the MAST portal
}

log = logging.getLogger(__name__)
T = TypeVar("T")


class MastDownloadError(ConnectionError):
    """MAST did not complete a download. The next attempt can succeed."""


def is_transient(ex: BaseException) -> bool:
    """Return True for a network fault that can go away when you try again.

    The function also examines the chained causes of the exception, and HTTP status
    codes of 500 or more.
    """
    e: BaseException | None = ex
    for _ in range(5):
        if e is None:
            return False
        if isinstance(e, ConnectionError | TimeoutError):
            return True
        if any(c.__name__ in _TRANSIENT_NAMES for c in type(e).__mro__):
            return True
        if getattr(getattr(e, "response", None), "status_code", 0) >= 500:
            return True
        e = e.__cause__ or e.__context__
    return False


def with_retries(
    fn: Callable[..., T],
    *args: Any,
    attempts: int = 3,
    delay_s: float = 15.0,
    sleep: Callable[[float], None] = time.sleep,
    **kwargs: Any,
) -> T:
    """Call ``fn``. If it fails with a transient network fault, call it again.

    The wait before each new attempt is ``delay_s``, then 4 times longer each time.
    Other exceptions, and the fault of the last attempt, go to the caller.
    """
    for i in range(attempts):
        try:
            return fn(*args, **kwargs)
        except Exception as ex:
            if i == attempts - 1 or not is_transient(ex):
                raise
            wait = delay_s * 4**i
            log.warning("%s: %s. Attempt %d of %d in %.0f s.", type(ex).__name__, ex, i + 2, attempts, wait)
            sleep(wait)
    raise AssertionError("unreachable")


def estimate_latest_sector(now_jd: float) -> int:
    """Estimate the newest sector with SPOC light curves on MAST from the date."""
    elapsed = int((now_jd - _SECTOR_1_START_JD) / _SECTOR_DAYS) + 1
    return max(1, elapsed - _RELEASE_LAG_SECTORS)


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
        *,
        known_max: int | None = None,
        now_jd: float | None = None,
        retries: int = 3,
        retry_delay_s: float = 15.0,
    ):
        self.exptime = exptime
        self.first_sector = first_sector
        self.max_probe_ahead = max_probe_ahead
        self.known_max = known_max
        self.now_jd = now_jd
        self.retries = retries
        self.retry_delay_s = retry_delay_s

    def _retry(self, fn: Callable[..., T], *args: Any, **kwargs: Any) -> T:
        return with_retries(fn, *args, attempts=self.retries, delay_s=self.retry_delay_s, **kwargs)

    def _sector_has_data(self, sector: int) -> bool:
        n = self._retry(
            _observations().query_criteria_count,
            obs_collection="TESS",
            provenance_name="SPOC",
            dataproduct_type="timeseries",
            sequence_number=sector,
        )
        return bool(n > 0)

    def available_sectors(self) -> list[int]:
        """Return all sectors up to the newest sector with SPOC light curves on MAST.

        The search starts at ``known_max``. If ``known_max`` is not set, the search
        starts near the sector that the date predicts, so it uses only a few queries.
        The search does not stop at a few empty sector numbers in sequence.
        """
        latest = self.known_max or self._last_sector_with_data(self._estimate())
        probe, misses = latest + 1, 0
        while misses < self.max_probe_ahead:
            if self._sector_has_data(probe):
                latest, misses = probe, 0
            else:
                misses += 1
            probe += 1
        return list(range(self.first_sector, latest + 1))

    def _estimate(self) -> int:
        now = self.now_jd if self.now_jd is not None else time.time() / 86400.0 + _UNIX_EPOCH_JD
        return estimate_latest_sector(now)

    def _last_sector_with_data(self, guess: int) -> int:
        """Return a sector with data at or below ``guess``. The step doubles after each miss."""
        sector, step = max(guess, self.first_sector), 1
        while sector >= self.first_sector:
            if self._sector_has_data(sector):
                return sector
            sector -= step
            step *= 2
        return self.first_sector - 1

    def targets_in_sector(self, sector: int, planets: Sequence[Planet]) -> list[Planet]:
        by_tic = {str(p.tic): p for p in planets if p.tic}
        tics = list(by_tic)
        found: set[str] = set()
        for i in range(0, len(tics), _QUERY_CHUNK):
            obs = self._retry(
                _observations().query_criteria,
                obs_collection="TESS",
                provenance_name="SPOC",
                dataproduct_type="timeseries",
                sequence_number=sector,
                target_name=tics[i : i + _QUERY_CHUNK],
            )
            found.update(str(t) for t in obs["target_name"])
        return [by_tic[t] for t in tics if t in found]

    def get_lightcurve(self, planet: Planet, sector: int) -> LightCurve | None:
        return self._retry(self._get_lightcurve_once, planet, sector)

    def _get_lightcurve_once(self, planet: Planet, sector: int) -> LightCurve | None:
        lk = _optional("lightkurve")
        sr = lk.search_lightcurve(
            f"TIC {planet.tic}", mission="TESS", author="SPOC", sector=sector, exptime=self.exptime
        )
        if len(sr) == 0:
            return None
        # Do not use SearchResult.download(): it replaces sys.stdout while it runs, and
        # parallel downloads then write to a closed file. These two steps are the same
        # as download(), but each call has its own directory.
        row = sr.table[:1]
        with tempfile.TemporaryDirectory(prefix="ephemwatch-") as tmp:
            got = _observations().download_products(row, mrp_only=False, download_dir=tmp)[0]
            if got["Status"] != "COMPLETE":
                raise MastDownloadError(f"MAST download of {row['dataURI'][0]} failed: {got['Message']}")
            # quality_bitmask="default" removes the flagged cadences.
            lc = lk.read(got["Local Path"], flux_column="pdcsap_flux", quality_bitmask="default")
            return LightCurve(
                time=np.asarray(lc.time.value, float) + BTJD_OFFSET,  # SPOC TIME is BTJD (TDB)
                flux=_as_array(lc.flux),
                flux_err=_as_array(lc.flux_err),
                sector=sector,
                exptime_s=float(self.exptime),
                source=self.name,
                quality=None,
            )
