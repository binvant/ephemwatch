"""Time-system normalization. All times in the pipeline are BJD_TDB.

Published transit times have labels such as "BJD", "BJD_TDB", "HJD", "HJD_UTC",
"BJD TDB" and even "HJD_TBD". If you mix them without a record, the result has
errors of approximately 1 minute. These errors look the same as real timing variations
(Eastman et al. 2010). This module parses labels strictly, records each
assumption and refuses labels that it does not know.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

import astropy.units as u
import numpy as np
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time, TimeDelta
from astropy.utils import iers
from numpy.typing import ArrayLike

# Do not connect to the network from inside the pipeline.
iers.conf.auto_download = False
iers.conf.auto_max_age = None

BTJD_OFFSET = 2457000.0
_GEOCENTER = EarthLocation.from_geocentric(0 * u.m, 0 * u.m, 0 * u.m)

_FRAMES = {"BJD", "HJD", "JD", "BTJD"}
_SCALES = {"TDB": "tdb", "TT": "tt", "TDT": "tt", "UTC": "utc"}
_TYPOS = {"TBD": "TDB", "TBJD": "BTJD"}
_DEFAULT_SCALE = {"BJD": "TDB", "BTJD": "TDB", "HJD": "UTC", "JD": "UTC"}


class TimeSystemError(ValueError):
    pass


@dataclass(frozen=True)
class TimeLabel:
    frame: str  # BJD | HJD | JD | BTJD
    scale: str  # TDB | TT | UTC
    assumed: bool  # True if the label did not give the scale and the parser assumed it
    original: str

    @property
    def canonical(self) -> str:
        return f"{self.frame}_{self.scale}"


def parse_label(label: str) -> TimeLabel:
    """Parse a free-text time-system label. Raise TimeSystemError if the label is unknown."""
    if label is None:
        raise TimeSystemError("the time-system label is empty")
    raw = str(label).strip()
    tokens = [t for t in re.split(r"[\s_/\-()]+", raw.upper()) if t]
    tokens = [_TYPOS.get(t, t) for t in tokens]
    frames = [t for t in tokens if t in _FRAMES]
    scales = [t for t in tokens if t in _SCALES]
    unknown = [t for t in tokens if t not in _FRAMES and t not in _SCALES]
    if len(frames) != 1 or len(scales) > 1 or unknown:
        raise TimeSystemError(f"unknown time-system label {raw!r}")
    frame = frames[0]
    if scales:
        scale = "TT" if scales[0] == "TDT" else scales[0]
        assumed = False
    else:
        scale = _DEFAULT_SCALE[frame]
        assumed = True
    return TimeLabel(frame=frame, scale=scale, assumed=assumed, original=raw)


def _coord(ra: float | None, dec: float | None) -> SkyCoord:
    if ra is None or dec is None or not np.isfinite(ra) or not np.isfinite(dec):
        raise TimeSystemError("the target coordinates are necessary for this conversion")
    return SkyCoord(ra * u.deg, dec * u.deg)


def _ltt(t: Time, coord: SkyCoord, kind: str) -> TimeDelta:
    return t.light_travel_time(coord, kind, ephemeris="builtin")


def to_bjd_tdb(
    times: ArrayLike, label: str, ra: float | None = None, dec: float | None = None
) -> tuple[np.ndarray, TimeLabel]:
    """Convert times with the given label to BJD_TDB.

    Return (bjd_tdb_array, TimeLabel). The TimeLabel tells the caller if the
    function assumed a scale, so the caller can record it as provenance. For HJD
    and JD, the target coordinates (degrees) are necessary.
    """
    lab = parse_label(label)
    t = np.atleast_1d(np.asarray(times, dtype=float))
    if lab.frame == "BTJD":
        t = t + BTJD_OFFSET
        frame = "BJD"
    else:
        frame = lab.frame
    scale = _SCALES[lab.scale]

    if frame == "BJD":
        out = t if scale == "tdb" else Time(t, format="jd", scale=scale).tdb.jd
        return out, lab

    coord = _coord(ra, dec)
    if frame == "HJD":
        # Remove the heliocentric correction. One fixed-point iteration is enough,
        # because the correction changes by << 1 ms between iterations.
        jd = t.copy()
        for _ in range(2):
            tt = Time(jd, format="jd", scale=scale, location=_GEOCENTER)
            jd = t - _ltt(tt, coord, "heliocentric").to_value(u.day)
    else:  # plain JD: use the geocenter (the site is unknown, so the error is <= 21 ms)
        jd = t
    tt = Time(jd, format="jd", scale=scale, location=_GEOCENTER)
    out = (tt.tdb + _ltt(tt, coord, "barycentric")).jd
    return out, lab


def from_bjd_tdb(
    bjd_tdb: ArrayLike, label: str, ra: float | None = None, dec: float | None = None
) -> np.ndarray:
    """Inverse of to_bjd_tdb. The tests use it to make realistic test data."""
    lab = parse_label(label)
    b = np.atleast_1d(np.asarray(bjd_tdb, dtype=float))
    scale = _SCALES[lab.scale]
    if lab.frame in ("BJD", "BTJD"):
        out = b if scale == "tdb" else getattr(Time(b, format="jd", scale="tdb"), scale).jd
        return out - BTJD_OFFSET if lab.frame == "BTJD" else out
    coord = _coord(ra, dec)
    jd_tdb = b.copy()
    for _ in range(2):
        tt = Time(jd_tdb, format="jd", scale="tdb", location=_GEOCENTER)
        jd_tdb = b - _ltt(tt, coord, "barycentric").to_value(u.day)
    tt = Time(jd_tdb, format="jd", scale="tdb", location=_GEOCENTER)
    in_scale = getattr(tt, scale)
    if lab.frame == "JD":
        return in_scale.jd
    return (in_scale + _ltt(tt, coord, "heliocentric")).jd
