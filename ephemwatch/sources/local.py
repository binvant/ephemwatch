"""Light curves from local FITS files.

The files are SPOC light-curve files or the simplified TIME/FLUX/FLUX_ERR/QUALITY
tables of the transit-timing project.
"""

from __future__ import annotations

import numpy as np
from astropy.io import fits

from ..models import LightCurve, Planet
from ..timesys import to_bjd_tdb


def read_fits_lightcurve(
    path: str, sector: int, time_label: str = "BTJD_TDB", exptime_s: float | None = None
) -> LightCurve:
    with fits.open(path) as hdul:
        hdr0 = hdul[0].header
        data = hdul[1].data
        hdr1 = hdul[1].header
        names = [n.upper() for n in data.columns.names]
        flux_col = "PDCSAP_FLUX" if "PDCSAP_FLUX" in names else "FLUX"
        err_col = "PDCSAP_FLUX_ERR" if "PDCSAP_FLUX_ERR" in names else "FLUX_ERR"
        time = np.array(data["TIME"], float)
        flux = np.array(data[flux_col], float)
        err = np.array(data[err_col], float)
        quality = np.array(data["QUALITY"], int) if "QUALITY" in names else None
        if exptime_s is None:
            td = hdr1.get("TIMEDEL")
            exptime_s = float(td) * 86400 if td else float(np.nanmedian(np.diff(time)) * 86400)
        sector = int(hdr0.get("SECTOR", sector))
    good = np.isfinite(time)
    bjd, _ = to_bjd_tdb(time[good], time_label)
    full = np.full(time.size, np.nan)
    full[good] = bjd
    return LightCurve(
        time=full,
        flux=flux,
        flux_err=err,
        sector=sector,
        exptime_s=exptime_s,
        source="TESS-SPOC",
        quality=quality,
    )


class LocalSource:
    name = "TESS-SPOC"

    def __init__(self, files: dict[tuple[str, int], str], time_label: str = "BTJD_TDB"):
        self.files = files
        self.time_label = time_label

    def available_sectors(self) -> list[int]:
        return sorted({s for _, s in self.files})

    def targets_in_sector(self, sector: int, planets: list[Planet]) -> list[Planet]:
        return [p for p in planets if (p.name, sector) in self.files]

    def get_lightcurve(self, planet: Planet, sector: int) -> LightCurve | None:
        path = self.files.get((planet.name, sector))
        return None if path is None else read_fits_lightcurve(path, sector, self.time_label)
