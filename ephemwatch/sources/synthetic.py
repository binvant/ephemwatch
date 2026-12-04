"""Realistic simulated TESS sectors with known true transit times.

The injection-recovery tests use these sectors. Because the truth is known, the
tests can measure:

* if the timings are accurate
* if the error bars are correct
* if the anomaly checks find a problem only when there is one

Simulated effects:

* 2-min cadence, a mid-sector downlink gap and momentum-dump gaps
* white noise, correlated (AR(1)) red noise and stellar variability
* slow ramps at the start of each orbit, and flares
* orbital decay and sinusoidal TTVs
* historical timings in mixed time systems, with optional incorrect labels
"""

from __future__ import annotations

import zlib
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

import batman
import numpy as np
from numpy.typing import ArrayLike

from ..models import LightCurve, Planet, Shape, TransitMeasurement
from ..shape import t14
from ..timesys import from_bjd_tdb
from ..units import MINUTES_PER_DAY, SECONDS_PER_DAY
from .published import PublishedTiming, normalise_timings

SECTOR1_START = 2458325.30  # BJD_TDB, start of TESS sector 1 (2018-07-25)
SECTOR_LENGTH = 27.40  # days
CADENCE = 120.0 / SECONDS_PER_DAY
LABEL_MIX = [("BJD_TDB", 0.65), ("HJD_UTC", 0.20), ("BJD_UTC", 0.05), ("BJD", 0.05), ("HJD", 0.05)]


def sector_start(sector: int) -> float:
    return SECTOR1_START + (sector - 1) * SECTOR_LENGTH


@dataclass
class Truth:
    """All data for a simulated planet, with its true transit times."""

    name: str
    period: float
    t0: float  # true mid-time of epoch 0
    shape: Shape
    ra: float
    dec: float
    sectors: list[int]
    white_ppm: float
    red_ppm: float = 0.0
    red_tau_min: float = 60.0
    var_amp: float = 0.0
    var_period: float = 5.0
    flare_rate_per_day: float = 0.0
    dpdn: float = 0.0  # days per epoch
    ttv_amp: float = 0.0  # days
    ttv_period: float = 100.0  # epochs
    ttv_phase: float = 0.0
    category: str = "clean"
    meta: dict[str, Any] = field(default_factory=dict)

    def tc(self, n: ArrayLike) -> np.ndarray:
        n = np.asarray(n, float)
        return (
            self.t0
            + n * self.period
            + 0.5 * self.dpdn * n * n
            + self.ttv_amp * np.sin(2 * np.pi * n / self.ttv_period + self.ttv_phase)
        )


@dataclass
class SectorTruth:
    true_tcs: dict[int, float]  # epoch -> true mid-time, for transits inside the sector
    flare_times: np.ndarray


def _seed(*parts: object) -> int:
    return zlib.crc32("|".join(map(str, parts)).encode())


def _quality_flags(t: np.ndarray, t_start: float, rng: np.random.Generator) -> np.ndarray:
    quality = np.zeros(t.size, int)
    mid = t_start + SECTOR_LENGTH / 2
    quality[(t > mid - 0.5) & (t < mid + 0.5)] = 1  # downlink gap
    for k in np.arange(t_start + 2.5, t_start + SECTOR_LENGTH, 3.125):  # momentum dumps
        quality[(t > k) & (t < k + 20 / MINUTES_PER_DAY)] = 32
    quality[rng.random(t.size) < 0.01] = 4
    return quality


def _transit_model(truth: Truth, t: np.ndarray) -> tuple[np.ndarray, dict[int, float]]:
    T14 = t14(truth.shape, truth.period)
    model = np.ones(t.size)
    p = batman.TransitParams()
    p.per, p.rp, p.a, p.inc = truth.period, truth.shape.rp, truth.shape.a, truth.shape.inc
    p.ecc, p.w, p.limb_dark, p.u = 0.0, 90.0, "quadratic", [truth.shape.u1, truth.shape.u2]
    n0 = int(np.floor((t[0] - truth.t0) / truth.period)) - 1
    n1 = int(np.ceil((t[-1] - truth.t0) / truth.period)) + 1
    true_tcs = {}
    for n in range(n0, n1 + 1):
        tc = float(truth.tc(n))
        sel = np.abs(t - tc) < T14
        if not sel.any():
            continue
        p.t0 = tc
        model[sel] *= batman.TransitModel(p, t[sel]).light_curve(p)
        if t[0] <= tc <= t[-1]:
            true_tcs[n] = tc
    return model, true_tcs


def _red_noise(truth: Truth, n: int, rng: np.random.Generator) -> np.ndarray:
    red = np.zeros(n)
    if truth.red_ppm > 0:
        phi = np.exp(-CADENCE / (truth.red_tau_min / MINUTES_PER_DAY))
        eps = rng.normal(0, truth.red_ppm * 1e-6 * np.sqrt(1 - phi**2), n)
        red[0] = rng.normal(0, truth.red_ppm * 1e-6)
        for i in range(1, n):
            red[i] = phi * red[i - 1] + eps[i]
    return red


def simulate_lightcurve(truth: Truth, sector: int, seed: int = 0) -> tuple[LightCurve, SectorTruth]:
    """One TESS-like sector for ``truth``. The same seed always gives the same sector."""
    rng = np.random.default_rng(_seed(truth.name, sector, seed))
    t_start = sector_start(sector)
    t = np.arange(t_start, t_start + SECTOR_LENGTH, CADENCE)
    quality = _quality_flags(t, t_start, rng)
    model, true_tcs = _transit_model(truth, t)

    # astrophysical and instrumental systematics (do not change the order of the rng calls)
    mid = t_start + SECTOR_LENGTH / 2
    var = 1 + truth.var_amp * np.sin(2 * np.pi * (t - t_start) / truth.var_period + rng.uniform(0, 6.28))
    ramp = np.ones(t.size)
    for orbit_start in (t_start, mid + 0.5):
        dt = t - orbit_start
        ramp += np.where(dt > 0, rng.uniform(0, 1.5e-3) * np.exp(-dt / 0.4), 0)
    flares = np.zeros(t.size)
    flare_times = rng.uniform(t[0], t[-1], rng.poisson(truth.flare_rate_per_day * SECTOR_LENGTH))
    for ts in flare_times:
        amp = 10 ** rng.uniform(-2.7, -1.7)
        tau = rng.uniform(5, 30) / MINUTES_PER_DAY
        dt = t - ts
        flares += np.where(dt > 0, amp * np.exp(-np.clip(dt, 0, None) / tau), 0)

    white = truth.white_ppm * 1e-6
    red = _red_noise(truth, t.size, rng)
    flux = model * var * ramp * (1 + red) + flares + rng.normal(0, white, t.size)
    lc = LightCurve(
        time=t,
        flux=flux * 1000.0,
        flux_err=np.full(t.size, white * 1000.0),
        sector=sector,
        exptime_s=120.0,
        source="TESS-SPOC",
        quality=quality,
    )
    return lc, SectorTruth(true_tcs, flare_times)


class SyntheticSource:
    """A :class:`~ephemwatch.sources.base.LightCurveSource` that gives simulated light curves."""

    name = "TESS-SPOC"

    def __init__(self, truths: Sequence[Truth], seed: int = 0):
        self.truths = {t.name: t for t in truths}
        self.seed = seed
        #: The injected values for each (planet, sector) that the source gave.
        self.log: dict[tuple[str, int], SectorTruth] = {}

    def available_sectors(self) -> list[int]:
        return sorted({s for t in self.truths.values() for s in t.sectors})

    def targets_in_sector(self, sector: int, planets: Sequence[Planet]) -> list[Planet]:
        return [p for p in planets if p.name in self.truths and sector in self.truths[p.name].sectors]

    def get_lightcurve(self, planet: Planet, sector: int) -> LightCurve | None:
        lc, info = simulate_lightcurve(self.truths[planet.name], sector, self.seed)
        self.log[(planet.name, sector)] = info
        return lc


# --------------------------------------------------------------------------- #
def make_history(
    truth: Truth, rng: np.random.Generator, n_refs: int, mislabel: bool = False
) -> tuple[Planet, list[PublishedTiming]]:
    """Make discovery-era timings from a few 'papers', and the catalog ephemeris
    that these papers give.

    Return (catalog Planet, rows). Each row is as published: tc in the time system
    of the paper, err, label and reference. With ``mislabel``, the last paper gives
    BJD_UTC values with the label BJD_TDB.
    """
    rows: list[PublishedTiming] = []
    data = []
    disc_epoch_span = int(rng.uniform(150, 900))
    for r in range(n_refs):
        label = str(rng.choice([name for name, _ in LABEL_MIX], p=[w for _, w in LABEL_MIX]))
        n_center = int(rng.integers(0, disc_epoch_span))
        npts = int(rng.integers(2, 7))
        err_s = rng.uniform(25, 120)
        ref = f"paper{r + 1}"
        bad = mislabel and r == n_refs - 1
        if bad:
            label = "BJD_TDB"  # the label says TDB ...
        for n in n_center + rng.integers(-15, 16, npts):
            meas = float(truth.tc(n)) + rng.normal(0, err_s / SECONDS_PER_DAY)
            if bad:  # ... but the values are BJD_UTC
                val = float(from_bjd_tdb([meas], "BJD_UTC")[0])
            else:
                val = float(from_bjd_tdb([meas], label, truth.ra, truth.dec)[0])
            rows.append((val, err_s / SECONDS_PER_DAY, label, ref))
            data.append((n, meas, err_s / SECONDS_PER_DAY))
    n_arr = np.array([d[0] for d in data], float)
    y = np.array([d[1] for d in data])
    s = np.array([d[2] for d in data])
    A = np.stack([np.ones_like(n_arr), n_arr], 1)
    cov = np.linalg.inv(A.T @ (A / s[:, None] ** 2))
    th = cov @ (A.T @ (y / s**2))
    err_scale = float(rng.choice([0.5, 1.0, 1.0, 2.0]))  # catalogs give incorrect errors
    planet = Planet(
        name=truth.name,
        period=float(th[1]),
        t0=float(th[0]),
        period_err=float(np.sqrt(cov[1, 1]) * err_scale),
        t0_err=float(np.sqrt(cov[0, 0]) * err_scale),
        duration=t14(truth.shape, truth.period) * rng.uniform(0.9, 1.1),
        depth=truth.shape.rp**2 * rng.uniform(0.85, 1.15),
        ra=truth.ra,
        dec=truth.dec,
    )
    return planet, rows


def history_measurements(planet: Planet, rows: Sequence[PublishedTiming]) -> list[TransitMeasurement]:
    return normalise_timings(planet, rows)
