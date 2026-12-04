"""Transit geometry, the batman model wrapper, and the per-sector shape fit."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import batman
import numpy as np
from scipy.optimize import least_squares, minimize_scalar

from .models import LightCurve, Shape
from .units import SECONDS_PER_DAY

_ROBUST_SIGMA = 1.4826
_LONG_CADENCE_S = 300.0  # for longer exposures, integrate the model over the exposure


# --------------------------------------------------------------------------- #
# Geometry (circular orbits)
# --------------------------------------------------------------------------- #
def t14(shape: Shape, period: float) -> float:
    """Total transit duration (first to fourth contact)."""
    k, a, b = shape.rp, shape.a, shape.b
    si = np.sin(np.radians(shape.inc))
    arg = np.sqrt(max((1 + k) ** 2 - b**2, 0.0)) / (a * si)
    return float(period / np.pi * np.arcsin(min(arg, 1.0)))


def t23(shape: Shape, period: float) -> float:
    """Full-transit duration (second to third contact). The value is 0 for a grazing transit."""
    k, a, b = shape.rp, shape.a, shape.b
    if (1 - k) ** 2 <= b**2:
        return 0.0
    si = np.sin(np.radians(shape.inc))
    arg = np.sqrt((1 - k) ** 2 - b**2) / (a * si)
    return float(period / np.pi * np.arcsin(min(arg, 1.0)))


def ingress_duration(shape: Shape, period: float) -> float:
    return 0.5 * (t14(shape, period) - t23(shape, period))


def shape_from_duration(
    period: float, duration: float, depth: float, b: float = 0.3, ld: tuple[float, float] = (0.40, 0.20)
) -> Shape:
    """Approximate shape from the catalog duration and depth. Use it only as a start value."""
    k = float(np.sqrt(max(depth, 1e-6)))
    b = min(b, 0.9 * (1 + k))
    s = np.sin(np.pi * min(duration / period, 0.45))
    asini = np.sqrt(max((1 + k) ** 2 - b**2, 1e-6)) / s
    a = float(np.hypot(asini, b))
    inc = float(np.degrees(np.arctan2(asini, b)))
    return Shape(rp=k, a=max(a, 1.2), inc=inc, u1=ld[0], u2=ld[1])


def _shape_from_params(k: float, a: float, b: float, template: Shape) -> Shape:
    return Shape(
        rp=float(k), a=float(a), inc=float(np.degrees(np.arccos(b / a))), u1=template.u1, u2=template.u2
    )


# --------------------------------------------------------------------------- #
# Model wrapper
# --------------------------------------------------------------------------- #
class WindowModel:
    """batman model on a fixed time array. Only tc (or the shape) changes."""

    def __init__(self, t: np.ndarray, shape: Shape, period: float, exptime_s: float = 120.0):
        p = batman.TransitParams()
        p.t0 = float(np.median(t))
        p.per = float(period)
        p.rp = shape.rp
        p.a = shape.a
        p.inc = shape.inc
        p.ecc = 0.0
        p.w = 90.0
        p.limb_dark = "quadratic"
        p.u = [shape.u1, shape.u2]
        self.params = p
        t = np.asarray(t, float)
        if exptime_s > _LONG_CADENCE_S:
            ss = max(3, round(exptime_s / 120.0))
            self.model = batman.TransitModel(
                p, t, supersample_factor=ss, exp_time=exptime_s / SECONDS_PER_DAY
            )
        else:
            self.model = batman.TransitModel(p, t)

    def flux(self, tc: float) -> np.ndarray:
        self.params.t0 = float(tc)
        return self.model.light_curve(self.params)

    def set_shape(self, shape: Shape) -> None:
        self.params.rp = shape.rp
        self.params.a = shape.a
        self.params.inc = shape.inc
        self.params.u = [shape.u1, shape.u2]


# --------------------------------------------------------------------------- #
# Per-sector shape fit
# --------------------------------------------------------------------------- #
@dataclass
class ShapeFit:
    shape: Shape
    dt: float  # mean offset of observed transits from the prior prediction (days)
    snr: float  # stacked signal-to-noise
    refit: bool  # False: the fit kept the prior shape


def _detrended_windows(
    lc: LightCurve,
    predictions: Sequence[tuple[float, float]],
    shape: Shape,
    period: float,
    half_width_durations: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
    """Cut a window around each predicted transit and divide by a linear out-of-transit baseline.

    Return the stacked (t_rel, f, e).
    """
    T14 = t14(shape, period)
    rel, ff, ee = [], [], []
    for tc_pred, sig in predictions:
        hw = half_width_durations * T14 + min(3 * sig, T14)
        sel = np.abs(lc.time - tc_pred) < hw
        if sel.sum() < 20:
            continue
        t, f, e = lc.time[sel], lc.flux[sel], lc.flux_err[sel]
        oot = np.abs(t - tc_pred) > 0.6 * T14 + 2 * sig
        if oot.sum() < 10:
            continue
        coef = np.polyfit(t[oot] - tc_pred, f[oot], 1, w=1 / e[oot])
        base = np.polyval(coef, t - tc_pred)
        rel.append(t - tc_pred)
        ff.append(f / base)
        ee.append(e / base)
    if not rel:
        return None
    return np.concatenate(rel), np.concatenate(ff), np.concatenate(ee)


def fit_shape(
    lc: LightCurve,
    predictions: Sequence[tuple[float, float]],
    shape0: Shape,
    period: float,
    *,
    half_width_durations: float = 1.5,
    min_snr: float = 30.0,
    exptime_s: float = 120.0,
) -> ShapeFit:
    """Fit one transit shape and one timing shift to all transits in a sector.

    ``predictions`` contains (tc_pred, sigma_pred) pairs. If the stacked signal is
    weaker than ``min_snr``, or if the fit is not physically possible, keep ``shape0``.
    """
    stacked = _detrended_windows(lc, predictions, shape0, period, half_width_durations)
    if stacked is None:
        return ShapeFit(shape0, 0.0, 0.0, refit=False)
    t, f, e = stacked
    T14 = t14(shape0, period)
    wm = WindowModel(t, shape0, period, exptime_s)

    def chi2_dt(dt: float) -> float:
        return float(np.sum(((f - wm.flux(dt)) / e) ** 2))

    res = minimize_scalar(chi2_dt, bounds=(-0.5 * T14, 0.5 * T14), method="bounded", options={"xatol": 1e-6})
    dt = float(res.x)
    m = wm.flux(dt)
    depth = float(1 - m.min())
    noise = _ROBUST_SIGMA * np.median(np.abs(f[np.abs(t - dt) > 0.6 * T14] - 1))
    n_in = int(np.sum(np.abs(t - dt) < 0.5 * T14))
    snr = float(depth / max(noise, 1e-9) * np.sqrt(max(n_in, 1)))
    if snr < min_snr:
        return ShapeFit(shape0, dt, snr, refit=False)

    k0 = shape0.rp

    def resid(x: np.ndarray) -> np.ndarray:
        dt_, k, loga, b = x
        a = np.exp(loga)
        if b >= a:
            return np.full_like(f, 1e3)
        wm.set_shape(_shape_from_params(k, a, b, shape0))
        return (f - wm.flux(dt_)) / e

    lo = np.array([-0.5 * T14, max(0.2 * k0, 0.003), np.log(1.2), 0.0])
    hi = np.array([0.5 * T14, min(3.0 * k0, 0.6), np.log(400.0), 1.2])
    x0 = np.clip([dt, k0, np.log(shape0.a), min(shape0.b, 0.9)], lo + 1e-9, hi - 1e-9)
    try:
        sol = least_squares(resid, x0, bounds=(lo, hi), x_scale=[T14 / 50, k0 / 10, 0.05, 0.05])
    except (ValueError, np.linalg.LinAlgError):  # pragma: no cover - defensive
        return ShapeFit(shape0, dt, snr, refit=False)
    dt_, k, loga, b = sol.x
    shape = _shape_from_params(k, float(np.exp(loga)), b, shape0)
    # Sanity limit: the fitted duration must be between 0.5 and 2 times the prior duration.
    if not 0.5 < t14(shape, period) / T14 < 2.0:
        return ShapeFit(shape0, dt, snr, refit=False)
    return ShapeFit(shape, float(dt_), snr, refit=True)
