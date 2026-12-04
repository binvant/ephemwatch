"""Mid-time of a single transit, with correct error bars.

Method
------
* Model: flux = polynomial_baseline(t) x transit(t; tc). The transit shape is fixed.
* For a given tc, the baseline coefficients are linear, so weighted least
  squares solves them exactly. The result is a *profile* chi^2(tc), which
  includes the covariance of the baseline and the timing automatically.
* A dense grid search finds tc, and a bounded refinement then improves it. A grid
  search does not stop in a local minimum.
* The 1-sigma interval is the larger of two widths. Width (a) is the interval
  where the profile chi^2 increases by 1. Width (b) is the width of the full
  gridded likelihood. Width (b) is robust near the detection limit, where the likelihood can have
  more than one peak.
* The function then rescales the interval to the measured scatter. It also
  increases the interval by the time-averaging "beta" factor for correlated
  (red) noise (Pont et al. 2006, Winn et al. 2008).
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq, minimize_scalar

from .config import FitConfig
from .models import Shape
from .shape import WindowModel, ingress_duration, t14
from .units import MINUTES_PER_DAY, SECONDS_PER_DAY

_MIN_POINTS = 15  # fewer points than this in the window: no fit
_MIN_DOF_FOR_RESCALE_DOWN = 50  # enough points to trust the measured scatter
_ROBUST_SIGMA = 1.4826  # MAD -> Gaussian sigma


@dataclass
class TransitFit:
    ok: bool
    tc: float = np.nan
    tc_err: float = np.inf
    tc_err_white: float = np.inf
    chi2_red: float = np.nan
    beta: float = np.nan
    baseline_order: int = -1
    depth_scale: float = np.nan
    depth_scale_err: float = np.nan
    snr: float = np.nan
    n_points: int = 0
    n_in: int = 0
    n_pre: int = 0
    n_post: int = 0
    n_ingress: int = 0
    n_egress: int = 0
    coverage: float = 0.0
    max_gap_fraction: float = 1.0
    n_clipped: int = 0
    duration: float = np.nan
    error: str = ""

    _METRICS = (
        "chi2_red", "beta", "baseline_order", "depth_scale", "depth_scale_err", "snr", "n_points",
        "n_in", "n_pre", "n_post", "n_ingress", "n_egress", "coverage", "max_gap_fraction",
        "n_clipped", "tc_err_white",
    )  # fmt: skip

    def metrics(self) -> dict[str, float]:
        """Diagnostics that the store keeps with each measurement, for audits and gates."""
        return {k: float(getattr(self, k)) for k in self._METRICS}


# --------------------------------------------------------------------------- #
# Helpers
# --------------------------------------------------------------------------- #
def beta_factor(resid: np.ndarray, cadence_days: float, bins_minutes: Sequence[float]) -> float:
    """Red-noise factor (>= 1).

    This is the ratio of the scatter of the binned residuals to the scatter that
    white noise gives. It is the time-averaging method of Winn et al. (2008).
    """
    n = resid.size
    s1 = np.std(resid)
    if n < 20 or s1 == 0:
        return 1.0
    betas = []
    for minutes in bins_minutes:
        nb = round(minutes / (cadence_days * MINUTES_PER_DAY))
        if nb < 2:
            continue
        m = n // nb
        if m < 4:
            continue
        means = resid[: m * nb].reshape(m, nb).mean(axis=1)
        expected = s1 / np.sqrt(nb) * np.sqrt(m / (m - 1.0))
        betas.append(np.std(means) / expected)
    return float(max(1.0, np.median(betas))) if betas else 1.0


class _Profile:
    """Profile chi^2(tc). The polynomial baseline has an analytic solution."""

    def __init__(self, t: np.ndarray, f: np.ndarray, e: np.ndarray, wm: WindowModel, tref: float):
        self.t, self.f, self.e, self.wm, self.tref = t, f, e, wm, tref
        self.mask = np.ones_like(t, dtype=bool)

    def solve(self, tc: float, order: int) -> tuple[float, np.ndarray, np.ndarray, np.ndarray]:
        """Return (chi2, full model, transit model, baseline) at this tc."""
        m = self.wm.flux(tc)
        x = self.t - self.tref
        V = np.vander(x, order + 1, increasing=True)
        X = V * m[:, None]
        w = self.mask / self.e
        coef, *_ = np.linalg.lstsq(X * w[:, None], self.f * w, rcond=None)
        model = X @ coef
        chi2 = float(np.sum(((self.f - model) * w) ** 2))
        return chi2, model, m, V @ coef

    def chi2(self, tc: float, order: int) -> float:
        return self.solve(tc, order)[0]


class _TimingSearch:
    """Find the mid-time for each baseline order: a dense grid, then a bounded Brent refinement.

    Keep the chi^2 grid of each order for the likelihood-width estimate.
    """

    def __init__(self, prof: _Profile, grid: np.ndarray, tc_pred: float, duration: float):
        self.prof, self.grid, self.tc_pred, self.duration = prof, grid, tc_pred, duration
        self.chi2_grids: dict[int, np.ndarray] = {}

    def best(self, order: int) -> tuple[float, float]:
        grid = self.grid
        c2 = np.array([self.prof.chi2(x, order) for x in grid])
        self.chi2_grids[order] = c2
        i = int(np.argmin(c2))
        a, b = grid[max(i - 1, 0)], grid[min(i + 1, grid.size - 1)]
        if b <= a:
            return float(grid[i]), float(c2[i])
        # Optimize the *offset* from tc_pred. The bounded Brent method of scipy uses a
        # tolerance relative to |x|. For a Julian date (~2.46e6), this tolerance is
        # approximately 50 minutes, and the refinement stops too early without an error.
        r = minimize_scalar(
            lambda u: self.prof.chi2(self.tc_pred + u, order),
            bounds=(a - self.tc_pred, b - self.tc_pred),
            method="bounded",
            options={"xatol": self.duration * 1e-6},
        )
        x = self.tc_pred + float(r.x)
        return (x, float(r.fun)) if r.fun <= c2[i] else (float(grid[i]), float(c2[i]))


def _ingress_egress_zone(t: np.ndarray, tc: float, half: float, tau: float) -> np.ndarray:
    return ((t > tc - half - 0.5 * tau) & (t < tc - half + 1.5 * tau)) | (
        (t > tc + half - 1.5 * tau) & (t < tc + half + 0.5 * tau)
    )


def _clip_outliers(search: _TimingSearch, tc: float, half: float, tau: float, cfg: FitConfig) -> float:
    """Mask outliers iteratively, in place on the profile.

    The function never removes points in ingress or egress. These points contain
    the timing information, and a small error in the shape model leaves real
    structure there. Return the refitted mid-time.
    """
    prof = search.prof
    for _ in range(cfg.clip_iterations):
        _, model, _, _ = prof.solve(tc, 1)
        r = prof.f - model
        rob = _ROBUST_SIGMA * np.median(np.abs(r[prof.mask] - np.median(r[prof.mask])))
        protect = _ingress_egress_zone(prof.t, tc, half, tau)
        new_mask = (np.abs(r) < cfg.clip_sigma * max(rob, 1e-12)) | protect
        if new_mask.sum() < 0.8 * prof.t.size or np.array_equal(new_mask, prof.mask):
            break
        prof.mask = new_mask
        tc, _ = search.best(1)
    return tc


def _choose_baseline_order(
    search: _TimingSearch, orders: Sequence[int], n_used: int
) -> tuple[int, float, float]:
    """Select the baseline polynomial order by BIC. Return (order, tc, chi2_min)."""
    best: tuple[float, int, float, float] | None = None
    for order in orders:
        tc, c2 = search.best(order)
        bic = c2 + (order + 2) * np.log(n_used)
        if best is None or bic < best[0]:
            best = (bic, order, tc, c2)
    if best is None:
        raise ValueError("the configuration has no baseline orders")
    _, order, tc, chi2min = best
    return order, tc, chi2min


def _profile_interval(prof: _Profile, tc: float, order: int, chi2min: float, duration: float) -> float:
    """Half-width of the Delta-chi^2 = 1 interval. The value is inf if the interval does not close."""

    def g(u: float) -> float:  # an offset from the best fit keeps the tolerances correct
        return prof.chi2(tc + u, order) - chi2min - 1.0

    reach = 0.5 * duration
    try:
        left = -brentq(g, -reach, 0.0, xtol=duration * 1e-7) if g(-reach) > 0 else np.inf
        right = brentq(g, 0.0, reach, xtol=duration * 1e-7) if g(reach) > 0 else np.inf
    except ValueError:
        left = right = np.inf
    return float(0.5 * (left + right))


def _likelihood_width(grid: np.ndarray, chi2_grid: np.ndarray) -> float:
    """Standard deviation of the gridded likelihood exp(-chi2/2)."""
    pw = np.exp(-0.5 * (chi2_grid - chi2_grid.min()))
    pw /= pw.sum()
    mu = float(np.sum(pw * grid))
    return float(np.sqrt(np.sum(pw * (grid - mu) ** 2)))


def _depth_consistency(
    f: np.ndarray, e: np.ndarray, m: np.ndarray, base: np.ndarray, *, mask: np.ndarray, scale: float
) -> tuple[float, float]:
    """Depth relative to the shape model: flux/baseline = 1 - s*(1 - m)."""
    x = (1 - m)[mask]
    y = (1 - f / base)[mask]
    w = (base / e)[mask] ** 2
    sxx = float(np.sum(w * x * x))
    if sxx <= 0:
        return np.nan, np.nan
    return float(np.sum(w * x * y) / sxx), float(np.sqrt(1.0 / sxx) * scale)


def _coverage(t_used: np.ndarray, tc: float, duration: float, tau: float, exptime_s: float) -> dict:
    half = 0.5 * duration
    n_in = int(np.sum(np.abs(t_used - tc) < half))
    inside = np.concatenate([[tc - half], t_used[np.abs(t_used - tc) < half], [tc + half]])
    return {
        "n_in": n_in,
        "n_pre": int(np.sum(t_used < tc - half)),
        "n_post": int(np.sum(t_used > tc + half)),
        "n_ingress": int(np.sum((t_used >= tc - half) & (t_used < tc - half + tau))),
        "n_egress": int(np.sum((t_used > tc + half - tau) & (t_used <= tc + half))),
        "coverage": float(n_in / (duration / (exptime_s / SECONDS_PER_DAY))),
        "max_gap_fraction": float(np.max(np.diff(np.sort(inside))) / duration),
    }


# --------------------------------------------------------------------------- #
# Public entry point
# --------------------------------------------------------------------------- #
def fit_transit(
    t: np.ndarray,
    f: np.ndarray,
    e: np.ndarray,
    *,
    tc_pred: float,
    sigma_pred: float,
    shape: Shape,
    period: float,
    exptime_s: float = 120.0,
    cfg: FitConfig | None = None,
) -> TransitFit:
    """Measure the mid-time of one transit near ``tc_pred``. All times are BJD_TDB, in days.

    ``sigma_pred`` (the prior timing uncertainty) sets only the search range.
    """
    cfg = cfg or FitConfig()
    T14 = t14(shape, period)
    half = 0.5 * T14
    tau = max(ingress_duration(shape, period), T14 / 20)
    sigma_pred = float(sigma_pred) if np.isfinite(sigma_pred) else T14
    hw = cfg.half_width_durations * T14 + min(3 * sigma_pred, T14)
    sel = np.abs(t - tc_pred) < hw
    if sel.sum() < _MIN_POINTS:
        return TransitFit(ok=False, error="no_data", duration=T14)
    t, f, e = t[sel], f[sel], e[sel]
    cadence = float(np.median(np.diff(t))) if t.size > 1 else exptime_s / SECONDS_PER_DAY

    prof = _Profile(t, f, e, WindowModel(t, shape, period, exptime_s), tref=tc_pred)
    reach = min(max(3 * sigma_pred, 0.25 * T14), max(hw - 0.6 * T14, 0.25 * T14))
    n_grid = int(np.clip(2 * reach / (T14 / 200), 41, 600))
    search = _TimingSearch(prof, np.linspace(tc_pred - reach, tc_pred + reach, n_grid), tc_pred, T14)

    # 1) first fit with a linear baseline, then outlier removal
    tc, _ = search.best(1)
    tc = _clip_outliers(search, tc, half, tau, cfg)
    n_clipped = int((~prof.mask).sum())
    n_used = int(prof.mask.sum())

    # 2) baseline order by BIC, 3) uncertainty
    order, tc, chi2min = _choose_baseline_order(search, cfg.baseline_orders, n_used)
    sig_profile = _profile_interval(prof, tc, order, chi2min, T14)
    chi2, model, m, base = prof.solve(tc, order)
    dof = max(n_used - (order + 2), 1)
    chi2_red = chi2 / dof
    sig_white = max(sig_profile, _likelihood_width(search.grid, search.chi2_grids[order]))
    resid = (f - model)[prof.mask]
    beta = beta_factor(resid, cadence, cfg.beta_bin_minutes)
    # Quoted flux errors can be too large or too small. In the sector 20 file of
    # Ivshina & Winn for WASP-12, FLUX_ERR is two times the true scatter. With enough points, the measured
    # scatter is the better noise estimate, so rescale in the two directions. With
    # few points, only increase the errors.
    scale = np.sqrt(chi2_red) if dof >= _MIN_DOF_FOR_RESCALE_DOWN else np.sqrt(max(chi2_red, 1.0))
    tc_err = sig_white * scale * beta

    # 4) diagnostics for the quality gates
    s, s_err = _depth_consistency(f, e, m, base, mask=prof.mask, scale=scale)
    cov = _coverage(t[prof.mask], tc, T14, tau, exptime_s)
    noise = float(np.std(resid)) if resid.size else np.nan
    depth = float(1 - m.min())
    snr = depth / noise * np.sqrt(max(cov["n_in"], 1)) if noise and np.isfinite(noise) else 0.0

    return TransitFit(
        ok=bool(np.isfinite(tc_err)),
        tc=tc,
        tc_err=float(tc_err),
        tc_err_white=float(sig_white),
        chi2_red=float(chi2_red),
        beta=float(beta),
        baseline_order=int(order),
        depth_scale=s,
        depth_scale_err=s_err,
        snr=float(snr),
        n_points=n_used,
        n_clipped=n_clipped,
        duration=T14,
        error="" if np.isfinite(tc_err) else "unbounded_timing_error",
        **cov,
    )
