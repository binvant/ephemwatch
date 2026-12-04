"""Ephemeris fits: epoch assignment, linear and quadratic models, ML jitter,
outlier removal and an optional Gaussian prior from a catalog ephemeris.

Conventions
-----------
Epochs are integers. Epoch 0 is the reference transit of the *catalog*.
Each fit moves its reference epoch ``n_ref`` near the weighted mean of the data,
so that T0 and P are almost uncorrelated. The published T0 is the predicted
mid-time *at* ``n_ref``.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike
from scipy.optimize import minimize_scalar
from scipy.stats import chi2 as chi2_dist

from .units import DAYS_PER_YEAR, SECONDS_PER_DAY

_ROBUST_SIGMA = 1.4826
_JITTER_PVALUE = 0.05  # fit extra scatter only if the probability of chi^2 is less than this


@dataclass
class Prior:
    """Gaussian (T0, P) at epoch 0, for example from a catalog or from an earlier published ephemeris."""

    t0: float
    period: float
    cov: np.ndarray  # 2x2, (t0, period)

    @classmethod
    def from_errors(cls, t0: float, t0_err: float, period: float, period_err: float) -> Prior:
        return cls(
            t0=float(t0), period=float(period), cov=np.diag([float(t0_err) ** 2, float(period_err) ** 2])
        )

    @classmethod
    def from_reference(cls, t0_ref: float, period: float, cov_ref: np.ndarray, n_ref: int) -> Prior:
        """Convert an ephemeris quoted at reference epoch ``n_ref`` to epoch 0."""
        G = np.array([[1.0, -n_ref], [0.0, 1.0]])
        return cls(t0=t0_ref - n_ref * period, period=period, cov=G @ np.asarray(cov_ref)[:2, :2] @ G.T)

    def predict(self, n: ArrayLike) -> tuple[np.ndarray, np.ndarray]:
        """Return the predicted mid-time(s) and the 1-sigma uncertainty at epoch(s) n."""
        n = np.asarray(n, float)
        t = self.t0 + n * self.period
        var = self.cov[0, 0] + 2 * n * self.cov[0, 1] + n * n * self.cov[1, 1]
        return t, np.sqrt(np.maximum(var, 0))


@dataclass
class EphemerisFit:
    model: str  # "linear" | "quadratic"
    n_ref: int
    t0: float  # BJD_TDB at epoch n_ref
    period: float
    dpdn: float  # days per epoch (0 for linear)
    cov: np.ndarray  # covariance of (t0, period[, dpdn])
    jitter: float  # days, added in quadrature
    chi2: float
    lnlike: float
    bic: float
    n_used: int
    used_prior: bool
    epochs: np.ndarray  # all points (absolute epochs, nan if a point has no epoch)
    times: np.ndarray
    errs: np.ndarray
    used: np.ndarray  # bool mask of the points that the fit uses
    residuals: np.ndarray  # O - C for all points with an epoch (days)

    def predict(self, n: ArrayLike) -> tuple[np.ndarray, np.ndarray]:
        n = np.asarray(n, float)
        d = n - self.n_ref
        if self.model == "linear":
            G = np.stack([np.ones_like(d), d], axis=-1)
            t = self.t0 + d * self.period
        else:
            G = np.stack([np.ones_like(d), d, 0.5 * d * d], axis=-1)
            t = self.t0 + d * self.period + 0.5 * self.dpdn * d * d
        var = np.einsum("...i,ij,...j->...", G, self.cov, G)
        return t, np.sqrt(np.maximum(var, 0))

    def as_prior(self) -> Prior:
        """Return the linear part of this fit at epoch 0."""
        return Prior.from_reference(self.t0, self.period, self.cov, self.n_ref)

    @property
    def t0_err(self) -> float:
        return float(np.sqrt(self.cov[0, 0]))

    @property
    def period_err(self) -> float:
        return float(np.sqrt(self.cov[1, 1]))

    def dpdt_ms_per_yr(self) -> tuple[float, float]:
        """Return the period derivative and its error in ms/yr. Both are zero for a linear model."""
        if self.model != "quadratic":
            return 0.0, 0.0
        k = DAYS_PER_YEAR * SECONDS_PER_DAY * 1e3 / self.period
        return float(self.dpdn * k), float(np.sqrt(self.cov[2, 2]) * k)

    def span_days(self) -> float:
        t = self.times[self.used]
        return float(t.max() - t.min()) if t.size else 0.0


# --------------------------------------------------------------------------- #
# Linear algebra
# --------------------------------------------------------------------------- #
def _design(d: np.ndarray, degree: int) -> np.ndarray:
    cols = [np.ones_like(d), d]
    if degree == 2:
        cols.append(0.5 * d * d)
    return np.stack(cols, axis=1)


def _prior_terms(prior: Prior | None, n_ref: int, k: int) -> tuple[np.ndarray | None, np.ndarray | None]:
    """Return the prior precision and mean for the parameters relative to ``n_ref``."""
    if prior is None:
        return None, None
    M = np.array([[1.0, n_ref], [0.0, 1.0]])
    mu = M @ np.array([prior.t0, prior.period])
    C = M @ prior.cov @ M.T
    P = np.zeros((k, k))
    P[:2, :2] = np.linalg.inv(C)
    m = np.zeros(k)
    m[:2] = mu
    return P, m


def _solve(
    d: np.ndarray,
    t: np.ndarray,
    s: np.ndarray,
    *,
    jitter: float,
    degree: int,
    prior_P: np.ndarray | None = None,
    prior_m: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float, float]:
    """Solve weighted least squares with an optional Gaussian prior.

    Return theta, cov, resid, chi2 and lnL.
    """
    A = _design(d, degree)
    w = 1.0 / (s * s + jitter * jitter)
    F = A.T @ (A * w[:, None])
    b = A.T @ (w * t)
    if prior_P is not None and prior_m is not None:
        F = F + prior_P
        b = b + prior_P @ prior_m
    cov = np.linalg.inv(F)
    theta = cov @ b
    r = t - A @ theta
    chi2 = float(np.sum(w * r * r))
    lnl = -0.5 * float(np.sum(w * r * r + np.log(2 * np.pi / w)))
    if prior_P is not None and prior_m is not None:
        dp = theta - prior_m
        lnl -= 0.5 * float(dp @ prior_P @ dp)
    return theta, cov, r, chi2, lnl


def _ml_jitter(
    d: np.ndarray,
    t: np.ndarray,
    s: np.ndarray,
    *,
    degree: int,
    prior_P: np.ndarray | None,
    prior_m: np.ndarray | None,
) -> float:
    """Return the maximum-likelihood extra scatter.

    The value is 0 if chi^2 does not show a significant excess.
    """
    base = _solve(d, t, s, jitter=0.0, degree=degree, prior_P=prior_P, prior_m=prior_m)
    dof = max(t.size - (degree + 1), 1)
    if chi2_dist.sf(base[3], dof) > _JITTER_PVALUE:
        return 0.0
    scale = float(np.median(s))

    def nll(logj: float) -> float:
        return -_solve(d, t, s, jitter=np.exp(logj), degree=degree, prior_P=prior_P, prior_m=prior_m)[4]

    r = minimize_scalar(nll, bounds=(np.log(scale * 1e-3), np.log(scale * 1e3 + 1e-6)), method="bounded")
    j = float(np.exp(r.x))
    return j if -r.fun > base[4] else 0.0


# --------------------------------------------------------------------------- #
# Public API
# --------------------------------------------------------------------------- #
def fit_model(
    epochs: ArrayLike,
    times: ArrayLike,
    errs: ArrayLike,
    degree: int = 1,
    *,
    prior: Prior | None = None,
    fit_jitter: bool = True,
    used: np.ndarray | None = None,
) -> EphemerisFit:
    """Fit T(n) = T0 + nP (+ 0.5 dP/dn n^2 for degree 2) to the timings.

    Raise ValueError if there are not enough points for the model.
    """
    epochs = np.asarray(epochs, float)
    times = np.asarray(times, float)
    errs = np.asarray(errs, float)
    used = np.isfinite(epochs) if used is None else used & np.isfinite(epochs)
    n = epochs[used]
    if n.size == 0 or (prior is None and n.size < degree + 2):
        raise ValueError("not enough points for this model")
    w0 = 1.0 / errs[used] ** 2
    n_ref = round(float(np.sum(w0 * n) / np.sum(w0)))
    d = n - n_ref
    k = degree + 1
    pP, pm = _prior_terms(prior, n_ref, k)
    tu, su = times[used], errs[used]
    j = _ml_jitter(d, tu, su, degree=degree, prior_P=pP, prior_m=pm) if fit_jitter else 0.0
    theta, cov, _, chi2, lnl = _solve(d, tu, su, jitter=j, degree=degree, prior_P=pP, prior_m=pm)
    n_par = k + (1 if j > 0 else 0)
    bic = -2 * lnl + n_par * np.log(max(n.size, 1))
    fit = EphemerisFit(
        model="linear" if degree == 1 else "quadratic",
        n_ref=n_ref,
        t0=float(theta[0]),
        period=float(theta[1]),
        dpdn=float(theta[2]) if degree == 2 else 0.0,
        cov=cov,
        jitter=float(j),
        chi2=chi2,
        lnlike=lnl,
        bic=float(bic),
        n_used=int(n.size),
        used_prior=prior is not None,
        epochs=epochs,
        times=times,
        errs=errs,
        used=used.copy(),
        residuals=np.full_like(times, np.nan),
    )
    ok = np.isfinite(epochs)
    fit.residuals[ok] = times[ok] - fit.predict(epochs[ok])[0]
    return fit


def assign_epochs(
    times: ArrayLike, errs: ArrayLike, prior: Prior, *, max_frac: float = 1 / 6, max_iter: int = 10
) -> np.ndarray:
    """Assign integer epochs step by step. The value is NaN if a safe assignment is not possible.

    The function assigns an epoch to a point only if:

    * the current ephemeris predicts the epoch with an uncertainty less than
      max_frac * P, and
    * the point is less than 0.25 P from the prediction.

    After each pass, the function refits the ephemeris on the assigned points. This
    can decrease the uncertainty enough to assign more points, for example a TESS
    sector some years after the discovery. The function never changes the epoch of
    an assigned point.
    """
    times = np.asarray(times, float)
    errs = np.asarray(errs, float)
    eph = prior
    epochs = np.full(times.size, np.nan)
    for _ in range(max_iter):
        n = np.round((times - eph.t0) / eph.period)
        tp, sp = eph.predict(n)
        ok = (sp < max_frac * eph.period) & (np.abs(times - tp) < 0.25 * eph.period)
        new = np.where(ok, n, np.nan)
        prev = np.isfinite(epochs)
        if np.any(prev & ok & (new != epochs)):
            new[prev] = epochs[prev]
        if np.array_equal(np.isfinite(new), prev) and np.array_equal(new[prev], epochs[prev]):
            break
        epochs = new
        assigned = np.isfinite(epochs)
        if assigned.sum() < 2:
            break
        eph = fit_model(epochs, times, errs, 1, prior=prior, used=assigned).as_prior()
    return epochs


def robust_linear_fit(
    epochs: ArrayLike,
    times: ArrayLike,
    errs: ArrayLike,
    *,
    prior: Prior | None = None,
    clip_sigma: float = 5.0,
    max_iter: int = 6,
) -> EphemerisFit:
    """Fit a line and remove outliers iteratively, relative to a robust estimate of the scatter.

    With a robust estimate, a large jitter term cannot hide a few bad points.
    """
    epochs = np.asarray(epochs, float)
    errs = np.asarray(errs, float)
    used = np.isfinite(epochs)
    fit = fit_model(epochs, times, errs, 1, prior=prior, used=used)
    for _ in range(max_iter):
        r = fit.residuals
        ok = np.isfinite(r)
        rr = r[used]
        mad = _ROBUST_SIGMA * np.median(np.abs(rr - np.median(rr)))
        extra = np.sqrt(max(mad**2 - np.median(errs[used]) ** 2, 0.0))
        z = np.full_like(r, np.inf)
        z[ok] = np.abs(r[ok]) / np.sqrt(errs[ok] ** 2 + extra**2)
        new_used = ok & (z < clip_sigma)
        if new_used.sum() < 3 or np.array_equal(new_used, used):
            break
        used = new_used
        fit = fit_model(epochs, times, errs, 1, prior=prior, used=used)
    return fit
