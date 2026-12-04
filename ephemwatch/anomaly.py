"""Checks that decide whether an update can be published hands-off.

Each check takes a fitted ephemeris and returns a list of :class:`Flag`.
Severity policy (see :class:`ephemwatch.models.Severity`):

* BLOCK  : do not publish; keep the previous version; send to review.
* REVIEW : publish the linear ephemeris (still the best short-term
           predictor) but put the planet in the review queue.
* INFO   : recorded in the changelog only.
"""

from __future__ import annotations

import numpy as np
from astropy.timeseries import LombScargle

from .config import EphemerisConfig
from .ephemeris import EphemerisFit, Prior, fit_model
from .models import Flag, FlagCode, Severity
from .units import MINUTES_PER_DAY, SECONDS_PER_DAY

_MIN_POINTS_PERIOD_CHANGE = 8
_UTC_MIXUP_RANGE_S = (55.0, 80.0)  # TT-UTC has been 64-69 s since 1999


def check_epoch_assignment(epochs: np.ndarray) -> list[Flag]:
    """A few unnumberable points (e.g. one bad literature time) are excluded
    and reviewed; if many are affected the cycle count itself is in doubt."""
    n_bad = int(np.sum(~np.isfinite(epochs)))
    if n_bad == 0:
        return []
    n_ok = int(np.sum(np.isfinite(epochs)))
    minor = n_ok >= 10 and n_bad <= 0.05 * epochs.size
    sev = Severity.REVIEW if minor else Severity.BLOCK
    msg = f"{n_bad} transit time(s) could not be assigned an unambiguous epoch"
    return [
        Flag(
            FlagCode.CYCLE_COUNT_AMBIGUOUS,
            sev,
            msg + (" and were excluded" if minor else ""),
            {"n_unassigned": n_bad, "n_assigned": n_ok},
        )
    ]


def check_clipping(fit: EphemerisFit, cfg: EphemerisConfig) -> list[Flag]:
    assigned = np.isfinite(fit.epochs)
    n_clip = int(np.sum(assigned & ~fit.used))
    if n_clip == 0:
        return []
    frac = n_clip / max(int(assigned.sum()), 1)
    sev = Severity.BLOCK if frac > cfg.max_clipped_fraction else Severity.INFO
    return [
        Flag(
            FlagCode.OUTLIERS_CLIPPED,
            sev,
            f"{n_clip} timing outlier(s) excluded ({frac:.0%})",
            {"n_clipped": n_clip, "fraction": frac},
        )
    ]


def check_scatter(fit: EphemerisFit, cfg: EphemerisConfig) -> list[Flag]:
    if fit.jitter <= 0:
        return []
    ratio = fit.jitter / float(np.median(fit.errs[fit.used]))
    sev = Severity.REVIEW if ratio > cfg.jitter_review_ratio else Severity.INFO
    jitter_s = fit.jitter * SECONDS_PER_DAY
    return [
        Flag(
            FlagCode.EXCESS_SCATTER,
            sev,
            f"timing scatter exceeds quoted errors; jitter {jitter_s:.0f} s "
            f"({ratio:.1f}x median error) added in quadrature",
            {"jitter_s": jitter_s, "ratio": ratio},
        )
    ]


def check_period_change(
    lin: EphemerisFit, cfg: EphemerisConfig, prior: Prior | None
) -> tuple[list[Flag], EphemerisFit | None]:
    """Compare linear vs quadratic ephemeris (orbital decay / apsidal precession).
    Returns the flags and the quadratic fit (None if it could not be made)."""
    if lin.n_used < _MIN_POINTS_PERIOD_CHANGE:
        return [], None
    try:
        quad = fit_model(lin.epochs, lin.times, lin.errs, degree=2, prior=prior, used=lin.used)
    except (ValueError, np.linalg.LinAlgError):
        return [], None
    dbic = lin.bic - quad.bic
    sig = abs(quad.dpdn) / np.sqrt(quad.cov[2, 2])
    rate, rate_err = quad.dpdt_ms_per_yr()
    if dbic > cfg.period_change_min_dbic and sig > cfg.period_change_min_sigma:
        ev = {
            "delta_bic": float(dbic),
            "dpdt_ms_per_yr": rate,
            "dpdt_err_ms_per_yr": rate_err,
            "significance_sigma": float(sig),
        }
        msg = (
            f"quadratic ephemeris preferred (dBIC={dbic:.1f}); dP/dt = {rate:.1f} +/- "
            f"{rate_err:.1f} ms/yr ({sig:.1f} sigma)"
        )
        return [Flag(FlagCode.PERIOD_CHANGE, Severity.REVIEW, msg, ev)], quad
    return [], quad


def check_periodic_ttv(fit: EphemerisFit, cfg: EphemerisConfig) -> list[Flag]:
    """Lomb-Scargle search of the O-C residuals for a periodic signal."""
    u = fit.used
    if u.sum() < cfg.ttv_min_points:
        return []
    n = fit.epochs[u]
    span = n.max() - n.min()
    if span < 10:
        return []
    ls = LombScargle(n, fit.residuals[u], np.sqrt(fit.errs[u] ** 2 + fit.jitter**2))
    freq = np.linspace(1.0 / span, 0.5, int(min(20000, 20 * span)))
    power = ls.power(freq)
    i = int(np.argmax(power))
    fap = float(
        ls.false_alarm_probability(
            power[i], minimum_frequency=freq[0], maximum_frequency=freq[-1], method="baluev"
        )
    )
    if fap >= cfg.ttv_max_fap:
        return []
    amp_s = float(np.ptp(ls.model(np.linspace(0, 1.0 / freq[i], 50), freq[i])) / 2) * SECONDS_PER_DAY
    return [
        Flag(
            FlagCode.PERIODIC_TTV,
            Severity.REVIEW,
            f"periodic timing signal: period {1 / freq[i]:.1f} epochs, "
            f"amplitude {amp_s:.0f} s, FAP {fap:.1e}",
            {"ttv_period_epochs": float(1 / freq[i]), "amplitude_s": amp_s, "fap": fap},
        )
    ]


def _group_offset(fit: EphemerisFit, members: np.ndarray, ref: EphemerisFit) -> tuple[float, float]:
    """GLS mean offset (days) of ``members`` relative to ``ref``. The reference's
    extrapolation error is shared by all members, so it enters as a full
    covariance rather than as independent per-point errors."""
    s2 = fit.errs**2 + fit.jitter**2
    tp, _ = ref.predict(fit.epochs[members])
    dt = fit.times[members] - tp
    d = fit.epochs[members] - ref.n_ref
    G = np.stack([np.ones_like(d), d], axis=1)
    S = np.diag(s2[members]) + G @ ref.cov[:2, :2] @ G.T
    Si1 = np.linalg.solve(S, np.ones_like(d))
    var = 1.0 / float(np.sum(Si1))
    return float(var * (Si1 @ dt)), float(np.sqrt(var))


def check_source_offsets(fit: EphemerisFit, sources: np.ndarray, cfg: EphemerisConfig) -> list[Flag]:
    """Is one data source systematically early/late relative to the others?
    A ~65 s offset is the classic signature of a UTC vs TDB/TT mix-up."""
    flags: list[Flag] = []
    u = fit.used
    groups = np.unique(sources[u])
    if groups.size < 2:
        return flags
    for g in groups:
        members = u & (sources == g)
        if members.sum() < 3 or members.sum() > 0.8 * u.sum():
            continue
        try:
            ref = fit_model(fit.epochs, fit.times, fit.errs, 1, used=u & (sources != g))
        except (ValueError, np.linalg.LinAlgError):
            continue
        mu, err = _group_offset(fit, members, ref)
        mu_s, err_s = mu * SECONDS_PER_DAY, err * SECONDS_PER_DAY
        if abs(mu) / err > cfg.source_offset_min_sigma and abs(mu_s) > cfg.source_offset_min_seconds:
            lo, hi = _UTC_MIXUP_RANGE_S
            hint = " (size matches a UTC vs TDB/TT mix-up)" if lo < abs(mu_s) < hi else ""
            flags.append(
                Flag(
                    FlagCode.SOURCE_OFFSET,
                    Severity.REVIEW,
                    f"source '{g}' is offset by {mu_s:+.0f} +/- {err_s:.0f} s{hint}",
                    {"source": str(g), "offset_s": mu_s, "offset_err_s": err_s, "n": int(members.sum())},
                )
            )
    return flags


def check_jump(
    new: EphemerisFit,
    reference: Prior,
    *,
    code: FlagCode,
    severity: Severity,
    reference_name: str,
    cfg: EphemerisConfig,
) -> list[Flag]:
    """Compare a new ephemeris with a reference one at the latest data epoch."""
    n_last = float(np.nanmax(new.epochs[new.used]))
    t_new, s_new = new.predict(n_last)
    t_old, s_old = reference.predict(n_last)
    z = abs(t_new - t_old) / np.sqrt(s_new**2 + s_old**2)
    if z <= cfg.jump_min_sigma:
        return []
    delta_min = float((t_new - t_old) * MINUTES_PER_DAY)
    return [
        Flag(
            code,
            severity,
            f"new ephemeris differs from {reference_name} by {delta_min:.1f} min "
            f"({z:.1f} sigma) at epoch {int(n_last)}",
            {"delta_min": delta_min, "sigma": float(z)},
        )
    ]
