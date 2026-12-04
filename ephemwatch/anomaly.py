"""Checks that decide if the pipeline can publish an update automatically.

Each check takes a fitted ephemeris and returns a list of :class:`Flag`.
The severity policy (see :class:`ephemwatch.models.Severity`):

* BLOCK: do not publish. Keep the previous version and send the planet to review.
* REVIEW: publish the linear ephemeris, because it is still the best short-term
  prediction. Put the planet in the review queue.
* INFO: record the flag in the changelog only.
"""

from __future__ import annotations

import numpy as np
from astropy.timeseries import LombScargle

from .config import EphemerisConfig
from .ephemeris import EphemerisFit, Prior, fit_model
from .models import Flag, FlagCode, Severity
from .units import MINUTES_PER_DAY, SECONDS_PER_DAY

_MIN_POINTS_PERIOD_CHANGE = 8
_UTC_MIXUP_RANGE_S = (55.0, 80.0)  # TT-UTC is 64 to 69 s for all dates after 1999


def check_epoch_assignment(epochs: np.ndarray) -> list[Flag]:
    """Flag transit times that have no epoch number.

    Sometimes only a few points have no epoch number, for example one bad published
    time. Then the fit does not use them, and the planet goes to review. If many
    points have no epoch number, the cycle count itself is not certain.
    """
    n_bad = int(np.sum(~np.isfinite(epochs)))
    if n_bad == 0:
        return []
    n_ok = int(np.sum(np.isfinite(epochs)))
    minor = n_ok >= 10 and n_bad <= 0.05 * epochs.size
    sev = Severity.REVIEW if minor else Severity.BLOCK
    msg = f"the pipeline cannot give {n_bad} transit time(s) a clear epoch number"
    return [
        Flag(
            FlagCode.CYCLE_COUNT_AMBIGUOUS,
            sev,
            msg + (". The fit does not use them" if minor else ""),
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
            f"the fit does not use {n_clip} timing outlier(s) ({frac:.0%})",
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
            f"the timing scatter is larger than the quoted errors. The fit adds {jitter_s:.0f} s of jitter "
            f"({ratio:.1f}x the median error) in quadrature",
            {"jitter_s": jitter_s, "ratio": ratio},
        )
    ]


def check_period_change(
    lin: EphemerisFit, cfg: EphemerisConfig, prior: Prior | None
) -> tuple[list[Flag], EphemerisFit | None]:
    """Compare the linear and the quadratic ephemeris.

    A quadratic ephemeris shows orbital decay or apsidal precession. Return the
    flags and the quadratic fit. The fit is None if the quadratic model fails.
    """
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
            f"the quadratic ephemeris is better (dBIC={dbic:.1f}). dP/dt = {rate:.1f} +/- "
            f"{rate_err:.1f} ms/yr ({sig:.1f} sigma)"
        )
        return [Flag(FlagCode.PERIOD_CHANGE, Severity.REVIEW, msg, ev)], quad
    return [], quad


def check_periodic_ttv(fit: EphemerisFit, cfg: EphemerisConfig) -> list[Flag]:
    """Find a periodic signal in the O-C residuals with a Lomb-Scargle periodogram.

    The search uses only periods that show ``cfg.ttv_min_cycles`` cycles or more in
    the data span. A longer period looks the same as a trend.
    """
    u = fit.used
    if u.sum() < cfg.ttv_min_points:
        return []
    n = fit.epochs[u]
    span = n.max() - n.min()
    if span < 10:
        return []
    ls = LombScargle(n, fit.residuals[u], np.sqrt(fit.errs[u] ** 2 + fit.jitter**2))
    f_min = cfg.ttv_min_cycles / span
    if f_min >= 0.5:
        return []
    # Integer epochs give no information at 0.5 cycles per epoch (the power is NaN there).
    freq = np.linspace(f_min, 0.5, int(min(20000, 20 * span)), endpoint=False)
    with np.errstate(divide="ignore", invalid="ignore"):  # sparse data can give NaN power
        power = ls.power(freq)
    if not np.isfinite(power).any():
        return []
    i = int(np.nanargmax(power))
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
    """Return the GLS mean offset (days) of ``members`` relative to ``ref``.

    All members have the same extrapolation error from the reference, so the
    calculation uses a full covariance matrix, not independent errors for each point.
    """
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
    """Find data sources that are always early or always late relative to the others.

    An offset of approximately 65 s is the usual sign of a UTC and TDB/TT mix-up.
    """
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
            hint = " (this size agrees with a UTC and TDB/TT mix-up)" if lo < abs(mu_s) < hi else ""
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
    """Compare a new ephemeris with a reference ephemeris at the latest data epoch."""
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
            f"at epoch {int(n_last)}, the new ephemeris is {delta_min:.1f} min "
            f"({z:.1f} sigma) different from {reference_name}",
            {"delta_min": delta_min, "sigma": float(z)},
        )
    ]
