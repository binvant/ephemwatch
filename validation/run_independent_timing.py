"""Measure transit times again with a method that does not use the ephemwatch timing code.

Use it to examine a TTV candidate. If the timing pattern is real, it is in the light
curves. Then a different method finds the same pattern.

The method:

* A trapezoid transit model, not batman. The shape (depth, T14, ingress) comes from a
  fit to all transits of the planet together, after alignment on the measured times.
* For each transit, a grid in the mid-time with a step of 20 s over +/- ``--search-h``
  hours. At each grid point, a linear least-squares fit gives the baseline (constant
  and slope) and the depth. The minimum of chi^2 is refined with a parabola.
* The error comes from the Delta-chi^2 = 1 interval, multiplied by the square root of
  the reduced chi^2 when it is more than 1.
* No stacked fit for each sector, and no seed from ephemwatch. The predictions come from the
  catalog ephemeris only.

The output JSON has three parts. "meta" records the run: start and end times (UTC), planets,
search width, and the code version. "results" has each transit time, and "summaries" has
the comparison with ephemwatch for each sector.

Usage:  python validation/run_independent_timing.py --db state.db --planet "TOI-682.01" [--planet ...]
        python -I validation/run_independent_timing.py --db state.db --planet WASP-012 --tt /path/to/tt
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from datetime import datetime, timezone

import numpy as np
from scipy.optimize import minimize

from ephemwatch.models import LightCurve, Planet
from ephemwatch.sources.local import read_fits_lightcurve
from ephemwatch.sources.mast import MastSource
from ephemwatch.store import Store
from ephemwatch.units import SECONDS_PER_DAY as DAY

GRID_STEP_S = 20.0


def trapezoid(t: np.ndarray, tc: float, t14: float, t12: float) -> np.ndarray:
    """Return the transit shape (0 out of transit, 1 at full depth)."""
    x = np.abs(t - tc)
    s = np.zeros_like(t)
    flat = x <= t14 / 2 - t12
    s[flat] = 1.0
    ramp = (x > t14 / 2 - t12) & (x < t14 / 2)
    s[ramp] = (t14 / 2 - x[ramp]) / t12
    return s


def profile_chi2(t, f, e, tc, *, t14, t12):
    """Linear fit of f = a + b*(t - tc) - c*shape. Return chi^2 and the fitted model."""
    shape = trapezoid(t, tc, t14, t12)
    X = np.c_[np.ones_like(t), t - tc, -shape]
    w = 1 / e**2
    A = X * w[:, None]
    try:
        beta = np.linalg.solve(X.T @ A, A.T @ f)
    except np.linalg.LinAlgError:
        return np.inf, None
    model = X @ beta
    return float(np.sum(w * (f - model) ** 2)), beta


def measure(t, f, e, tc_pred, *, t14, t12, search_d):
    """Return (tc, error, chi2_red, depth) for one transit, or None."""
    grid = tc_pred + np.arange(-search_d, search_d + 1e-9, GRID_STEP_S / DAY)
    chi = np.array([profile_chi2(t, f, e, g, t14=t14, t12=t12)[0] for g in grid])
    if not np.isfinite(chi).any():
        return None
    i = int(np.nanargmin(chi))
    if i in (0, grid.size - 1):
        return None  # the minimum is at the edge of the search range
    # parabola through the three points round the minimum, then a fine Delta-chi^2 = 1 scan
    y0, y1, y2 = chi[i - 1 : i + 2]
    h = GRID_STEP_S / DAY
    denom = y0 - 2 * y1 + y2
    tc = grid[i] + (0.5 * h * (y0 - y2) / denom if denom > 0 else 0.0)
    c0, beta = profile_chi2(t, f, e, tc, t14=t14, t12=t12)
    fine = tc + np.linspace(-3 * h, 3 * h, 121)
    cf = np.array([profile_chi2(t, f, e, g, t14=t14, t12=t12)[0] for g in fine])
    inside = fine[cf <= c0 + 1.0]
    err = (inside.max() - inside.min()) / 2 if inside.size > 1 else h
    dof = max(t.size - 4, 1)
    red = c0 / dof
    return float(tc), float(err * np.sqrt(max(1.0, red))), float(red), float(beta[2] / beta[0])


def windows(lc: LightCurve, planet: Planet, half_w: float):
    """Yield (epoch, t, f, e) for each transit of the catalog ephemeris with good coverage."""
    lc = lc.clean()
    n0 = np.ceil((lc.time.min() - planet.t0) / planet.period)
    n1 = np.floor((lc.time.max() - planet.t0) / planet.period)
    for n in np.arange(n0, n1 + 1):
        tp = planet.t0 + n * planet.period
        m = np.abs(lc.time - tp) < half_w
        if m.sum() < 30:
            continue
        t = lc.time[m]
        inside = np.abs(t - tp) < planet.duration / 2
        before, after = (t < tp - planet.duration / 2).sum(), (t > tp + planet.duration / 2).sum()
        if inside.sum() < 0.6 * planet.duration * DAY / 120 or before < 10 or after < 10:
            continue  # partial transit or a gap
        yield int(n), t, lc.flux[m], lc.flux_err[m]


def fit_shape(segments, tcs, t14, t12):
    """Fit the trapezoid shape (T14, T12) to all transits aligned on their measured times."""

    def cost(p):
        a, b = p
        if not (0.3 * t14 < a < 3 * t14 and 0.01 * a < b < 0.5 * a):
            return 1e30
        return sum(
            profile_chi2(t, f, e, tc, t14=a, t12=b)[0] for (t, f, e), tc in zip(segments, tcs, strict=True)
        )

    res = minimize(
        cost, [t14, t12], method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-3, "maxiter": 400}
    )
    return float(res.x[0]), float(res.x[1])


def run_planet(store: Store, name: str, get_lc, search_h: float) -> dict:
    planet = store.require_planet(name)
    ew = store.db.execute(
        "SELECT tc, tc_err, sector, accepted FROM timings WHERE planet=? AND source='TESS-SPOC'", (name,)
    ).fetchall()
    sectors = sorted({int(r[2]) for r in ew if r[3]})
    half_w = planet.duration * 1.5 + search_h / 24
    segs = []
    for s in sectors:
        lc = get_lc(planet, s)
        if lc is None:
            print(f"  {name} sector {s}: no light curve", file=sys.stderr)
            continue
        segs += [(s, *w) for w in windows(lc, planet, half_w)]
    t14 = planet.duration
    t12 = 0.15 * t14
    search_d = search_h / 24
    # two passes: times with the catalog shape, then the shape from the aligned transits, then times again
    for _ in range(2):
        meas = []
        for s, n, t, f, e in segs:
            tp = planet.t0 + n * planet.period
            m = measure(t, f, e, tp, t14=t14, t12=t12, search_d=search_d)
            if m is not None:
                meas.append((s, n, t, f, e, *m))
        if len(meas) < 3:
            break
        t14, t12 = fit_shape([(m[2], m[3], m[4]) for m in meas], [m[5] for m in meas], t14, t12)
    out = []
    ew_acc = np.array([(r[0], r[1]) for r in ew if r[3]])
    for s, n, _t, _f, _e, tc, err, red, depth in meas:
        j = int(np.argmin(np.abs(ew_acc[:, 0] - tc))) if ew_acc.size else -1
        match = ew_acc.size and abs(ew_acc[j, 0] - tc) < 0.1
        out.append(
            {
                "sector": s,
                "epoch": n,
                "tc": tc,
                "err_s": err * DAY,
                "chi2_red": red,
                "depth": depth,
                "ephemwatch_tc": float(ew_acc[j, 0]) if match else None,
                "ephemwatch_err_s": float(ew_acc[j, 1] * DAY) if match else None,
            }
        )
    return {"planet": name, "t14_h": t14 * 24, "t12_h": t12 * 24, "transits": out}


def summarize(res: dict) -> dict:
    tr = [r for r in res["transits"] if r["ephemwatch_tc"] is not None]
    if len(tr) < 3:
        return {"planet": res["planet"], "n": len(tr)}
    n = np.array([r["epoch"] for r in tr], float)
    a = np.array([r["tc"] for r in tr])
    ae = np.array([r["err_s"] for r in tr]) / DAY
    b = np.array([r["ephemwatch_tc"] for r in tr])
    be = np.array([r["ephemwatch_err_s"] for r in tr]) / DAY
    sec = np.array([r["sector"] for r in tr])

    def oc(t, e):
        X = np.c_[np.ones_like(n), n - n.mean()]
        w = 1 / e**2
        beta = np.linalg.solve(X.T @ (X * w[:, None]), X.T @ (w * t))
        r = t - X @ beta
        return r, float(np.sum(w * r**2) / (n.size - 2))

    ra, chia = oc(a, ae)
    rb, chib = oc(b, be)
    per_sector = []
    for s in sorted(set(sec.tolist())):
        m = sec == s
        wa, wb = 1 / ae[m] ** 2, 1 / be[m] ** 2
        per_sector.append(
            {
                "sector": int(s),
                "n": int(m.sum()),
                "independent_s": float(np.sum(wa * ra[m]) / wa.sum() * DAY),
                "independent_err_s": float(DAY / np.sqrt(wa.sum())),
                "ephemwatch_s": float(np.sum(wb * rb[m]) / wb.sum() * DAY),
                "ephemwatch_err_s": float(DAY / np.sqrt(wb.sum())),
            }
        )
    ind = np.array([p["independent_s"] for p in per_sector])
    ewm = np.array([p["ephemwatch_s"] for p in per_sector])
    return {
        "planet": res["planet"],
        "n": int(n.size),
        "t14_h": res["t14_h"],
        "chi2_red_independent": chia,
        "chi2_red_ephemwatch": chib,
        "median_abs_diff_s": float(np.median(np.abs(a - b)) * DAY),
        "sector_correlation": float(np.corrcoef(ind, ewm)[0, 1]) if ind.size > 2 else None,
        "per_sector": per_sector,
    }


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True, help="ephemwatch state database")
    ap.add_argument("--planet", action="append", required=True)
    ap.add_argument("--tt", help="read the WASP-012 FITS files of transit-timing/tt (offline test)")
    ap.add_argument("--search-h", type=float, default=2.0, help="half width of the mid-time search, hours")
    ap.add_argument("--out", default="independent_timing.json")
    ap.add_argument("--commit", help="the git commit of the code, for the record")
    ap.add_argument("--run-url", help="the URL of the CI run, for the record")
    a = ap.parse_args()
    started = _utc_now()
    if a.tt:

        def get_lc(planet, sector):
            path = os.path.join(a.tt, "4_data", planet.name, f"{planet.name}_{sector}.fits")
            return read_fits_lightcurve(path, sector) if os.path.exists(path) else None

    else:
        src = MastSource()
        get_lc = src.get_lightcurve
    results, summaries = [], []
    with Store(a.db) as store:
        for name in a.planet:
            res = run_planet(store, name, get_lc, a.search_h)
            results.append(res)
            summaries.append(summarize(res))
    meta = {
        "started_utc": started,
        "finished_utc": _utc_now(),
        "planets": a.planet,
        "search_h": a.search_h,
        "commit": a.commit,
        "run_url": a.run_url,
    }
    with open(a.out, "w") as fh:
        json.dump({"meta": meta, "results": results, "summaries": summaries}, fh, indent=1)
    print("=== INDEPENDENT TIMING ===")
    print(json.dumps(summaries, indent=1))
    print("=== END ===")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
