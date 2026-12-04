"""Tests on real data from Ivshina & Winn (2022, ApJS 259, 62),
https://github.com/transit-timing/tt (database tables and two raw TESS sectors
of WASP-12).

Test A  WASP-12 b raw light curves (TESS sectors 20 and 43) through the full
        pipeline. The script ingests the published literature timings first.
        - compare each transit time with the value from Ivshina & Winn
        - the orbital decay must have a flag. Compare dP/dt with the literature.
Test B  The ephemeris stage on all 382 systems (8,667 real transit times):
        - agreement with the ephemerides of Ivshina & Winn
        - agreement of the epoch numbers
        - the flagged planets (this is the load on the review queue)
Test C  Forward prediction on real data: fit only the pre-TESS literature times,
        predict the TESS transits, and make sure that the error bars are correct.
        Compare with a naive weighted fit (no jitter, no outlier removal).
Test D  Calibrate the error model for published timings (see config.py).

Usage:  python -I validation/run_real.py --tt /path/to/transit-timing/tt
"""

from __future__ import annotations

import argparse
import json
import os
import time
import zlib
from dataclasses import asdict

import numpy as np
import pandas as pd

from ephemwatch.ephemeris import Prior, assign_epochs, fit_model, robust_linear_fit
from ephemwatch.pipeline import Pipeline
from ephemwatch.sources.base import NullSource
from ephemwatch.sources.catalog import load_ivshina_winn_targets
from ephemwatch.sources.local import LocalSource
from ephemwatch.sources.published import normalise_timings
from ephemwatch.store import Store
from ephemwatch.units import DAYS_PER_YEAR, MINUTES_PER_DAY
from ephemwatch.units import SECONDS_PER_DAY as DAY


def literature_rows(t4: pd.DataFrame, system: str):
    d = t4[(t4.System == system) & (t4.Reference != "This work")]
    return [
        (float(r.T_mid), float(r["Uncertainty (days)"]), str(r["Time System"]), str(r.Reference))
        for _, r in d.iterrows()
    ]


def tess_rows(t4: pd.DataFrame, system: str):
    return t4[(t4.System == system) & (t4.Reference == "This work")]


# --------------------------------------------------------------------------- A
def check_wasp12(tt_dir: str, planets: dict, t4: pd.DataFrame) -> dict:
    p = planets["WASP-012"]
    store = Store()
    store.upsert_planet(p)
    store.add_timings(normalise_timings(p, literature_rows(t4, "WASP-012")))
    files = {
        ("WASP-012", s): os.path.join(tt_dir, "4_data", "WASP-012", f"WASP-012_{s}.fits") for s in (20, 43)
    }
    pipe = Pipeline(store, LocalSource(files))
    t0 = time.time()
    reports = pipe.poll()
    runtime = time.time() - t0

    ours = [r for r in store.timings("WASP-012", accepted_only=False) if r.source == "TESS-SPOC"]
    iw = tess_rows(t4, "WASP-012")
    matched = []
    for r in ours:
        j = np.argmin(np.abs(iw.T_mid.values - r.tc))
        if abs(iw.T_mid.values[j] - r.tc) < 0.05:
            matched.append(
                {
                    "accepted": r.accepted,
                    "reasons": r.reasons,
                    "diff_s": (r.tc - iw.T_mid.values[j]) * DAY,
                    "err_ours_s": r.tc_err * DAY,
                    "err_iw_s": float(iw["Uncertainty (days)"].values[j]) * DAY,
                }
            )
    acc = [m for m in matched if m["accepted"]]
    diffs = np.array([m["diff_s"] for m in acc])
    res = pipe.last_update["WASP-012"]
    if res.fit is None:
        raise RuntimeError("the WASP-12 update did not make a fit")
    rate, rate_err = res.quadratic.dpdt_ms_per_yr() if res.quadratic is not None else (np.nan, np.nan)
    store.close()
    return {
        "runtime_s": runtime,
        "reports": [asdict(r) for r in reports],
        "n_ours": len(ours),
        "n_ours_accepted": sum(r.accepted for r in ours),
        "n_iw": len(iw),
        "n_matched": len(matched),
        "n_matched_accepted": len(acc),
        "only_ours_rejected_reasons": [m["reasons"] for m in matched if not m["accepted"]],
        "diff_mean_s": float(diffs.mean()),
        "diff_std_s": float(diffs.std()),
        "diff_median_abs_s": float(np.median(np.abs(diffs))),
        "median_err_ours_s": float(np.median([m["err_ours_s"] for m in acc])),
        "median_err_iw_s": float(np.median([m["err_iw_s"] for m in acc])),
        "flags": [
            {"code": str(f.code), "severity": str(f.severity), "message": f.message} for f in res.flags
        ],
        "status": str(res.status),
        "dpdt_ms_per_yr": rate,
        "dpdt_err_ms_per_yr": rate_err,
        "n_used": res.fit.n_used,
        "span_years": res.fit.span_days() / DAYS_PER_YEAR,
        "matched": matched,
    }


# --------------------------------------------------------------------------- B
def check_database(planets: dict, t4: pd.DataFrame, t3: pd.DataFrame) -> dict:
    out = []
    label_stats: dict[str, int] = {}
    for name, p in planets.items():
        lit = literature_rows(t4, name)
        tess = tess_rows(t4, name)
        if len(lit) + len(tess) < 2:
            continue
        store = Store()
        store.upsert_planet(p)
        ms = normalise_timings(p, lit)
        ms += normalise_timings(
            p,
            [
                (float(r.T_mid), float(r["Uncertainty (days)"]), str(r["Time System"]), "This work")
                for _, r in tess.iterrows()
            ],
            source="TESS-IW",
        )
        for m in ms:
            key = m.label if m.accepted else f"rejected:{m.label}"
            label_stats[key] = label_stats.get(key, 0) + 1
        store.add_timings(ms)
        pipe = Pipeline(store, NullSource())
        try:
            res = pipe.update_ephemeris(name, "real-db")
        except Exception as ex:  # record the failure. Do not hide it.
            out.append({"planet": name, "error": f"{type(ex).__name__}: {ex}"})
            continue
        finally:
            store.close()
        row = {
            "planet": name,
            "status": str(res.status),
            "flags": [(str(f.code), str(f.severity)) for f in res.flags],
            "messages": [f.message for f in res.flags],
        }
        fit = res.fit
        if fit is not None:
            ref = t3[t3.System == name]
            if len(ref):
                r = ref.iloc[0]
                P_iw, Pe_iw = float(r["Period (days)"]), float(r["P error"])
                T_iw, Te_iw = float(r["T0 (BJD TDB)"]), float(r["T0 error"])
                # compare predictions at the epoch of the latest data point
                t_last = float(np.nanmax(fit.times[fit.used]))
                n_iw = np.round((t_last - T_iw) / P_iw)
                t_iw = T_iw + n_iw * P_iw
                s_iw = np.hypot(Te_iw, n_iw * Pe_iw)
                n_ours = np.round((t_iw - fit.t0) / fit.period) + fit.n_ref
                t_o, s_o = fit.predict(n_ours)
                row.update(
                    {
                        "period_diff_sigma": (fit.period - P_iw) / np.hypot(fit.period_err, Pe_iw),
                        "pred_diff_s": float((t_o - t_iw) * DAY),
                        "pred_diff_sigma": float((t_o - t_iw) / np.hypot(s_o, s_iw)),
                        "n_used": fit.n_used,
                        "jitter_s": fit.jitter * DAY,
                        "period_err_ratio": fit.period_err / Pe_iw,
                    }
                )
                # our epoch numbers compared with the orbit numbers of Ivshina & Winn
                d = t4[t4.System == name]
                iw_orbit = {round(t * DAY): int(o) for t, o in zip(d.T_mid, d["Orbit number"], strict=True)}
                diffs = set()
                for e, t in zip(fit.epochs, fit.times, strict=True):
                    if not np.isfinite(e):
                        continue
                    k = round(t * DAY)
                    for kk in (k - 1, k, k + 1):
                        if kk in iw_orbit:
                            diffs.add(int(e) - iw_orbit[kk])
                            break
                row["epoch_offsets_vs_iw"] = sorted(diffs)[:5]
                row["epochs_consistent"] = len(diffs) <= 1
        out.append(row)
    return {"planets": out, "label_stats": label_stats}


# --------------------------------------------------------------------------- C
def _literature_only_fit(p, t4: pd.DataFrame, name: str, scale: float = 1.0, floor_s: float = 0.0):
    """Fit only the pre-TESS published times, with errors increased to sqrt((scale*err)^2 + floor^2).

    Return (robust fit, naive fit, t_lit, TESS times, TESS errors), or None if there
    are not enough data.
    """
    d = t4[t4.System == name]
    tess = d[d.Reference == "This work"]
    ok = [m for m in normalise_timings(p, literature_rows(t4, name)) if m.accepted]
    if len(ok) < 3 or len(tess) < 3:
        return None
    t_lit = np.array([m.tc for m in ok])
    e_lit = np.hypot(scale * np.array([m.tc_err for m in ok]), floor_s / DAY)
    cat = Prior.from_errors(p.t0, p.t0_err, p.period, p.period_err)
    ep = assign_epochs(t_lit, e_lit, cat)
    if np.isfinite(ep).sum() < 3:
        return None
    try:
        honest = robust_linear_fit(ep, t_lit, e_lit)
        naive = fit_model(ep, t_lit, e_lit, 1, fit_jitter=False)
    except (ValueError, np.linalg.LinAlgError):
        return None
    return honest, naive, t_lit, tess.T_mid.values, tess["Uncertainty (days)"].values


def _tess_epochs(fit, t_t):
    return np.round((t_t - fit.t0) / fit.period) + fit.n_ref


def _planet_z(fit, t_t, e_t, n_t):
    """One number per planet: mean TESS offset in units of the predicted error."""
    tp, sp = fit.predict(n_t)
    w = 1 / (sp**2 + e_t**2)
    return float(np.sum(w * (t_t - tp)) / np.sum(w) / np.sqrt(np.mean(sp**2))), tp, sp


def check_forward(planets: dict, t4: pd.DataFrame) -> dict:
    rows = []
    for name, p in planets.items():
        got = _literature_only_fit(p, t4, name)
        if got is None:
            continue
        honest, naive, t_lit, t_t, e_t = got
        n_t = _tess_epochs(honest, t_t)
        for fit, kind in ((honest, "pipeline"), (naive, "naive")):
            zbar, tp, sp = _planet_z(fit, t_t, e_t, n_t)
            z = (t_t - tp) / np.sqrt(sp**2 + e_t**2)
            rows.append(
                {
                    "planet": name,
                    "kind": kind,
                    "z_median": float(np.median(z)),
                    "z_planet": zbar,
                    "offset_min": float(np.median(t_t - tp) * MINUTES_PER_DAY),
                    "pred_err_min": float(np.median(sp) * MINUTES_PER_DAY),
                    "years_extrapolated": float((t_t.mean() - t_lit.max()) / DAYS_PER_YEAR),
                }
            )
    return {"rows": rows}


# --------------------------------------------------------------------------- D
def _forward_z(planets, t4, names, scale, floor_s):
    zs = []
    for name in names:
        got = _literature_only_fit(planets[name], t4, name, scale, floor_s)
        if got is not None:
            honest, _, _, t_t, e_t = got
            zs.append(_planet_z(honest, t_t, e_t, _tess_epochs(honest, t_t))[0])
    return np.array(zs)


def _summary(z):
    return {
        "n": int(z.size),
        "robust_std": float(1.4826 * np.median(np.abs(z))),
        "frac_gt3": float(np.mean(np.abs(z) > 3)),
        "frac_gt5": float(np.mean(np.abs(z) > 5)),
    }


def check_literature_error_model(planets, t4) -> dict:
    """Calibrate an error model for published timings on one half of the planets.

    A hash of the name splits the planets. Then test the model on the other half.
    """
    names = sorted(n for n in planets if (t4.System == n).any())
    train = [n for n in names if zlib.crc32(n.encode()) % 2 == 0]
    test = [n for n in names if zlib.crc32(n.encode()) % 2 == 1]
    grid = []
    for scale in (1.0, 1.25, 1.5, 2.0, 2.5):
        for floor in (0.0, 30.0, 60.0, 90.0, 120.0):
            s = _summary(_forward_z(planets, t4, train, scale, floor))
            grid.append({"scale": scale, "floor_s": floor, **s})
    # the smallest increase that gives an acceptable calibration on the training half
    ok = [g for g in grid if g["robust_std"] <= 1.1 and g["frac_gt3"] <= 0.05]
    best = (
        min(ok, key=lambda g: g["scale"] ** 2 + (g["floor_s"] / 60) ** 2)
        if ok
        else min(grid, key=lambda g: abs(g["robust_std"] - 1) + g["frac_gt3"])
    )
    z_before = _forward_z(planets, t4, test, 1.0, 0.0)
    z_after = _forward_z(planets, t4, test, best["scale"], best["floor_s"])
    return {
        "grid_train": grid,
        "chosen": {"scale": best["scale"], "floor_s": best["floor_s"]},
        "test_before": _summary(z_before),
        "test_after": _summary(z_after),
        "test_z_before": z_before.tolist(),
        "test_z_after": z_after.tolist(),
        "n_train": len(train),
        "n_test": len(test),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tt", required=True, help="path to a local clone of transit-timing/tt")
    ap.add_argument("--out", default=os.path.join(os.getcwd(), "validation", "results", "real.json"))
    a = ap.parse_args()
    db = os.path.join(a.tt, "3_database")
    planets = {p.name: p for p in load_ivshina_winn_targets(os.path.join(db, "1_target_list.csv"))}
    t4 = pd.read_csv(os.path.join(db, "table4.csv"))
    t3 = pd.read_csv(os.path.join(db, "table3.csv"))
    t0 = time.time()
    result = {"A_wasp12": check_wasp12(a.tt, planets, t4)}
    print("A done", round(time.time() - t0), "s", flush=True)
    result["B_database"] = check_database(planets, t4, t3)
    print("B done", round(time.time() - t0), "s", flush=True)
    result["C_forward"] = check_forward(planets, t4)
    print("C done", round(time.time() - t0), "s", flush=True)
    result["D_literature_error_model"] = check_literature_error_model(planets, t4)
    print("D done", round(time.time() - t0), "s", flush=True)
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    with open(a.out, "w") as fh:
        json.dump(result, fh, default=float)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
