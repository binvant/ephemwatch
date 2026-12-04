"""Injection-recovery tests on a simulated planet population.

Each simulated planet has discovery-era timings in mixed time systems and a
catalog ephemeris from these timings. It also has 2 to 4 TESS sectors in a
period of 1 to 8 years. The full event-driven pipeline processes the sectors one by one, as with
live data. Because the true transit times are known, the script measures:

  * the accuracy of each transit time and the calibration of its error bar (pulls)
  * the transits that the quality gates reject, and if the accepted transits are safe
  * the accuracy and calibration of the published ephemeris for later predictions
  * the detection rates of the anomaly flags (decay, TTV, incorrect time-system
    label) and the false-alarm rates on clean planets

Usage:  python validation/run_injection.py [--n-scale 1.0] [--seed 42]
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from dataclasses import asdict
from multiprocessing import Pool

import numpy as np

from ephemwatch.config import Config, EphemerisConfig
from ephemwatch.models import Shape
from ephemwatch.pipeline import Pipeline
from ephemwatch.shape import t14
from ephemwatch.sources.synthetic import (
    SyntheticSource,
    Truth,
    history_measurements,
    make_history,
    sector_start,
)
from ephemwatch.store import Store
from ephemwatch.units import MINUTES_PER_DAY, SECONDS_PER_DAY

YEAR_SECTORS = [range(1, 14), range(27, 40), range(61, 70), range(87, 97)]
CATEGORIES = {  # name: count
    "clean_with_history": 60,
    "clean_catalog_only": 40,
    "decay": 25,
    "ttv": 25,
    "mislabel": 25,
    "hard": 25,
}


def draw_truth(name: str, category: str, rng) -> tuple[Truth, dict]:
    P = float(np.exp(rng.uniform(np.log(0.8), np.log(12.0))))
    hard = category == "hard"
    rp = rng.uniform(0.04, 0.10) if hard else rng.uniform(0.06, 0.16)
    a = 4.2 * P ** (2 / 3) * rng.uniform(0.8, 1.3)
    b = rng.uniform(0, 0.85)
    inc = float(np.degrees(np.arccos(b / a)))
    shape = Shape(rp=rp, a=a, inc=inc, u1=rng.uniform(0.25, 0.5), u2=rng.uniform(0.1, 0.3))
    years = sorted(rng.choice(4, size=int(rng.integers(2, 5)), replace=False))
    sectors = [int(rng.choice(list(YEAR_SECTORS[y]))) for y in years]
    tr = Truth(
        name=name,
        period=P,
        t0=float(rng.uniform(2455000, 2457200)),
        shape=shape,
        ra=float(rng.uniform(0, 360)),
        dec=float(np.degrees(np.arcsin(rng.uniform(-1, 1)))),
        sectors=sectors,
        white_ppm=float(rng.uniform(2500, 6000) if hard else rng.uniform(400, 2500)),
        red_ppm=float(rng.uniform(500, 1500) if hard else rng.uniform(0, 400)),
        red_tau_min=float(rng.uniform(20, 120)),
        var_amp=float(rng.uniform(0, 0.005)),
        var_period=float(rng.uniform(1, 15)),
        flare_rate_per_day=float(0.5 if hard else rng.uniform(0, 0.2)),
        category=category,
    )
    n_last = (sector_start(max(sectors)) + 27.4 - tr.t0) / P
    info = {}
    if category == "decay":
        amp_min = float(rng.uniform(2, 15))
        tr.dpdn = -2 * amp_min / 1440 / n_last**2
        info["decay_amp_min"] = amp_min
        info["dpdt_ms_per_yr"] = tr.dpdn / P * 365.25 * 86400e3
    if category == "ttv":
        tr.ttv_amp = float(rng.uniform(2, 10)) / 1440
        tr.ttv_period = float(rng.uniform(30, 300))
        tr.ttv_phase = float(rng.uniform(0, 2 * np.pi))
        info["ttv_amp_min"] = tr.ttv_amp * 1440
        info["ttv_period_epochs"] = tr.ttv_period
    return tr, info


def run_one(args):
    name, category, seed = args
    rng = np.random.default_rng(seed)
    tr, info = draw_truth(name, category, rng)
    cat, rows = make_history(tr, rng, n_refs=int(rng.integers(2, 5)), mislabel=category == "mislabel")
    store = Store()
    store.upsert_planet(cat)
    if category != "clean_catalog_only":
        store.add_timings(history_measurements(cat, rows))
    src = SyntheticSource([tr], seed=seed)
    # Simulated papers give correct errors, so do not increase the literature errors here.
    cfg = Config(ephemeris=EphemerisConfig(literature_error_scale=1.0, literature_error_floor_s=0.0))
    pipe = Pipeline(store, src, cfg)
    t_start = time.time()
    reports = pipe.poll()
    runtime = time.time() - t_start

    T14 = t14(tr.shape, tr.period)
    transits = []
    for r in store.timings(name, accepted_only=False):
        if r.source != "TESS-SPOC" or r.sector is None:
            continue
        n = int(r.metrics["epoch_hint"])
        true = float(tr.tc(n))
        flare_hit = any(
            true - 0.5 * T14 - 0.03 < ft < true + 0.5 * T14 for ft in src.log[(name, r.sector)].flare_times
        )
        ok_err = bool(np.isfinite(r.tc_err) and r.tc_err > 0)
        transits.append(
            {
                "accepted": r.accepted,
                "reasons": r.reasons,
                "err_s": r.tc_err * SECONDS_PER_DAY,
                "offset_s": (r.tc - true) * SECONDS_PER_DAY,
                "pull": (r.tc - true) / r.tc_err if ok_err else None,
                "snr": r.metrics.get("snr"),
                "beta": r.metrics.get("beta"),
                "coverage": r.metrics.get("coverage"),
                "flare_in_window": bool(flare_hit),
                "sector": r.sector,
            }
        )

    versions = store.ephemeris_history(name)
    final = store.latest_ephemeris(name)
    out = {
        "name": name,
        "category": category,
        "info": info,
        "runtime_s": runtime,
        "sectors": tr.sectors,
        "transits": transits,
        "reports": [asdict(rep) for rep in reports],
        "statuses": [v.status for v in versions],
        "flag_codes": sorted({f["code"] for v in versions for f in v.flags}),
        "flag_severity": {f["code"]: f["severity"] for v in versions for f in v.flags},
        "final_flags": versions[-1].flag_codes if versions else [],
    }
    last = pipe.last_update.get(name)
    if last is not None and last.quadratic is not None and last.fit is not None:
        rate, rate_err = last.quadratic.dpdt_ms_per_yr()
        out["quad_dpdt_ms_per_yr"] = rate
        out["quad_dpdt_err_ms_per_yr"] = rate_err
        true_rate = info.get("dpdt_ms_per_yr", 0.0)
        out["decay_expected_sigma"] = abs(true_rate) / rate_err if rate_err > 0 else 0.0
        out["n_used"] = last.fit.n_used
    # forward prediction 2 years after the last sector
    n_future = round((sector_start(max(tr.sectors)) + 27.4 + 730 - cat.t0) / cat.period)
    true_future = float(tr.tc(n_future))
    if final is not None:
        tp, sp = final.as_prior().predict(n_future)
        out["pred_err_min"] = float(sp * MINUTES_PER_DAY)
        out["pred_offset_min"] = float((tp - true_future) * MINUTES_PER_DAY)
        out["pred_pull"] = float((tp - true_future) / sp)
    store.close()
    tc_cat = cat.t0 + n_future * cat.period
    sc = float(np.sqrt(cat.t0_err**2 + (n_future * cat.period_err) ** 2))
    out["catalog_offset_min"] = float((tc_cat - true_future) * MINUTES_PER_DAY)
    out["catalog_err_min"] = sc * MINUTES_PER_DAY
    out["catalog_pull"] = float((tc_cat - true_future) / sc)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-scale", type=float, default=1.0)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", default=os.path.join(os.path.dirname(__file__), "results", "injection.json"))
    ap.add_argument("--procs", type=int, default=os.cpu_count() or 1)
    a = ap.parse_args()
    jobs = []
    k = 0
    for cat, n in CATEGORIES.items():
        for i in range(max(1, round(n * a.n_scale))):
            jobs.append((f"{cat}-{i:03d}", cat, a.seed * 100000 + k))
            k += 1
    t0 = time.time()
    with Pool(a.procs) as pool:
        results = []
        for i, r in enumerate(pool.imap_unordered(run_one, jobs, chunksize=1)):
            results.append(r)
            if (i + 1) % 20 == 0:
                print(f"{i + 1}/{len(jobs)} planets done ({time.time() - t0:.0f} s)", flush=True)
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    with open(a.out, "w") as fh:
        json.dump({"seed": a.seed, "n": len(results), "wall_s": time.time() - t0, "results": results}, fh)
    print(f"wrote {a.out} ({len(results)} planets, {time.time() - t0:.0f} s)")


if __name__ == "__main__":
    sys.exit(main())
