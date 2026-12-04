"""Tests against the live archives (MAST and the NASA Exoplanet Archive).

The other validation scripts work offline. This script makes sure that the live
connectors give the same data as the reference files of Ivshina & Winn (2022).

Check 1  The NASA Exoplanet Archive download gives a usable catalog.
Check 2  Sector discovery on MAST finds the newest sector with SPOC light curves.
Check 3  The target query finds WASP-12 in each of its sectors, and only there.
Check 4  The light curves from MAST agree with the reference files (sectors 20
         and 43), and give the same transit times.
Check 5  The full pipeline polls MAST for WASP-12 b, as the service does, and
         measures all TESS sectors.
Check 6  (optional, --catalog-sector) The full pipeline processes one sector for
         all planets in the NASA Exoplanet Archive. This measures the time that
         the service uses for each sector.

Each check records its error and does not stop the other checks. The exit code
is 1 if a check fails.

Usage:  python -I validation/run_live.py --tt /path/to/transit-timing/tt
"""

from __future__ import annotations

import argparse
import json
import os
import re
import time
import traceback
from collections import Counter
from collections.abc import Callable, Sequence
from dataclasses import asdict
from typing import Any

import lightkurve as lk
import numpy as np
import pandas as pd

from ephemwatch.models import LightCurve, Planet
from ephemwatch.pipeline import Pipeline
from ephemwatch.sources.catalog import fetch_exoplanet_archive, load_ivshina_winn_targets
from ephemwatch.sources.local import LocalSource, read_fits_lightcurve
from ephemwatch.sources.mast import MastSource
from ephemwatch.sources.published import normalise_timings
from ephemwatch.store import Store
from ephemwatch.units import DAYS_PER_YEAR, MINUTES_PER_DAY
from ephemwatch.units import SECONDS_PER_DAY as DAY

NAME = "WASP-012"
REFERENCE_SECTORS = (20, 43)


class FixedSectors:
    """A source that shows only the given sectors of another source."""

    def __init__(self, inner: Any, sectors: Sequence[int]):
        self.inner, self.sectors, self.name = inner, list(sectors), inner.name

    def available_sectors(self) -> list[int]:
        return self.sectors

    def targets_in_sector(self, sector: int, planets: Sequence[Planet]) -> list[Planet]:
        return self.inner.targets_in_sector(sector, planets)

    def get_lightcurve(self, planet: Planet, sector: int) -> LightCurve | None:
        return self.inner.get_lightcurve(planet, sector)


def run_check(results: dict, key: str, fn: Callable[[], dict]) -> None:
    t0 = time.time()
    try:
        out = fn()
        results[key] = {"ok": bool(out.pop("ok", True)), **out}
    except Exception as ex:
        results[key] = {"ok": False, "error": f"{type(ex).__name__}: {ex}", "trace": traceback.format_exc()}
    results[key]["runtime_s"] = round(time.time() - t0, 1)
    print(f"{key}: ok={results[key]['ok']} ({results[key]['runtime_s']} s)", flush=True)


def new_store(planet: Planet, t4: pd.DataFrame) -> Store:
    store = Store()
    store.upsert_planet(planet)
    d = t4[(t4.System == NAME) & (t4.Reference != "This work")]
    rows = [
        (float(r.T_mid), float(r["Uncertainty (days)"]), str(r["Time System"]), str(r.Reference))
        for _, r in d.iterrows()
    ]
    store.add_timings(normalise_timings(planet, rows))
    return store


def tess_timings(store: Store) -> list:
    return [m for m in store.timings(NAME, accepted_only=False) if m.source == "TESS-SPOC"]


def match(ours: list, ref_tc: np.ndarray, ref_err: np.ndarray | None = None) -> list[dict]:
    out = []
    for m in ours:
        j = int(np.argmin(np.abs(ref_tc - m.tc)))
        if abs(ref_tc[j] - m.tc) < 0.05:
            row = {
                "sector": m.sector,
                "accepted": m.accepted,
                "diff_s": (m.tc - ref_tc[j]) * DAY,
                "err_s": m.tc_err * DAY,
            }
            if ref_err is not None:
                row["ref_err_s"] = float(ref_err[j]) * DAY
            out.append(row)
    return out


def check_archive(iw: Planet) -> dict:
    planets = fetch_exoplanet_archive()
    by_name = {p.name: p for p in planets}
    w = by_name.get("WASP-12 b")
    out: dict[str, Any] = {
        "n_planets": len(planets),
        "n_with_tic": sum(p.tic is not None for p in planets),
        "n_errors_assumed": sum(bool(p.meta.get("errors_assumed")) for p in planets),
        "wasp12_found": w is not None,
    }
    if w is not None:
        n = round((w.t0 - iw.t0) / iw.period)
        out |= {
            "wasp12_tic": w.tic,
            "wasp12_period_diff_s": (w.period - iw.period) * DAY,
            "wasp12_t0_offset_min": (w.t0 - (iw.t0 + n * iw.period)) * MINUTES_PER_DAY,
        }
    out["ok"] = len(planets) > 1000 and w is not None and w.tic == iw.tic
    return out


def check_sectors() -> dict:
    src = MastSource()
    probe, calls = src._sector_has_data, []

    def counted(sector: int) -> bool:
        calls.append(sector)
        return probe(sector)

    src._sector_has_data = counted  # type: ignore[method-assign]
    sectors = src.available_sectors()
    return {
        "latest_sector": max(sectors),
        "n_sectors": len(sectors),
        "queries": calls,
        "ok": max(sectors) >= 90 and len(calls) <= 15,
    }


def reference_sectors(tic: int) -> list[int]:
    """Sectors with a SPOC 2-min light curve, from lightkurve directly (not from MastSource)."""
    sr = lk.search_lightcurve(f"TIC {tic}", mission="TESS", author="SPOC", exptime=120)
    found = {int(s) for m in sr.mission for s in re.findall(r"Sector (\d+)", str(m))}
    return sorted(found)


def check_targets(planet: Planet, all_planets: list[Planet]) -> dict:
    src = MastSource()
    ref = reference_sectors(int(planet.tic or 0))
    absent = [s for s in (1, 2, 30, 60) if s not in ref]
    found_in = [s for s in ref if src.targets_in_sector(s, [planet])]
    false_hits = [s for s in absent if src.targets_in_sector(s, [planet])]
    t0 = time.time()
    many = src.targets_in_sector(20, all_planets)
    return {
        "wasp12_reference_sectors": ref,
        "wasp12_found_in": found_in,
        "wasp12_false_hits": false_hits,
        "sector20_targets_from_all_planets": len(many),
        "sector20_batch_query_s": round(time.time() - t0, 1),
        "wasp12_in_batch": any(p.name == planet.name for p in many),
        "ok": found_in == ref and not false_hits and any(p.name == planet.name for p in many),
    }


def compare_lightcurves(live: LightCurve, ref: LightCurve) -> dict:
    a, b = live.clean(), ref.clean()
    j = np.clip(np.searchsorted(b.time, a.time), 1, b.time.size - 1)
    nearest = np.where(np.abs(b.time[j - 1] - a.time) < np.abs(b.time[j] - a.time), j - 1, j)
    dt = (a.time - b.time[nearest]) * DAY
    same = np.abs(dt) < 1.0
    corr = np.corrcoef(a.flux[same], b.flux[nearest[same]])[0, 1] if same.sum() > 10 else np.nan
    return {
        "n_live": int(a.time.size),
        "n_reference": int(b.time.size),
        "frac_live_matched": float(same.mean()),
        "median_abs_dt_s": float(np.median(np.abs(dt[same]))) if same.any() else None,
        "flux_correlation": float(corr),
        "rel_err_live": float(np.median(a.flux_err)),
        "rel_err_reference": float(np.median(b.flux_err)),
    }


def check_lightcurves(planet: Planet, tt: str, t4: pd.DataFrame) -> dict:
    files = {(NAME, s): os.path.join(tt, "4_data", NAME, f"{NAME}_{s}.fits") for s in REFERENCE_SECTORS}
    live_src = MastSource()
    per_sector = {}
    for s in REFERENCE_SECTORS:
        live = live_src.get_lightcurve(planet, s)
        if live is None:
            per_sector[s] = {"error": "no light curve from MAST"}
            continue
        per_sector[s] = compare_lightcurves(live, read_fits_lightcurve(files[(NAME, s)], s))
    with new_store(planet, t4) as s_live, new_store(planet, t4) as s_ref:
        Pipeline(s_live, FixedSectors(live_src, REFERENCE_SECTORS)).poll()
        Pipeline(s_ref, LocalSource(files)).poll()
        ref = tess_timings(s_ref)
        pairs = match(tess_timings(s_live), np.array([m.tc for m in ref]))
    diffs = np.array([p["diff_s"] for p in pairs])
    ok = all("error" not in v and v["frac_live_matched"] > 0.95 for v in per_sector.values())
    return {
        "sectors": per_sector,
        "n_live_transits": len(pairs),
        "n_reference_transits": len(ref),
        "transit_diff_median_abs_s": float(np.median(np.abs(diffs))) if diffs.size else None,
        "transit_diff_max_abs_s": float(np.max(np.abs(diffs))) if diffs.size else None,
        "ok": ok and diffs.size >= 0.9 * len(ref) and diffs.size > 0 and float(np.max(np.abs(diffs))) < 30.0,
    }


def check_full_poll(planet: Planet, t4: pd.DataFrame, latest: int | None) -> dict:
    iw_tess = t4[(t4.System == NAME) & (t4.Reference == "This work")]
    with new_store(planet, t4) as store:
        pipe = Pipeline(store, MastSource(known_max=latest))
        reports = pipe.poll()
        ours = tess_timings(store)
        res = pipe.last_update.get(NAME)
        pairs = match(ours, iw_tess.T_mid.values, iw_tess["Uncertainty (days)"].values)
        by_sector: dict[int, dict[str, int]] = {}
        for m in ours:
            d = by_sector.setdefault(int(m.sector or -1), {"measured": 0, "accepted": 0})
            d["measured"] += 1
            d["accepted"] += int(m.accepted)
        latest_pub = [r for r in store.latest_published() if r.planet == NAME]
    acc = [p for p in pairs if p["accepted"]]
    out: dict[str, Any] = {
        "sectors_polled": len(reports),
        "sectors_with_wasp12": sorted(by_sector),
        "transits_by_sector": {str(k): v for k, v in sorted(by_sector.items())},
        "errors_in_reports": sum(r.errors for r in reports),
        "reports_with_targets": [asdict(r) for r in reports if r.planets],
        "matched_iw": len(acc),
        "iw_tess_transits": len(iw_tess),
        "diff_iw_median_abs_s": float(np.median(np.abs([p["diff_s"] for p in acc]))) if acc else None,
    }
    if res is not None:
        out |= {
            "status": str(res.status),
            "flags": [
                {"code": str(f.code), "severity": str(f.severity), "message": f.message} for f in res.flags
            ],
        }
        if res.fit is not None:
            out |= {"n_used": res.fit.n_used, "span_years": res.fit.span_days() / DAYS_PER_YEAR}
        if res.quadratic is not None:
            rate, err = res.quadratic.dpdt_ms_per_yr()
            out |= {"dpdt_ms_per_yr": rate, "dpdt_err_ms_per_yr": err}
    out["published_versions"] = len(latest_pub)
    out["ok"] = out["errors_in_reports"] == 0 and len(by_sector) >= 3 and len(acc) >= 0.9 * len(iw_tess)
    return out


def check_catalog_sector(sector: int) -> dict:
    planets = fetch_exoplanet_archive()
    with Store() as store:
        for p in planets:
            store.upsert_planet(p)
        pipe = Pipeline(store, FixedSectors(MastSource(), [sector]))
        t0 = time.time()
        report = pipe.poll()[0]
        runtime = time.time() - t0
        updates = list(pipe.last_update.values())
    return {
        "sector": sector,
        "catalog_planets": len(planets),
        "report": asdict(report),
        "poll_runtime_s": round(runtime, 1),
        "s_per_planet": round(runtime / max(report.planets, 1), 2),
        "statuses": dict(Counter(str(u.status) for u in updates)),
        "flag_counts": dict(Counter(str(f.code) for u in updates for f in u.flags)),
        "ok": report.planets > 20 and report.errors <= 0.05 * report.planets,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tt", required=True, help="path to a local clone of transit-timing/tt")
    ap.add_argument("--out", default="live_results.json")
    ap.add_argument("--catalog-sector", default=None, help="run check 6 on this sector, or on 'latest'")
    a = ap.parse_args()
    db = os.path.join(a.tt, "3_database")
    all_planets = load_ivshina_winn_targets(os.path.join(db, "1_target_list.csv"))
    planet = {p.name: p for p in all_planets}[NAME]
    t4 = pd.read_csv(os.path.join(db, "table4.csv"))
    results: dict[str, Any] = {}
    run_check(results, "1_archive", lambda: check_archive(planet))
    run_check(results, "2_sectors", check_sectors)
    latest = results["2_sectors"].get("latest_sector")
    run_check(results, "3_targets", lambda: check_targets(planet, all_planets))
    run_check(results, "4_lightcurves", lambda: check_lightcurves(planet, a.tt, t4))
    run_check(results, "5_full_poll", lambda: check_full_poll(planet, t4, latest))
    if a.catalog_sector:
        sector = latest if a.catalog_sector == "latest" else int(a.catalog_sector)
        run_check(results, "6_catalog_sector", lambda: check_catalog_sector(int(sector or 0)))
    with open(a.out, "w") as fh:
        json.dump(results, fh, indent=1, default=float)
    print("=== LIVE RESULTS ===")
    print(
        json.dumps(
            {k: {kk: vv for kk, vv in v.items() if kk != "trace"} for k, v in results.items()},
            indent=1,
            default=float,
        )
    )
    print("=== END ===")
    for k, v in results.items():
        if "trace" in v:
            print(f"--- trace for {k} ---\n{v['trace']}")
    return 0 if all(v["ok"] for v in results.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
