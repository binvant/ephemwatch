"""Write the public outputs: the catalog (JSON and CSV), the review queue and the changelog."""

from __future__ import annotations

import csv
import json
from dataclasses import asdict
from pathlib import Path
from typing import Any

import numpy as np

from . import PIPELINE_VERSION
from .store import EphemerisRecord, Store
from .units import DAYS_PER_YEAR, SECONDS_PER_DAY


def catalog_entry(rec: EphemerisRecord) -> dict[str, Any]:
    """Public, human-readable form of one ephemeris version."""
    return {
        "planet": rec.planet,
        "version": rec.version,
        "t0_bjd_tdb": round(rec.t0, 7),
        "t0_err_s": round(float(np.sqrt(rec.cov[0, 0])) * SECONDS_PER_DAY, 2),
        "period_days": round(rec.period, 10),
        "period_err_s": round(float(np.sqrt(rec.cov[1, 1])) * SECONDS_PER_DAY, 4),
        "t0_period_cov_days2": float(rec.cov[0, 1]),
        "jitter_s": round(rec.jitter * SECONDS_PER_DAY, 2),
        "n_transits": rec.n_used,
        "span_years": round(rec.span_days / DAYS_PER_YEAR, 2),
        "flags": rec.flag_codes,
        "trigger": rec.trigger,
        "updated_at": rec.created_at,
        "pipeline_version": rec.pipeline_version,
    }


def _changelog_line(rec: EphemerisRecord) -> str:
    codes = ", ".join(rec.flag_codes) or "clean"
    return (
        f"- {rec.created_at} **{rec.planet}** v{rec.version} {rec.status} "
        f"(P={rec.period:.8f} d, {rec.n_used} transits; {codes}; {rec.trigger})"
    )


def export(store: Store, out_dir: str | Path) -> dict[str, int]:
    """Write catalog.json, catalog.csv, review_queue.json and CHANGELOG.md."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    catalog = [catalog_entry(r) for r in store.latest_published()]
    meta = {
        "pipeline_version": PIPELINE_VERSION,
        "n_planets": len(catalog),
        "time_system": "BJD_TDB",
        "usage": "T(n) = t0_bjd_tdb + n * period_days",
    }
    (out / "catalog.json").write_text(json.dumps({"meta": meta, "planets": catalog}, indent=1))
    if catalog:
        with (out / "catalog.csv").open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(catalog[0]))
            w.writeheader()
            for c in catalog:
                w.writerow({**c, "flags": ";".join(c["flags"])})
    review = [asdict(item) for item in store.review_items()]
    (out / "review_queue.json").write_text(json.dumps(review, indent=1))
    lines = ["# Changelog", "", *(_changelog_line(r) for r in store.recent_ephemerides())]
    (out / "CHANGELOG.md").write_text("\n".join(lines) + "\n")
    return {"catalog": len(catalog), "review_items": len(review)}
