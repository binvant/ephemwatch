"""Planet catalogs: the sources of the first ephemerides and of the target lists."""

from __future__ import annotations

import csv
import io
import logging
import math
import urllib.request
from collections.abc import Mapping
from pathlib import Path

from ..models import Planet

log = logging.getLogger(__name__)

EXOPLANET_ARCHIVE_TAP = (
    "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?format=csv&query="
    "select+pl_name,tic_id,ra,dec,pl_orbper,pl_orbpererr1,pl_tranmid,pl_tranmiderr1,"
    "pl_trandur,pl_trandep+from+pscomppars+where+tran_flag=1"
)


def _num(x: object) -> float | None:
    """Parse a finite float. Return None for blanks, NaN or bad text."""
    try:
        v = float(x)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def _required(row: Mapping[str, str], *keys: str) -> list[float] | None:
    vals = [_num(row.get(k)) for k in keys]
    if any(v is None for v in vals):
        return None
    return [v for v in vals if v is not None]


def load_ivshina_winn_targets(path: str | Path) -> list[Planet]:
    """Target list of Ivshina & Winn (2022), ``3_database/1_target_list.csv``."""
    out = []
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            vals = _required(
                r,
                "period",
                "Perioderr",
                "t0",
                "T0err",
                "duration",
                "RAh",
                "RAm",
                "RAs",
                "Decd",
                "Decm",
                "Decs",
            )
            if vals is None:
                log.warning("skipped %s: no ephemeris or no coordinates", r.get("System"))
                continue
            period, period_err, t0, t0_err, duration, rah, ram, ras, decd, decm, decs = vals
            sign = -1.0 if math.copysign(1.0, decd) < 0 else 1.0  # keeps the sign of "-00"
            depth = _num(r.get("R_b_over_R_A_squared")) or (_num(r.get("depth")) or 1.0) / 100
            tic = _num(r.get("TIC"))
            out.append(
                Planet(
                    name=r["System"].strip(),
                    period=period,
                    period_err=period_err,
                    t0=t0,
                    t0_err=t0_err,
                    duration=duration,
                    depth=depth,
                    tic=int(tic) if tic else None,
                    ra=15 * (rah + ram / 60 + ras / 3600),
                    dec=sign * (abs(decd) + decm / 60 + decs / 3600),
                    meta={"ephemeris_reference": r.get("Ephemeris_reference", "")},
                )
            )
    return out


def load_planet_csv(path: str | Path) -> list[Planet]:
    """Generic CSV: name,tic,ra,dec,period,period_err,t0,t0_err,duration,depth[,t0_label].

    Times are in BJD_TDB, durations are in days, and the depth is a fraction.
    """
    out = []
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            vals = _required(r, "period", "period_err", "t0", "t0_err", "duration", "depth")
            if vals is None:
                log.warning("skipped %s: a required value is empty", r.get("name"))
                continue
            period, period_err, t0, t0_err, duration, depth = vals
            out.append(
                Planet(
                    name=r["name"],
                    tic=int(r["tic"]) if r.get("tic") else None,
                    ra=_num(r.get("ra")),
                    dec=_num(r.get("dec")),
                    period=period,
                    period_err=period_err,
                    t0=t0,
                    t0_err=t0_err,
                    duration=duration,
                    depth=depth,
                    t0_label=r.get("t0_label") or "BJD_TDB",
                )
            )
    return out


def parse_exoplanet_archive(text: str) -> list[Planet]:
    """Parse the TAP CSV of transiting planets from the NASA Exoplanet Archive.

    If an uncertainty is empty, the function uses a conservative default (P*1e-5
    or 0.01 d) and records this in ``meta`` for audits.
    """
    out = []
    for r in csv.DictReader(io.StringIO(text)):
        period, t0, dur_h = _num(r.get("pl_orbper")), _num(r.get("pl_tranmid")), _num(r.get("pl_trandur"))
        if not period or not t0 or not dur_h:
            continue
        p_err, t_err = _num(r.get("pl_orbpererr1")), _num(r.get("pl_tranmiderr1"))
        tic = (r.get("tic_id") or "").replace("TIC", "").strip()
        out.append(
            Planet(
                name=r["pl_name"],
                tic=int(tic) if tic.isdigit() else None,
                ra=_num(r.get("ra")),
                dec=_num(r.get("dec")),
                period=period,
                period_err=p_err or period * 1e-5,
                t0=t0,
                t0_err=t_err or 0.01,
                duration=dur_h / 24.0,
                depth=(_num(r.get("pl_trandep")) or 1.0) / 100.0,
                t0_label="BJD_TDB",
                meta={"errors_assumed": p_err is None or t_err is None},
            )
        )
    return out


def fetch_exoplanet_archive(timeout: float = 120.0) -> list[Planet]:  # pragma: no cover - needs network
    """Download all transiting planets from the NASA Exoplanet Archive."""
    with urllib.request.urlopen(EXOPLANET_ARCHIVE_TAP, timeout=timeout) as resp:
        return parse_exoplanet_archive(resp.read().decode())
