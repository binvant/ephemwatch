"""Published (historical) transit times: read them and normalize their time systems to BJD_TDB."""

from __future__ import annotations

import csv
from collections import defaultdict
from collections.abc import Iterable
from pathlib import Path

import numpy as np

from ..models import Planet, TransitMeasurement
from ..timesys import TimeSystemError, to_bjd_tdb

#: (mid-time as published, uncertainty in days, time-system label, reference)
PublishedTiming = tuple[float, float, str, str]


def normalise_timings(
    planet: Planet, rows: Iterable[PublishedTiming], source: str = "literature"
) -> list[TransitMeasurement]:
    """Convert published timings to BJD_TDB measurements.

    If the function cannot parse or convert the label of a row, it keeps the row,
    marks it as rejected and records the reason. No row disappears without a record.
    """
    out = []
    for tc, err, label, ref in rows:
        reasons: list[str] = []
        metrics: dict[str, float] = {}
        try:
            val, lab = to_bjd_tdb([tc], label, planet.ra, planet.dec)
            bjd = float(val[0])
            if lab.assumed:
                metrics["time_scale_assumed"] = 1.0
            accepted = bool(np.isfinite(err) and err > 0)
            if not accepted:
                reasons.append("missing_uncertainty")
        except TimeSystemError as ex:
            bjd, accepted = float(tc), False
            reasons.append(f"time_system:{ex}")
        out.append(
            TransitMeasurement(
                planet=planet.name,
                tc=bjd,
                tc_err=float(err),
                source=source,
                reference=str(ref),
                label=str(label),
                accepted=accepted,
                reasons=reasons,
                metrics=metrics,
            )
        )
    return out


def read_timings_csv(path: str | Path) -> dict[str, list[PublishedTiming]]:
    """Read a CSV with the columns planet,tc,tc_err,label[,reference]. Return the rows for each planet."""
    by_planet: dict[str, list[PublishedTiming]] = defaultdict(list)
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            by_planet[row["planet"]].append(
                (float(row["tc"]), float(row["tc_err"]), row["label"], row.get("reference") or "")
            )
    return dict(by_planet)
