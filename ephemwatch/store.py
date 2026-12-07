"""SQLite state.

The store keeps:

* the planets
* each measured timing, with its provenance and the reason for acceptance or rejection
* the versioned ephemerides
* the processed sectors (for idempotency)
* the review queue for a person

The store returns typed records, never raw database rows.
"""

from __future__ import annotations

import json
import sqlite3
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from types import TracebackType
from typing import Any

import numpy as np

from . import PIPELINE_VERSION
from .ephemeris import EphemerisFit, Prior
from .models import Flag, FlagCode, Planet, Shape, Status, TransitMeasurement
from .units import SECONDS_PER_DAY

SCHEMA = """
CREATE TABLE IF NOT EXISTS planets (
    name TEXT PRIMARY KEY,
    data TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS timings (
    id INTEGER PRIMARY KEY,
    planet TEXT NOT NULL,
    tc REAL NOT NULL,
    tc_err REAL NOT NULL,
    source TEXT NOT NULL,
    reference TEXT NOT NULL DEFAULT '',
    sector INTEGER,
    label TEXT NOT NULL,
    accepted INTEGER NOT NULL,
    reasons TEXT NOT NULL,
    metrics TEXT NOT NULL,
    pipeline_version TEXT NOT NULL,
    created_at TEXT NOT NULL,
    tc_key INTEGER NOT NULL,
    UNIQUE (planet, source, reference, tc_key)
);
CREATE INDEX IF NOT EXISTS timings_planet ON timings (planet, accepted);
CREATE TABLE IF NOT EXISTS ephemerides (
    id INTEGER PRIMARY KEY,
    planet TEXT NOT NULL,
    version INTEGER NOT NULL,
    status TEXT NOT NULL,
    model TEXT NOT NULL,
    n_ref INTEGER NOT NULL,
    t0 REAL NOT NULL,
    period REAL NOT NULL,
    cov TEXT NOT NULL,
    jitter REAL NOT NULL,
    n_used INTEGER NOT NULL,
    span_days REAL NOT NULL,
    flags TEXT NOT NULL,
    trigger TEXT NOT NULL,
    pipeline_version TEXT NOT NULL,
    created_at TEXT NOT NULL,
    UNIQUE (planet, version)
);
CREATE TABLE IF NOT EXISTS processed (
    sector INTEGER NOT NULL,
    source TEXT NOT NULL,
    pipeline_version TEXT NOT NULL,
    status TEXT NOT NULL,
    n_planets INTEGER NOT NULL,
    finished_at TEXT NOT NULL,
    PRIMARY KEY (sector, source, pipeline_version)
);
CREATE TABLE IF NOT EXISTS review_queue (
    id INTEGER PRIMARY KEY,
    planet TEXT NOT NULL,
    code TEXT NOT NULL,
    severity TEXT NOT NULL,
    message TEXT NOT NULL,
    evidence TEXT NOT NULL,
    ephemeris_id INTEGER,
    created_at TEXT NOT NULL,
    resolved INTEGER NOT NULL DEFAULT 0
);
CREATE TABLE IF NOT EXISTS meta (
    key TEXT PRIMARY KEY,
    value TEXT NOT NULL
);
"""


# --------------------------------------------------------------------------- #
# Records
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class EphemerisRecord:
    """One stored ephemeris version."""

    id: int
    planet: str
    version: int
    status: str
    model: str
    n_ref: int
    t0: float  # BJD_TDB at epoch n_ref
    period: float
    cov: np.ndarray  # 2x2 (t0, period)
    jitter: float
    n_used: int
    span_days: float
    flags: list[dict[str, Any]]
    trigger: str
    pipeline_version: str
    created_at: str

    def as_prior(self) -> Prior:
        """Return this ephemeris at epoch 0 (catalog numbers)."""
        return Prior.from_reference(self.t0, self.period, self.cov, self.n_ref)

    @property
    def flag_codes(self) -> list[str]:
        return [f["code"] for f in self.flags]


@dataclass(frozen=True)
class ReviewItem:
    id: int
    planet: str
    code: str
    severity: str
    message: str
    evidence: dict[str, Any]
    ephemeris_id: int | None
    created_at: str
    resolved: bool


# --------------------------------------------------------------------------- #
def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _jsonable(x: Any) -> Any:
    if isinstance(x, dict):
        return {k: _jsonable(v) for k, v in x.items()}
    if isinstance(x, list | tuple):
        return [_jsonable(v) for v in x]
    if isinstance(x, np.floating | np.integer):
        return x.item()
    if isinstance(x, np.ndarray):
        return x.tolist()
    return x


def _ephemeris_record(r: sqlite3.Row) -> EphemerisRecord:
    return EphemerisRecord(
        id=r["id"],
        planet=r["planet"],
        version=r["version"],
        status=r["status"],
        model=r["model"],
        n_ref=r["n_ref"],
        t0=r["t0"],
        period=r["period"],
        cov=np.array(json.loads(r["cov"])),
        jitter=r["jitter"],
        n_used=r["n_used"],
        span_days=r["span_days"],
        flags=json.loads(r["flags"]),
        trigger=r["trigger"],
        pipeline_version=r["pipeline_version"],
        created_at=r["created_at"],
    )


def _timing(r: sqlite3.Row) -> TransitMeasurement:
    return TransitMeasurement(
        planet=r["planet"],
        tc=r["tc"],
        tc_err=r["tc_err"],
        source=r["source"],
        reference=r["reference"],
        sector=r["sector"],
        label=r["label"],
        accepted=bool(r["accepted"]),
        reasons=json.loads(r["reasons"]),
        metrics=json.loads(r["metrics"]),
    )


# --------------------------------------------------------------------------- #
class Store:
    """Persistent state. Use it as a context manager to close the connection."""

    def __init__(self, path: str = ":memory:"):
        self.db = sqlite3.connect(path)
        self.db.row_factory = sqlite3.Row
        self.db.executescript(SCHEMA)

    def close(self) -> None:
        self.db.close()

    def __enter__(self) -> Store:
        return self

    def __exit__(
        self, exc_type: type[BaseException] | None, exc: BaseException | None, tb: TracebackType | None
    ) -> None:
        self.close()

    # ---------------------------------------------------------------- planets
    def upsert_planet(self, p: Planet) -> None:
        with self.db:
            self.db.execute(
                "INSERT INTO planets(name, data) VALUES (?, ?) "
                "ON CONFLICT(name) DO UPDATE SET data=excluded.data",
                (p.name, json.dumps(_jsonable(asdict(p)))),
            )

    def get_planet(self, name: str) -> Planet | None:
        r = self.db.execute("SELECT data FROM planets WHERE name=?", (name,)).fetchone()
        if r is None:
            return None
        d = json.loads(r["data"])
        if d.get("shape"):
            d["shape"] = Shape(**d["shape"])
        return Planet(**d)

    def require_planet(self, name: str) -> Planet:
        p = self.get_planet(name)
        if p is None:
            raise KeyError(f"unknown planet {name!r}")
        return p

    def list_planets(self) -> list[Planet]:
        names = [r["name"] for r in self.db.execute("SELECT name FROM planets ORDER BY name")]
        return [self.require_planet(n) for n in names]

    # ---------------------------------------------------------------- timings
    def _insert_timing(self, m: TransitMeasurement) -> None:
        key = round(float(m.tc) * SECONDS_PER_DAY) if np.isfinite(m.tc) else -1
        self.db.execute(
            "INSERT OR REPLACE INTO timings(planet, tc, tc_err, source, reference, sector, label, "
            "accepted, reasons, metrics, pipeline_version, created_at, tc_key) "
            "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)",
            (
                m.planet,
                float(m.tc),
                float(m.tc_err),
                m.source,
                m.reference,
                m.sector,
                m.label,
                int(m.accepted),
                json.dumps(m.reasons),
                json.dumps(_jsonable(m.metrics)),
                PIPELINE_VERSION,
                _now(),
                key,
            ),
        )

    def replace_sector_timings(
        self, planet: str, source: str, sector: int, rows: list[TransitMeasurement]
    ) -> None:
        """Idempotent: if you process a sector again, the new results replace the old results."""
        with self.db:
            self.db.execute(
                "DELETE FROM timings WHERE planet=? AND source=? AND sector=?", (planet, source, sector)
            )
            for m in rows:
                self._insert_timing(m)

    def add_timings(self, rows: list[TransitMeasurement]) -> None:
        with self.db:
            for m in rows:
                self._insert_timing(m)

    def timings(self, planet: str, accepted_only: bool = True) -> list[TransitMeasurement]:
        q = "SELECT * FROM timings WHERE planet=?" + (" AND accepted=1" if accepted_only else "")
        return [_timing(r) for r in self.db.execute(q + " ORDER BY tc", (planet,))]

    # ------------------------------------------------------------ ephemerides
    def add_ephemeris(
        self, planet: str, fit: EphemerisFit, flags: list[Flag], status: Status, trigger: str
    ) -> int:
        with self.db:
            r = self.db.execute(
                "SELECT COALESCE(MAX(version), 0) AS v FROM ephemerides WHERE planet=?", (planet,)
            ).fetchone()
            cur = self.db.execute(
                "INSERT INTO ephemerides(planet, version, status, model, n_ref, t0, period, cov, jitter, "
                "n_used, span_days, flags, trigger, pipeline_version, created_at) "
                "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                (
                    planet,
                    int(r["v"]) + 1,
                    str(status),
                    fit.model,
                    fit.n_ref,
                    fit.t0,
                    fit.period,
                    json.dumps(fit.cov[:2, :2].tolist()),
                    fit.jitter,
                    fit.n_used,
                    fit.span_days(),
                    json.dumps([_jsonable(asdict(f)) for f in flags]),
                    trigger,
                    PIPELINE_VERSION,
                    _now(),
                ),
            )
        if cur.lastrowid is None:  # pragma: no cover - sqlite always sets it on INSERT
            raise RuntimeError("insert failed")
        return int(cur.lastrowid)

    def latest_ephemeris(self, planet: str, status: Status = Status.PUBLISHED) -> EphemerisRecord | None:
        r = self.db.execute(
            "SELECT * FROM ephemerides WHERE planet=? AND status=? ORDER BY version DESC LIMIT 1",
            (planet, str(status)),
        ).fetchone()
        return None if r is None else _ephemeris_record(r)

    def ephemeris_history(self, planet: str) -> list[EphemerisRecord]:
        rows = self.db.execute("SELECT * FROM ephemerides WHERE planet=? ORDER BY version", (planet,))
        return [_ephemeris_record(r) for r in rows]

    def latest_published(self) -> list[EphemerisRecord]:
        """Return the live (latest published) version of each planet."""
        rows = self.db.execute(
            "SELECT e.* FROM ephemerides e JOIN (SELECT planet, MAX(version) v FROM ephemerides "
            "WHERE status=? GROUP BY planet) m ON e.planet=m.planet AND e.version=m.v ORDER BY e.planet",
            (str(Status.PUBLISHED),),
        )
        return [_ephemeris_record(r) for r in rows]

    def recent_ephemerides(self, limit: int = 500) -> list[EphemerisRecord]:
        rows = self.db.execute("SELECT * FROM ephemerides ORDER BY id DESC LIMIT ?", (limit,))
        return [_ephemeris_record(r) for r in rows]

    # ----------------------------------------------------- processed sectors
    def is_processed(self, sector: int, source: str) -> bool:
        r = self.db.execute(
            "SELECT 1 FROM processed WHERE sector=? AND source=? AND pipeline_version=? AND status='done'",
            (sector, source, PIPELINE_VERSION),
        ).fetchone()
        return r is not None

    def get_meta(self, key: str, default: str = "") -> str:
        r = self.db.execute("SELECT value FROM meta WHERE key=?", (key,)).fetchone()
        return str(r["value"]) if r is not None else default

    def set_meta(self, key: str, value: str) -> None:
        with self.db:
            self.db.execute("INSERT OR REPLACE INTO meta VALUES (?,?)", (key, value))

    def max_processed_sector(self, source: str) -> int | None:
        r = self.db.execute(
            "SELECT MAX(sector) AS s FROM processed WHERE source=? AND pipeline_version=? AND status='done'",
            (source, PIPELINE_VERSION),
        ).fetchone()
        return None if r["s"] is None else int(r["s"])

    def mark_processed(self, sector: int, source: str, n_planets: int, status: str = "done") -> None:
        with self.db:
            self.db.execute(
                "INSERT OR REPLACE INTO processed VALUES (?,?,?,?,?,?)",
                (sector, source, PIPELINE_VERSION, status, n_planets, _now()),
            )

    # ---------------------------------------------------------------- review
    def enqueue(self, planet: str, flags: list[Flag], ephemeris_id: int | None) -> None:
        """Add each REVIEW or BLOCK flag to the review queue for a person."""
        with self.db:
            for f in flags:
                if f.needs_human:
                    self.db.execute(
                        "INSERT INTO review_queue(planet, code, severity, message, evidence, "
                        "ephemeris_id, created_at) VALUES (?,?,?,?,?,?,?)",
                        (
                            planet,
                            str(f.code),
                            str(f.severity),
                            f.message,
                            json.dumps(_jsonable(f.evidence)),
                            ephemeris_id,
                            _now(),
                        ),
                    )

    def review_items(self, include_resolved: bool = False) -> list[ReviewItem]:
        q = "SELECT * FROM review_queue" + ("" if include_resolved else " WHERE resolved=0")
        return [
            ReviewItem(
                id=r["id"],
                planet=r["planet"],
                code=r["code"],
                severity=r["severity"],
                message=r["message"],
                evidence=json.loads(r["evidence"]),
                ephemeris_id=r["ephemeris_id"],
                created_at=r["created_at"],
                resolved=bool(r["resolved"]),
            )
            for r in self.db.execute(q + " ORDER BY id")
        ]

    def resolve(self, item_id: int) -> None:
        with self.db:
            self.db.execute("UPDATE review_queue SET resolved=1 WHERE id=?", (item_id,))

    def open_pipeline_errors(self) -> dict[tuple[str, int], int]:
        """Return the number of open pipeline errors for each (planet, sector)."""
        rows = self.db.execute(
            "SELECT planet, json_extract(evidence, '$.sector') AS sector, COUNT(*) AS n FROM review_queue "
            "WHERE resolved=0 AND code=? AND sector IS NOT NULL GROUP BY planet, sector",
            (str(FlagCode.PIPELINE_ERROR),),
        )
        return {(r["planet"], int(r["sector"])): int(r["n"]) for r in rows}

    def resolve_pipeline_errors(self, planet: str, sector: int) -> int:
        """Resolve the open pipeline errors of ``planet`` in ``sector``. Return their number."""
        with self.db:
            cur = self.db.execute(
                "UPDATE review_queue SET resolved=1 WHERE resolved=0 AND planet=? AND code=? "
                "AND json_extract(evidence, '$.sector')=?",
                (planet, str(FlagCode.PIPELINE_ERROR), sector),
            )
        return cur.rowcount
