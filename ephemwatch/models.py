"""Data containers and enumerations for all parts of the pipeline."""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Any

import numpy as np


class _StrEnum(str, Enum):
    """String enum that prints and serializes as its value. It works on Python 3.10."""

    def __str__(self) -> str:
        return str(self.value)


class Severity(_StrEnum):
    """The effect of a flag on publication.

    INFO: the changelog records the flag. There is no other effect.
    REVIEW: the pipeline publishes the ephemeris and adds the planet to the review queue.
    BLOCK: the pipeline publishes nothing. The previous version stays live.
    """

    INFO = "info"
    REVIEW = "review"
    BLOCK = "block"


class FlagCode(_StrEnum):
    CYCLE_COUNT_AMBIGUOUS = "cycle_count_ambiguous"
    OUTLIERS_CLIPPED = "outliers_clipped"
    EXCESS_SCATTER = "excess_scatter"
    PERIOD_CHANGE = "period_change"
    PERIODIC_TTV = "periodic_ttv"
    SOURCE_OFFSET = "source_offset"
    CATALOG_INCONSISTENT = "catalog_inconsistent"
    PREVIOUS_JUMP = "previous_jump"
    INSUFFICIENT_DATA = "insufficient_data"
    PIPELINE_ERROR = "pipeline_error"


class Status(_StrEnum):
    PUBLISHED = "published"
    HELD = "held"
    INSUFFICIENT_DATA = "insufficient_data"


@dataclass
class Shape:
    """Transit shape for a circular orbit (batman conventions)."""

    rp: float  # planet-to-star radius ratio
    a: float  # semi-major axis in stellar radii
    inc: float  # inclination, degrees
    u1: float = 0.40  # quadratic limb darkening
    u2: float = 0.20

    @property
    def b(self) -> float:
        """Impact parameter."""
        return float(self.a * np.cos(np.radians(self.inc)))


@dataclass
class Planet:
    """Catalog entry. ``t0`` is in BJD_TDB, and epoch 0 is the transit at ``t0``."""

    name: str
    period: float  # days
    t0: float  # BJD_TDB of a reference mid-transit
    period_err: float
    t0_err: float
    duration: float  # T14, days
    depth: float  # fraction, for example 0.01
    tic: int | None = None
    ra: float | None = None  # degrees
    dec: float | None = None  # degrees
    shape: Shape | None = None
    t0_label: str = "BJD_TDB"  # time-system label of the catalog T0 as published
    meta: dict[str, Any] = field(default_factory=dict)


@dataclass
class LightCurve:
    time: np.ndarray  # BJD_TDB (full JD, not BTJD)
    flux: np.ndarray
    flux_err: np.ndarray
    sector: int
    exptime_s: float = 120.0
    source: str = "TESS-SPOC"
    quality: np.ndarray | None = None

    def clean(self) -> LightCurve:
        """Remove flagged and non-finite cadences, and normalize the flux to a median of 1."""
        good = np.isfinite(self.time) & np.isfinite(self.flux) & np.isfinite(self.flux_err)
        good &= self.flux_err > 0
        if self.quality is not None:
            good &= self.quality == 0
        med = np.nanmedian(self.flux[good])
        return LightCurve(
            time=self.time[good],
            flux=self.flux[good] / med,
            flux_err=self.flux_err[good] / med,
            sector=self.sector,
            exptime_s=self.exptime_s,
            source=self.source,
            quality=None,
        )


@dataclass
class TransitMeasurement:
    """One mid-transit time, with full provenance."""

    planet: str
    tc: float  # BJD_TDB
    tc_err: float  # days
    source: str  # for example "TESS-SPOC" or "literature"
    reference: str = ""  # bibcode / sector tag
    sector: int | None = None
    label: str = "BJD_TDB"  # original time-system label
    accepted: bool = True
    reasons: list[str] = field(default_factory=list)
    metrics: dict[str, float] = field(default_factory=dict)


@dataclass
class Flag:
    code: FlagCode
    severity: Severity
    message: str
    evidence: dict[str, Any] = field(default_factory=dict)

    @property
    def needs_human(self) -> bool:
        return self.severity in (Severity.REVIEW, Severity.BLOCK)
