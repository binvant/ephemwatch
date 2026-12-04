"""All tunable thresholds in one place.

Every number here is a policy decision. The validation suite in
``validation/`` measures how these choices behave (accuracy, error-bar
calibration, false-alarm rates) so they can be tuned with evidence.
"""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(frozen=True)
class FitConfig:
    # Fit window is tc_pred +/- half_width_durations * T14 (plus prior uncertainty).
    half_width_durations: float = 1.5
    # Baseline polynomial orders tried for each transit (chosen by BIC).
    baseline_orders: tuple[int, ...] = (0, 1, 2)
    # Iterative outlier clipping on residuals (robust sigma).
    clip_sigma: float = 5.0
    clip_iterations: int = 2
    # Bin sizes (minutes) for the time-averaging red-noise "beta" factor.
    beta_bin_minutes: tuple[float, ...] = (10.0, 15.0, 20.0, 30.0)
    # Fixed quadratic limb darkening (timing is insensitive to LD for a symmetric transit).
    limb_darkening: tuple[float, float] = (0.40, 0.20)
    # Minimum stacked SNR in a sector before the transit shape is refit from data.
    min_snr_for_shape_fit: float = 30.0


@dataclass(frozen=True)
class GateConfig:
    min_baseline_points_each_side: int = 10
    min_in_transit_coverage: float = 0.70
    min_ingress_egress_points: int = 3
    max_internal_gap_fraction: float = 0.25
    min_snr: float = 10.0
    max_beta: float = 3.0
    depth_tolerance_sigma: float = 5.0
    depth_tolerance_fraction: float = 0.35
    max_timing_error_fraction_of_duration: float = 0.25


@dataclass(frozen=True)
class EphemerisConfig:
    clip_sigma: float = 5.0
    max_clipped_fraction: float = 0.10
    # A point's epoch is only assigned if the predicted timing uncertainty at
    # that epoch is below this fraction of the period.
    max_epoch_uncertainty_fraction: float = 1.0 / 6.0
    # Quadratic (changing-period) model must beat linear by this Delta-BIC ...
    period_change_min_dbic: float = 10.0
    # ... and have a period-derivative significant at this many sigma.
    period_change_min_sigma: float = 5.0
    # Periodic-TTV search: Lomb-Scargle false-alarm probability threshold.
    ttv_max_fap: float = 1e-4
    ttv_min_points: int = 20
    # Offset of one data source relative to the rest.
    source_offset_min_sigma: float = 5.0
    source_offset_min_seconds: float = 20.0
    # New ephemeris vs previously published, compared at the latest data epoch.
    jump_min_sigma: float = 5.0
    # Excess scatter is "review" when the fitted jitter exceeds this multiple of
    # the median timing error.
    jitter_review_ratio: float = 3.0
    # Error model for *published* (literature) timings: err -> sqrt((scale*err)^2 + floor^2).
    # Calibrated on real data (validation/run_real.py, test D): fitting only
    # pre-TESS literature times and predicting the TESS transits, quoted errors
    # were ~2x too optimistic. Chosen on half of the planets, verified on the
    # other half (|z|>3 fell from 20% to 2%). Set to 1.0 / 0.0 when timings
    # come with trustworthy errors (e.g. simulations).
    literature_error_scale: float = 2.5
    literature_error_floor_s: float = 90.0


@dataclass(frozen=True)
class Config:
    fit: FitConfig = field(default_factory=FitConfig)
    gates: GateConfig = field(default_factory=GateConfig)
    ephemeris: EphemerisConfig = field(default_factory=EphemerisConfig)
