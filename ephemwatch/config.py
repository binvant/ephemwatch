"""All thresholds that you can change, in one place.

Each number here is a policy decision. The suite in ``validation/`` measures the
effect of these values on accuracy, error-bar calibration and false-alarm rates.
Use these results as evidence when you change a value.
"""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(frozen=True)
class FitConfig:
    # The fit window is tc_pred +/- half_width_durations * T14, plus the prior uncertainty.
    half_width_durations: float = 1.5
    # Baseline polynomial orders to try for each transit. BIC selects one of them.
    baseline_orders: tuple[int, ...] = (0, 1, 2)
    # Iterative outlier removal on the residuals, with a robust sigma.
    clip_sigma: float = 5.0
    clip_iterations: int = 2
    # Bin sizes (minutes) for the time-averaging red-noise "beta" factor.
    beta_bin_minutes: tuple[float, ...] = (10.0, 15.0, 20.0, 30.0)
    # Fixed quadratic limb darkening. For a symmetric transit, it has almost no effect on the timing.
    limb_darkening: tuple[float, float] = (0.40, 0.20)
    # Minimum stacked SNR in a sector to refit the transit shape from the data.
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
    # The pipeline assigns an epoch to a point only if the predicted timing
    # uncertainty at that epoch is less than this fraction of the period.
    max_epoch_uncertainty_fraction: float = 1.0 / 6.0
    # The quadratic model (period change) must be better than the linear model by this Delta-BIC ...
    period_change_min_dbic: float = 10.0
    # ... and its period derivative must have this significance (sigma).
    period_change_min_sigma: float = 5.0
    # Periodic TTVs: the limit for the Lomb-Scargle false-alarm probability.
    ttv_max_fap: float = 1e-4
    ttv_min_points: int = 20
    # A periodic TTV must show this number of cycles in the data span. A longer period
    # looks the same as a trend, for example the curve of orbital decay.
    ttv_min_cycles: float = 2.0
    # Offset of one data source relative to all other sources.
    source_offset_min_sigma: float = 5.0
    source_offset_min_seconds: float = 20.0
    # New ephemeris compared with the last published one, at the latest data epoch.
    jump_min_sigma: float = 5.0
    # The excess-scatter flag has the "review" severity if the fitted jitter is more
    # than this multiple of the median timing error.
    jitter_review_ratio: float = 3.0
    # Error model for published (literature) timings: err -> sqrt((scale*err)^2 + floor^2).
    # Test D in validation/run_real.py calibrated it on real data. A fit of only the
    # pre-TESS published times predicted the TESS transits, and the quoted errors were
    # approximately 2x too small. The values come from one half of the planets. On the
    # other half, the fraction with |z|>3 decreased from 20% to 2%. If the timings have
    # correct errors (for example, in simulations), set the values to 1.0 and 0.0.
    literature_error_scale: float = 2.5
    literature_error_floor_s: float = 90.0


@dataclass(frozen=True)
class Config:
    fit: FitConfig = field(default_factory=FitConfig)
    gates: GateConfig = field(default_factory=GateConfig)
    ephemeris: EphemerisConfig = field(default_factory=EphemerisConfig)
    # Light curves that the pipeline downloads at the same time. The fits stay sequential.
    download_workers: int = 8
    # If more than this fraction of the planets in a sector fail, the sector stays open,
    # and the next poll processes it again. Many failures usually mean an archive fault.
    max_sector_error_fraction: float = 0.2
    # A later poll processes a failed planet and sector again, up to this number of
    # attempts. After that, the error stays in the review queue for a person.
    max_planet_attempts: int = 3
    # A poll that cannot reach the archive does not fail the command until this number
    # of polls in sequence cannot reach it. One outage of the archive is not a fault.
    max_archive_outages: int = 4
