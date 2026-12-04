"""Quality gates for each transit.

The store keeps each transit that fails a gate, for the audit trail. An
ephemeris fit never uses such a transit.

Each gate is a named predicate. It returns True if the transit FAILS the gate.
To add a gate, add one line to :data:`GATES`.
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np

from .config import GateConfig
from .transit_fit import TransitFit

Gate = Callable[[TransitFit, GateConfig], bool]


def _depth_fails(fit: TransitFit, cfg: GateConfig) -> bool:
    tol = max(cfg.depth_tolerance_sigma * fit.depth_scale_err, cfg.depth_tolerance_fraction)
    return bool(abs(fit.depth_scale - 1.0) > tol)


#: (reason, fails?) pairs, in the order of the reported reasons.
GATES: tuple[tuple[str, Gate], ...] = (
    ("few_baseline_points_before", lambda f, c: f.n_pre < c.min_baseline_points_each_side),
    ("few_baseline_points_after", lambda f, c: f.n_post < c.min_baseline_points_each_side),
    ("low_in_transit_coverage", lambda f, c: f.coverage < c.min_in_transit_coverage),
    ("missing_ingress", lambda f, c: f.n_ingress < c.min_ingress_egress_points),
    ("missing_egress", lambda f, c: f.n_egress < c.min_ingress_egress_points),
    ("gap_inside_transit", lambda f, c: f.max_gap_fraction > c.max_internal_gap_fraction),
    ("low_snr", lambda f, c: not np.isfinite(f.snr) or f.snr < c.min_snr),
    ("strong_red_noise", lambda f, c: f.beta > c.max_beta),
    ("depth_undefined", lambda f, c: not np.isfinite(f.depth_scale)),
    ("depth_inconsistent", lambda f, c: bool(np.isfinite(f.depth_scale)) and _depth_fails(f, c)),
    ("timing_error_too_large", lambda f, c: f.tc_err > c.max_timing_error_fraction_of_duration * f.duration),
)


def evaluate(fit: TransitFit, cfg: GateConfig | None = None) -> list[str]:
    """Return the names of the failed gates. An empty list means that the transit is accepted."""
    cfg = cfg or GateConfig()
    if not fit.ok:
        return [fit.error or "fit_failed"]
    return [reason for reason, fails in GATES if fails(fit, cfg)]
