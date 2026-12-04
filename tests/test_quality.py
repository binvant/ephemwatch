import dataclasses

import numpy as np
import pytest

from ephemwatch.config import GateConfig
from ephemwatch.quality import GATES, evaluate
from ephemwatch.transit_fit import TransitFit

GOOD = TransitFit(
    ok=True, tc=2459000.0, tc_err=30 / 86400, chi2_red=1.0, beta=1.1, baseline_order=1, depth_scale=1.0,
    depth_scale_err=0.03, snr=40.0, n_points=300, n_in=90, n_pre=100, n_post=100, n_ingress=10,
    n_egress=10, coverage=0.95, max_gap_fraction=0.02, duration=0.125,
)  # fmt: skip


def test_good_transit_passes():
    assert evaluate(GOOD) == []


@pytest.mark.parametrize(
    ("change", "reason"),
    [
        ({"n_pre": 3}, "few_baseline_points_before"),
        ({"n_post": 3}, "few_baseline_points_after"),
        ({"coverage": 0.4}, "low_in_transit_coverage"),
        ({"n_ingress": 0}, "missing_ingress"),
        ({"n_egress": 1}, "missing_egress"),
        ({"max_gap_fraction": 0.5}, "gap_inside_transit"),
        ({"snr": 6.0}, "low_snr"),
        ({"snr": np.nan}, "low_snr"),
        ({"beta": 4.0}, "strong_red_noise"),
        ({"depth_scale": 0.4}, "depth_inconsistent"),
        ({"depth_scale": np.nan}, "depth_undefined"),
        ({"tc_err": 0.05}, "timing_error_too_large"),
    ],
)
def test_each_gate(change, reason):
    assert evaluate(dataclasses.replace(GOOD, **change)) == [reason]


def test_failed_fit_reports_its_error():
    assert evaluate(TransitFit(ok=False, error="no_data")) == ["no_data"]


def test_thresholds_come_from_config():
    strict = GateConfig(min_snr=50.0)
    assert evaluate(GOOD, strict) == ["low_snr"]


def test_gate_names_unique():
    names = [n for n, _ in GATES]
    assert len(names) == len(set(names))
