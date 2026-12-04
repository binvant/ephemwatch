"""The periodic-TTV check must find periodic signals and must not flag a trend."""

import numpy as np

from ephemwatch.anomaly import check_period_change, check_periodic_ttv
from ephemwatch.config import EphemerisConfig
from ephemwatch.ephemeris import fit_model

T0, P = 2456000.0, 1.09
CFG = EphemerisConfig()


def _fit(signal, degree=1, seed=1):
    rng = np.random.default_rng(seed)
    n = np.r_[0:40, 1500:1540, 3000:3040, 4800:4840].astype(float)
    err = np.full(n.size, 30.0 / 86400)
    t = T0 + n * P + signal(n) + rng.normal(0, err)
    return fit_model(n, t, err, degree)


def test_periodic_ttv_is_found():
    fit = _fit(lambda n: 300 / 86400 * np.sin(2 * np.pi * n / 37.0))
    flags = check_periodic_ttv(fit, CFG)
    assert [f.code for f in flags] == ["periodic_ttv"]
    assert abs(flags[0].evidence["ttv_period_epochs"] - 37.0) < 0.5


def test_orbital_decay_is_not_a_periodic_ttv():
    decay = lambda n: 0.5 * (-1e-9) * n**2  # noqa: E731 - approximately -30 ms/yr for P = 1.09 d
    lin = _fit(decay)
    pc_flags, quad = check_period_change(lin, CFG, None)
    assert [f.code for f in pc_flags] == ["period_change"]
    assert quad is not None
    assert check_periodic_ttv(quad, CFG) == []
    # With the linear fit, only periods shorter than half of the span are searched.
    assert all(f.evidence["ttv_period_epochs"] <= 0.5 * 4840 for f in check_periodic_ttv(lin, CFG))
