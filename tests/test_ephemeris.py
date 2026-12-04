import numpy as np
import pytest

from ephemwatch.anomaly import check_period_change, check_source_offsets
from ephemwatch.config import EphemerisConfig
from ephemwatch.ephemeris import Prior, assign_epochs, fit_model, robust_linear_fit

T0, P = 2456000.0, 3.0


def _data(n, err_s=30.0, seed=0):
    rng = np.random.default_rng(seed)
    n = np.asarray(n, float)
    err = np.full(n.size, err_s / 86400)
    t = T0 + n * P + rng.normal(0, err)
    return n, t, err


def test_linear_recovers_truth_and_errors_are_calibrated():
    pulls_p, pulls_t = [], []
    for seed in range(300):
        n, t, e = _data(np.r_[0:20, 500:520], seed=seed)
        f = fit_model(n, t, e, 1)
        tp, sp = f.predict(1000)
        pulls_t.append((tp - (T0 + 1000 * P)) / sp)
        pulls_p.append((f.period - P) / f.period_err)
    assert abs(np.std(pulls_p) - 1) < 0.15
    assert abs(np.std(pulls_t) - 1) < 0.15


def test_jitter_only_when_needed():
    n, t, e = _data(np.arange(40), seed=1)
    assert fit_model(n, t, e, 1).jitter == 0.0
    rng = np.random.default_rng(2)
    t2 = t + rng.normal(0, 120 / 86400, t.size)  # extra 2-minute scatter
    j = fit_model(n, t2, e, 1).jitter * 86400
    assert 60 < j < 200


def test_assign_epochs_progressive_anchor():
    # An old prior (period error 30 s) cannot assign epoch 3000 directly (sigma = 25 h).
    # After the first cluster decreases the period error, it can.
    n_true = np.r_[0:15, 200:215, 3000:3015]
    _, t, e = _data(n_true, seed=3)
    cov = np.diag([(60 / 86400) ** 2, (30 / 86400) ** 2])
    ep = assign_epochs(t, e, Prior(T0, P, cov))
    assert np.all(np.isfinite(ep))
    assert np.array_equal(ep, n_true)


def test_assign_epochs_refuses_ambiguous():
    _, t, e = _data(np.r_[5000:5010], seed=4)
    cov = np.diag([(60 / 86400) ** 2, (60 / 86400) ** 2])  # 3.5 days at epoch 5000
    ep = assign_epochs(t, e, Prior(T0, P, cov))
    assert np.all(~np.isfinite(ep))


def test_robust_fit_clips_a_bad_point():
    n, t, e = _data(np.arange(30), seed=5)
    t[7] += 15 / 1440  # 15-minute outlier
    f = robust_linear_fit(n, t, e)
    assert not f.used[7]
    assert f.used.sum() == 29


def test_period_change_detected_and_not_on_clean():
    cfg = EphemerisConfig()
    n = np.r_[0:10, 800:810, 1600:1610, 2400:2410, 3200:3210].astype(float)
    rng = np.random.default_rng(6)
    e = np.full(n.size, 30 / 86400)
    clean = T0 + n * P + rng.normal(0, e)
    decay = clean - 0.5 * 2e-9 * n * n  # approximately 7 min of curvature at the end
    f_clean = robust_linear_fit(n, clean, e)
    f_decay = robust_linear_fit(n, decay, e)
    assert check_period_change(f_clean, cfg, None)[0] == []
    flags, quad = check_period_change(f_decay, cfg, None)
    assert [fl.code for fl in flags] == ["period_change"]
    assert abs(quad.dpdn + 2e-9) < 4 * np.sqrt(quad.cov[2, 2])


def test_source_offset_utc_mixup():
    cfg = EphemerisConfig()
    n = np.r_[0:12, 100:112, 1000:1012, 1100:1112].astype(float)
    rng = np.random.default_rng(7)
    e = np.full(n.size, 15 / 86400)
    t = T0 + n * P + rng.normal(0, e)
    src = np.array(["a"] * 12 + ["b"] * 12 + ["tess"] * 24)
    t_bad = t.copy()
    t_bad[src == "b"] -= 69.184 / 86400  # UTC values with a TDB label
    f = robust_linear_fit(n, t_bad, e)
    flags = check_source_offsets(f, src, cfg)
    assert any(fl.code == "source_offset" and "UTC" in fl.message for fl in flags)
    assert check_source_offsets(robust_linear_fit(n, t, e), src, cfg) == []


def test_prior_combines_with_data():
    prior = Prior.from_errors(T0, 30 / 86400, P, 1 / 86400)
    n, t, e = _data(np.arange(2000, 2010), seed=8)
    f = fit_model(n, t, e, 1, prior=prior)
    no_prior = fit_model(n, t, e, 1)
    assert f.period_err < no_prior.period_err


def test_as_prior_roundtrip():
    n, t, e = _data(np.r_[100:120, 900:920], seed=9)
    f = fit_model(n, t, e, 1)
    pr = f.as_prior()
    for epoch in (0, 500, 2000):
        np.testing.assert_allclose(pr.predict(epoch), f.predict(epoch), rtol=0, atol=1e-9)


def test_quadratic_dpdt_units():
    n = np.r_[0:10, 1000:1010, 2000:2010].astype(float)
    dpdn = -1e-9  # days per epoch
    t = T0 + n * P + 0.5 * dpdn * n * n
    q = fit_model(n, t, np.full(n.size, 1 / 86400), 2, fit_jitter=False)
    rate, _ = q.dpdt_ms_per_yr()
    expected = dpdn / P * 365.25 * 86400e3
    assert abs(rate - expected) < 1e-3  # ms/yr. This is much smaller than any real measurement error.


def test_fit_model_needs_enough_points():
    with pytest.raises(ValueError, match="not enough"):
        fit_model([0.0, 1.0], [T0, T0 + P], [1e-3, 1e-3], 1)
