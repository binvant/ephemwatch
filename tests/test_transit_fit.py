import numpy as np

from ephemwatch.models import Shape
from ephemwatch.quality import evaluate
from ephemwatch.shape import WindowModel, t14
from ephemwatch.transit_fit import fit_transit

SH = Shape(rp=0.1, a=9.0, inc=88.0)
P = 3.0
TC = 2459000.0


def _lc(noise_ppm=500, seed=0, keep=None, depth_scale=1.0):
    rng = np.random.default_rng(seed)
    t = np.arange(TC - 0.4, TC + 0.4, 2 / 1440)
    m = WindowModel(t, SH, P).flux(TC)
    m = 1 - depth_scale * (1 - m)
    f = m * (1 + 2e-4 * (t - TC)) + rng.normal(0, noise_ppm * 1e-6, t.size)
    e = np.full(t.size, noise_ppm * 1e-6)
    if keep is not None:
        k = keep(t)
        t, f, e = t[k], f[k], e[k]
    return t, f, e


def test_noiseless_is_exact():
    t, f, e = _lc(noise_ppm=1)
    fit = fit_transit(t, f, e, tc_pred=TC + 0.004, sigma_pred=0.01, shape=SH, period=P)
    assert abs(fit.tc - TC) * 86400 < 1.0
    assert evaluate(fit) == []


def test_errors_calibrated_white_noise():
    pulls = []
    for s in range(150):
        t, f, e = _lc(noise_ppm=1500, seed=s)
        fit = fit_transit(t, f, e, tc_pred=TC + 0.003, sigma_pred=0.01, shape=SH, period=P)
        pulls.append((fit.tc - TC) / fit.tc_err)
    assert 0.8 < np.std(pulls) < 1.2
    assert abs(np.mean(pulls)) < 0.25


def test_partial_transit_rejected():
    half = t14(SH, P) / 2
    t, f, e = _lc(keep=lambda t: t < TC + 0.3 * half)  # no egress data
    reasons = evaluate(fit_transit(t, f, e, tc_pred=TC, sigma_pred=0.01, shape=SH, period=P))
    assert "missing_egress" in reasons


def test_no_transit_rejected():
    t, f, e = _lc(depth_scale=0.0, noise_ppm=800)
    reasons = evaluate(fit_transit(t, f, e, tc_pred=TC, sigma_pred=0.01, shape=SH, period=P))
    assert {"depth_inconsistent", "low_snr"} & set(reasons)


def test_wrong_depth_rejected():
    t, f, e = _lc(depth_scale=0.4, noise_ppm=300)  # for example, the wrong star or a strong blend
    reasons = evaluate(fit_transit(t, f, e, tc_pred=TC, sigma_pred=0.01, shape=SH, period=P))
    assert "depth_inconsistent" in reasons


def test_no_data_window():
    t, f, e = _lc()
    fit = fit_transit(t, f, e, tc_pred=TC + 5.0, sigma_pred=0.01, shape=SH, period=P)
    assert not fit.ok
    assert fit.error == "no_data"


def test_quoted_errors_rescaled_to_real_scatter():
    # The quoted flux errors are 2x too large, as in a real TESS file. The timing
    # error must follow the real scatter, not the quoted errors.
    honest, inflated = [], []
    for s in range(40):
        t, f, e = _lc(noise_ppm=1000, seed=s)
        honest.append(fit_transit(t, f, e, tc_pred=TC, sigma_pred=0.01, shape=SH, period=P).tc_err)
        inflated.append(fit_transit(t, f, 2 * e, tc_pred=TC, sigma_pred=0.01, shape=SH, period=P).tc_err)
    assert abs(np.median(inflated) / np.median(honest) - 1) < 0.1
