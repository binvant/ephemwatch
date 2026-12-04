"""Make the README figures again, in docs/images/.

    python -I docs/make_figures.py --tt /path/to/transit-timing/tt

* staleness.png: the prediction error grows with time until a new TESS sector
  makes it small again (simulated planet).
* wasp12_oc.png: the real orbital decay of WASP-12 b that the pipeline found.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from ephemwatch.ephemeris import Prior
from ephemwatch.models import Planet, Shape
from ephemwatch.pipeline import Pipeline
from ephemwatch.sources.base import NullSource
from ephemwatch.sources.catalog import load_ivshina_winn_targets
from ephemwatch.sources.published import normalise_timings
from ephemwatch.sources.synthetic import SyntheticSource, Truth
from ephemwatch.store import Store
from ephemwatch.units import MINUTES_PER_DAY

OUT = Path(__file__).parent / "images"
INK, ACCENT, WARN, GREY, GOOD = "#1f2328", "#2f6f9f", "#c4532d", "#8a8f98", "#2e8b57"
J2000 = 2451545.0


def year(bjd):
    return 2000.0 + (np.asarray(bjd) - J2000) / 365.25


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(colors=INK, labelsize=10)
    ax.grid(axis="y", color="#eceef1", lw=0.8)
    ax.set_axisbelow(True)


def staleness() -> None:
    """A planet that TESS found. Its catalog ephemeris comes from one sector, so the
    period error is approximately 25 s. After approximately one year, the
    predictions are not accurate enough.
    """
    rng = np.random.default_rng(11)
    truth = Truth(
        name="DEMO",
        period=3.71,
        t0=2458545.20,
        shape=Shape(0.11, 9.5, 87.8, 0.35, 0.25),
        ra=150.0,
        dec=-40.0,
        sectors=[36, 63, 90],
        white_ppm=900,
        red_ppm=120,
    )
    p_err, t0_err = 3e-4, 1.5 / MINUTES_PER_DAY
    planet = Planet(
        name="DEMO",
        period=truth.period + rng.normal(0, p_err),
        t0=truth.t0 + rng.normal(0, t0_err),
        period_err=p_err,
        t0_err=t0_err,
        duration=0.12,
        depth=0.0121,
        ra=150.0,
        dec=-40.0,
    )
    with Store() as store:
        store.upsert_planet(planet)
        Pipeline(store, SyntheticSource([truth], seed=3)).poll()
        versions = [v for v in store.ephemeris_history("DEMO") if v.status == "published"]

    t = np.linspace(2458560, 2462800, 1500)
    n = (t - planet.t0) / planet.period
    cat = Prior.from_errors(planet.t0, planet.t0_err, planet.period, planet.period_err)
    sig_cat = cat.predict(n)[1] * MINUTES_PER_DAY
    # at each time, the latest version that the pipeline published (one for each sector)
    sig_pipe = np.full(t.size, np.nan)
    pub_times = [2458325.30 + s * 27.40 for s in truth.sectors]
    for v, t_pub in zip(versions, pub_times, strict=True):
        m = t >= t_pub
        sig_pipe[m] = v.as_prior().predict(n[m])[1] * MINUTES_PER_DAY

    fig, ax = plt.subplots(figsize=(9, 3.6))
    ax.plot(year(t), sig_cat, color=GREY, lw=2.2, label="catalog ephemeris from the discovery sector")
    ax.plot(year(t), sig_pipe, color=ACCENT, lw=2.2, label="ephemwatch, refreshed at each new TESS sector")
    ax.axhline(30, color=WARN, lw=1.2, ls="--")
    ax.text(year(t[-1]), 36, "30 min: prediction 'expired'", color=WARN, fontsize=9, ha="right")
    for tp in pub_times:
        ax.axvline(year(tp), color=ACCENT, lw=0.8, alpha=0.25)
    ax.set_yscale("log")
    ax.set_ylim(0.1, 2000)
    ax.set_xlim(year(t[0]), year(t[-1]))
    ax.set_ylabel("1σ transit-time uncertainty (min)", fontsize=10, color=INK)
    ax.set_title(
        "Simulated TESS planet: the prediction error grows each orbit until a new sector resets it",
        fontsize=11,
        color=INK,
        loc="left",
    )
    ax.legend(frameon=False, fontsize=9, loc="upper left")
    style(ax)
    fig.savefig(OUT / "staleness.png", dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def wasp12(tt: Path) -> None:
    db = tt / "3_database"
    planet = {p.name: p for p in load_ivshina_winn_targets(db / "1_target_list.csv")}["WASP-012"]
    t4 = pd.read_csv(db / "table4.csv")
    d = t4[t4.System == "WASP-012"]
    rows = [
        (float(r.T_mid), float(r["Uncertainty (days)"]), str(r["Time System"]), str(r.Reference))
        for _, r in d.iterrows()
    ]
    with Store() as store:
        store.upsert_planet(planet)
        lit = [r for r in rows if r[3] != "This work"]
        tess = [r for r in rows if r[3] == "This work"]
        store.add_timings(normalise_timings(planet, lit) + normalise_timings(planet, tess, source="TESS"))
        res = Pipeline(store, NullSource()).update_ephemeris("WASP-012", "figure")
    fit, quad = res.fit, res.quadratic
    if fit is None or quad is None:
        raise RuntimeError("the fit for WASP-12 failed")
    u = fit.used & np.isfinite(fit.epochs)
    # the store sorts the timings by time, so find the source of each point from its time
    tess_times = {round(r[0], 5) for r in tess}
    is_tess = np.array([round(x, 5) in tess_times for x in fit.times[u]])
    oc = fit.residuals[u] * MINUTES_PER_DAY
    err = np.sqrt(fit.errs[u] ** 2 + fit.jitter**2) * MINUTES_PER_DAY
    yr = year(fit.times[u])
    ee = np.linspace(fit.epochs[u].min() - 50, fit.epochs[u].max() + 600, 400)
    curve = (quad.predict(ee)[0] - fit.predict(ee)[0]) * MINUTES_PER_DAY
    rate, rate_err = quad.dpdt_ms_per_yr()

    fig, ax = plt.subplots(figsize=(9, 3.8))
    ax.errorbar(
        yr[~is_tess],
        oc[~is_tess],
        yerr=err[~is_tess],
        fmt="o",
        ms=3,
        color=GREY,
        ecolor="#c9ccd1",
        lw=0.8,
        label="published timings (ground and space)",
    )
    ax.errorbar(
        yr[is_tess],
        oc[is_tess],
        yerr=err[is_tess],
        fmt="o",
        ms=3.5,
        color=ACCENT,
        ecolor="#9cc0da",
        lw=0.8,
        label="TESS",
    )
    label = f"orbital decay: dP/dt = {rate:.0f} ± {rate_err:.0f} ms/yr"
    ax.plot(year(fit.predict(ee)[0]), curve, color=WARN, lw=2, label=label)
    ax.axhline(0, color=INK, lw=0.8)
    ax.set_ylim(-8, 6)
    ax.set_ylabel("observed − predicted (min)", fontsize=10, color=INK)
    ax.set_title(
        "WASP-12 b, real data: the transits occur earlier each year, because the orbit decays",
        fontsize=11,
        color=INK,
        loc="left",
    )
    ax.legend(frameon=False, fontsize=9, loc="upper left")
    style(ax)
    fig.savefig(OUT / "wasp12_oc.png", dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tt", type=Path, required=True, help="local clone of github.com/transit-timing/tt")
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    staleness()
    wasp12(a.tt)
    print("wrote", sorted(p.name for p in OUT.glob("*.png")))


if __name__ == "__main__":
    main()
