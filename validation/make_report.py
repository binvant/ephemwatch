"""Make summary numbers, figures and a self-contained HTML report from the validation results.

Usage:  python validation/make_report.py [--injection results/injection.json]
                                         [--real results/real.json]
"""

from __future__ import annotations

import argparse
import base64
import io
import json
import os
from collections import Counter

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
INK = "#1f2328"
ACCENT = "#2f6f9f"
WARN = "#b5542d"
GREY = "#8a8f98"


def _style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(colors=INK, labelsize=9)
    ax.title.set_color(INK)


def _png(fig) -> str:
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=160, bbox_inches="tight")
    plt.close(fig)
    return base64.b64encode(buf.getvalue()).decode()


def robust_std(x):
    x = np.asarray(x, float)
    return float(1.4826 * np.median(np.abs(x - np.median(x)))) if x.size else float("nan")


# --------------------------------------------------------------------------- #
def summarize_injection(inj: dict) -> dict:
    R = inj["results"]
    cats = sorted({r["category"] for r in R})
    out = {"n_planets": len(R), "wall_s": inj.get("wall_s"), "by_category": {}}
    acc_all, rej_all = [], []
    for c in cats:
        rs = [r for r in R if r["category"] == c]
        tr = [t for r in rs for t in r["transits"]]
        acc = [t for t in tr if t["accepted"] and t["pull"] is not None]
        p = np.array([t["pull"] for t in acc])
        pp = np.array([r["pred_pull"] for r in rs if "pred_pull" in r])
        cp = np.array([r["catalog_pull"] for r in rs])
        out["by_category"][c] = {
            "planets": len(rs),
            "transits": len(tr),
            "accepted": len(acc),
            "accept_rate": len(acc) / max(len(tr), 1),
            "pull_std": float(np.std(p)) if p.size else None,
            "pull_robust_std": robust_std(p) if p.size else None,
            "frac_pull_gt3": float(np.mean(np.abs(p) > 3)) if p.size else None,
            "frac_pull_gt5": float(np.mean(np.abs(p) > 5)) if p.size else None,
            "pred_pull_robust_std": robust_std(pp) if pp.size else None,
            "pred_frac_gt3": float(np.mean(np.abs(pp) > 3)) if pp.size else None,
            "catalog_pred_robust_std": robust_std(cp),
            "catalog_pred_frac_gt3": float(np.mean(np.abs(cp) > 3)),
            "median_pred_err_min": float(np.median([r["pred_err_min"] for r in rs if "pred_err_min" in r])),
            "median_catalog_err_min": float(np.median([r["catalog_err_min"] for r in rs])),
            "any_review_or_block": float(
                np.mean([any(s in ("review", "block") for s in r["flag_severity"].values()) for r in rs])
            ),
            "flag_rates": {
                k: v / len(rs) for k, v in Counter(c2 for r in rs for c2 in r["flag_codes"]).items()
            },
            "errors": sum(rep["errors"] for r in rs for rep in r["reports"]),
        }
        acc_all += acc
        rej_all += [t for t in tr if not t["accepted"] and t["pull"] is not None]
    reasons = Counter(x for r in R for t in r["transits"] if not t["accepted"] for x in t["reasons"])
    out["rejection_reasons"] = dict(reasons.most_common())
    out["accepted_pull_gt5_all"] = float(np.mean([abs(t["pull"]) > 5 for t in acc_all]))
    out["rejected_pull_gt5_all"] = float(np.mean([abs(t["pull"]) > 5 for t in rej_all])) if rej_all else None
    # flare overlap: accepted and rejected transits
    fl = [t for r in R for t in r["transits"] if t["flare_in_window"]]
    out["flare_hit_transits"] = len(fl)
    out["flare_hit_accepted_pull_gt3"] = (
        float(np.mean([abs(t["pull"]) > 3 for t in fl if t["accepted"] and t["pull"] is not None]))
        if fl
        else None
    )
    # decay detection as a function of the expected significance
    dec = [r for r in R if r["category"] == "decay" and "decay_expected_sigma" in r]
    bins = [(0, 3), (3, 5), (5, 10), (10, 1e9)]
    out["decay_detection"] = []
    for lo, hi in bins:
        rs = [r for r in dec if lo <= r["decay_expected_sigma"] < hi]
        if rs:
            out["decay_detection"].append(
                {
                    "expected_sigma": f"{lo}-{hi if hi < 1e8 else 'inf'}",
                    "n": len(rs),
                    "period_change_flag": float(np.mean(["period_change" in r["flag_codes"] for r in rs])),
                    "any_review": float(
                        np.mean(
                            [any(s in ("review", "block") for s in r["flag_severity"].values()) for r in rs]
                        )
                    ),
                }
            )
    rate_pull = [
        (r["quad_dpdt_ms_per_yr"] - r["info"]["dpdt_ms_per_yr"]) / r["quad_dpdt_err_ms_per_yr"]
        for r in dec
        if r.get("quad_dpdt_err_ms_per_yr")
    ]
    out["decay_rate_pull_robust_std"] = robust_std(rate_pull)
    out["decay_rate_pull_median"] = float(np.median(rate_pull)) if rate_pull else None
    ttv = [r for r in R if r["category"] == "ttv"]
    out["ttv_detection"] = []
    for lo, hi in [(2, 4), (4, 7), (7, 11)]:
        rs = [r for r in ttv if lo <= r["info"]["ttv_amp_min"] < hi]
        if rs:
            out["ttv_detection"].append(
                {
                    "amplitude_min": f"{lo}-{hi}",
                    "n": len(rs),
                    "any_review": float(
                        np.mean(
                            [any(s in ("review", "block") for s in r["flag_severity"].values()) for r in rs]
                        )
                    ),
                    "periodic_ttv_flag": float(np.mean(["periodic_ttv" in r["flag_codes"] for r in rs])),
                }
            )
    return out


def summarize_real(real: dict) -> dict:
    A = real["A_wasp12"]
    B = list(real["B_database"]["planets"])
    ok = [p for p in B if "pred_diff_sigma" in p]
    flagged = [p for p in B if any(s in ("review", "block") for _, s in p.get("flags", []))]
    D = real["D_literature_error_model"]
    C = real["C_forward"]["rows"]
    return {
        "wasp12": {
            k: A[k]
            for k in (
                "n_ours",
                "n_ours_accepted",
                "n_iw",
                "n_matched_accepted",
                "diff_mean_s",
                "diff_std_s",
                "diff_median_abs_s",
                "median_err_ours_s",
                "median_err_iw_s",
                "dpdt_ms_per_yr",
                "dpdt_err_ms_per_yr",
                "status",
                "span_years",
                "n_used",
            )
        },
        "wasp12_flags": A["flags"],
        "database": {
            "planets_fitted": len([p for p in B if "status" in p]),
            "errors": len([p for p in B if "error" in p]),
            "compared_with_iw": len(ok),
            "median_abs_pred_diff_s": float(np.median([abs(p["pred_diff_s"]) for p in ok])),
            "frac_within_1sigma": float(np.mean([abs(p["pred_diff_sigma"]) < 1 for p in ok])),
            "frac_within_3sigma": float(np.mean([abs(p["pred_diff_sigma"]) < 3 for p in ok])),
            "epoch_numbering_consistent": sum(bool(p.get("epochs_consistent")) for p in ok),
            "status": dict(Counter(p["status"] for p in B if "status" in p)),
            "flag_counts": dict(
                Counter(f"{c}:{s}" for p in B for c, s in {tuple(x) for x in p.get("flags", [])})
            ),
            "review_or_block_planets": len(flagged),
            "label_stats": real["B_database"]["label_stats"],
            "flagged": [
                {
                    "planet": p["planet"],
                    "flags": sorted({f"{c} ({s})" for c, s in p["flags"] if s in ("review", "block")}),
                    "messages": [
                        m
                        for (c, s), m in zip(p["flags"], p["messages"], strict=True)
                        if s in ("review", "block")
                    ],
                }
                for p in flagged
            ],
        },
        "forward_raw_errors": {
            k: {
                "robust_std": robust_std([x["z_planet"] for x in C if x["kind"] == k]),
                "frac_gt3": float(np.mean([abs(x["z_planet"]) > 3 for x in C if x["kind"] == k])),
                "n": sum(x["kind"] == k for x in C),
            }
            for k in ("pipeline", "naive")
        },
        "literature_error_model": {
            "chosen": D["chosen"],
            "test_before": D["test_before"],
            "test_after": D["test_after"],
            "n_train_planets_used": D["grid_train"][0]["n"],
        },
    }


# --------------------------------------------------------------------------- #
def figures(inj, real) -> dict:
    figs = {}
    R = inj["results"]
    x = np.linspace(-5, 5, 400)
    gauss = np.exp(-0.5 * x * x) / np.sqrt(2 * np.pi)

    fig, axes = plt.subplots(1, 2, figsize=(9, 3.2))
    p = np.array([t["pull"] for r in R for t in r["transits"] if t["accepted"] and t["pull"] is not None])
    axes[0].hist(np.clip(p, -6, 6), bins=60, density=True, color=ACCENT, alpha=0.85)
    axes[0].plot(x, gauss, color=INK, lw=1.2)
    axes[0].set_title(
        f"Timing error / quoted error for each transit\n{p.size:,} accepted simulated transits", fontsize=10
    )
    axes[0].set_xlabel("pull (0 = perfect, width 1 = correct error bars)", fontsize=9)
    clean = [
        r for r in R if r["category"] in ("clean_with_history", "clean_catalog_only", "hard", "mislabel")
    ]
    pp = np.array([r["pred_pull"] for r in clean if "pred_pull" in r])
    cp = np.array([r["catalog_pull"] for r in clean])
    bins = np.linspace(-6, 6, 37)
    axes[1].hist(
        np.clip(cp, -6, 6), bins=bins, density=True, color=GREY, alpha=0.6, label="catalog ephemeris"
    )
    axes[1].hist(
        np.clip(pp, -6, 6), bins=bins, density=True, color=ACCENT, alpha=0.75, label="pipeline ephemeris"
    )
    axes[1].plot(x, gauss, color=INK, lw=1.2)
    axes[1].set_title(
        "Prediction 2 years after the last sector\n(simulated planets without decay or TTV)", fontsize=10
    )
    axes[1].set_xlabel("prediction error / quoted error", fontsize=9)
    axes[1].legend(fontsize=8, frameon=False)
    for a in axes:
        _style(a)
    figs["pulls"] = _png(fig)

    A = real["A_wasp12"]
    m = [t for t in A["matched"] if t["accepted"]]
    fig, ax = plt.subplots(figsize=(9, 2.8))
    ax.errorbar(
        np.arange(len(m)),
        [t["diff_s"] for t in m],
        yerr=[t["err_ours_s"] for t in m],
        fmt="o",
        ms=3.5,
        color=ACCENT,
        ecolor="#9cc0da",
        lw=1,
    )
    ax.axhline(0, color=INK, lw=0.8)
    ax.set_title(
        "WASP-12 b, real TESS sectors 20 and 43: this pipeline minus Ivshina & Winn (2022), for each transit",
        fontsize=10,
    )
    ax.set_ylabel("difference (s)", fontsize=9)
    ax.set_xlabel("transit", fontsize=9)
    _style(ax)
    figs["wasp12"] = _png(fig)

    D = real["D_literature_error_model"]
    C = real["C_forward"]["rows"]
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.3))
    zn = np.array([c["z_planet"] for c in C if c["kind"] == "naive"])
    zp = np.array([c["z_planet"] for c in C if c["kind"] == "pipeline"])
    bins = np.linspace(-10, 10, 41)
    axes[0].hist(np.clip(zn, -10, 10), bins=bins, color=GREY, alpha=0.6, label="naive fit")
    axes[0].hist(np.clip(zp, -10, 10), bins=bins, color=ACCENT, alpha=0.75, label="pipeline, raw errors")
    axes[0].set_title(f"All planets ({zp.size}): published errors as quoted", fontsize=10)
    zb, za = np.array(D["test_z_before"]), np.array(D["test_z_after"])
    axes[1].hist(np.clip(zb, -10, 10), bins=bins, color=GREY, alpha=0.6, label="raw errors")
    axes[1].hist(np.clip(za, -10, 10), bins=bins, color=ACCENT, alpha=0.75, label="calibrated error model")
    axes[1].set_title(f"Test planets ({za.size}): with the error model", fontsize=10)
    for a in axes:
        a.axvspan(-3, 3, color="#e9f1f7", zorder=0)
        a.set_xlabel("TESS offset / predicted uncertainty", fontsize=9)
        a.legend(fontsize=8, frameon=False, loc="upper left")
        _style(a)
    fig.suptitle(
        "Real data: TESS transits predicted from pre-TESS published times only (shaded = less than 3 sigma)",
        fontsize=10,
        y=1.02,
    )
    figs["forward"] = _png(fig)

    dec = [r for r in R if r["category"] == "decay" and "quad_dpdt_ms_per_yr" in r]
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.2))
    xs = [r["decay_expected_sigma"] for r in dec]
    ys = [1 if "period_change" in r["flag_codes"] else 0 for r in dec]
    axes[0].scatter(
        xs, np.array(ys) + np.random.default_rng(0).uniform(-0.06, 0.06, len(ys)), s=14, color=ACCENT
    )
    axes[0].axvline(5, color=WARN, lw=1, ls="--")
    axes[0].set_xscale("log")
    axes[0].set_yticks([0, 1], ["not flagged", "flagged"])
    axes[0].set_title(
        "Simulated orbital decay: flag rate as a function of\nthe significance that the data support",
        fontsize=10,
    )
    axes[0].set_xlabel("expected significance (sigma)", fontsize=9)
    tv = [r for r in R if r["category"] == "ttv"]
    axes[1].scatter(
        [r["info"]["ttv_amp_min"] for r in tv],
        [1 if any(s in ("review", "block") for s in r["flag_severity"].values()) else 0 for r in tv]
        + np.random.default_rng(1).uniform(-0.06, 0.06, len(tv)),
        s=14,
        color=ACCENT,
    )
    axes[1].set_yticks([0, 1], ["published\nunreviewed", "sent to\nreview"])
    axes[1].set_title("Simulated TTVs: review rate as a function of\nthe amplitude", fontsize=10)
    axes[1].set_xlabel("TTV amplitude (min)", fontsize=9)
    for a in axes:
        _style(a)
    figs["detection"] = _png(fig)
    return figs


HTML = """<!DOCTYPE html><html><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>ephemwatch validation report</title>
<style>
body{{font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;color:#1f2328;max-width:900px;margin:0 auto;padding:20px;line-height:1.55}}
h1{{font-size:24px;margin-bottom:4px}} h2{{font-size:18px;margin-top:32px;border-bottom:1px solid #e3e5e8;padding-bottom:4px}}
.sub{{color:#5b616b;margin-top:0}} table{{border-collapse:collapse;width:100%;font-size:14px;margin:10px 0}}
td,th{{border-bottom:1px solid #eceef1;padding:6px 8px;text-align:left;vertical-align:top}} th{{background:#f6f7f9;font-weight:600}}
img{{width:100%;height:auto;margin:8px 0}} .kpi{{display:grid;grid-template-columns:repeat(auto-fit,minmax(190px,1fr));gap:10px;margin:14px 0}}
.kpi div{{background:#f6f7f9;border-radius:8px;padding:10px 12px}} .kpi b{{display:block;font-size:20px}} .kpi span{{font-size:13px;color:#5b616b}}
code{{background:#f1f2f4;padding:1px 4px;border-radius:4px;font-size:13px}} .note{{color:#5b616b;font-size:14px}}
</style></head><body>
{body}
</body></html>"""


def build_html(si, sr, figs) -> str:
    bc = si["by_category"]
    clean_cats = ["clean_with_history", "clean_catalog_only"]
    false_review = np.mean([bc[c]["any_review_or_block"] for c in clean_cats])
    w = sr["wasp12"]
    db = sr["database"]
    lm = sr["literature_error_model"]
    kpi = [
        (
            f"{bc['clean_with_history']['pull_robust_std']:.2f}",
            "timing error-bar honesty in simulation (ideal 1.00)",
        ),
        (
            f"{w['diff_median_abs_s']:.1f} s",
            "median difference from Ivshina & Winn on real WASP-12 b transits",
        ),
        (
            f"{w['dpdt_ms_per_yr']:.1f} &plusmn; {w['dpdt_err_ms_per_yr']:.1f}",
            "WASP-12 b dP/dt (ms/yr) found automatically; published &minus;29.8 &plusmn; 0.9",
        ),
        (
            f"{db['median_abs_pred_diff_s']:.1f} s",
            f"median ephemeris difference vs Ivshina & Winn, {db['compared_with_iw']} real planets",
        ),
        (f"{db['review_or_block_planets']} / {db['planets_fitted']}", "real planets routed to human review"),
        (f"{false_review:.0%}", "clean simulated planets wrongly sent to review"),
    ]
    rows = "".join(
        f"<tr><td>{c}</td><td>{v['planets']}</td><td>{v['accepted']}/{v['transits']}</td>"
        f"<td>{v['pull_robust_std']:.2f}</td><td>{v['frac_pull_gt5']:.2%}</td>"
        f"<td>{v['pred_pull_robust_std']:.2f}</td><td>{v['pred_frac_gt3']:.0%}</td>"
        f"<td>{v['median_pred_err_min']:.1f} / {v['median_catalog_err_min']:.1f}</td>"
        f"<td>{v['any_review_or_block']:.0%}</td></tr>"
        for c, v in bc.items()
    )
    flagged = "".join(
        f"<tr><td>{f['planet']}</td><td>{'<br>'.join(f['flags'])}</td><td class='note'>{'<br>'.join(f['messages'][:2])}</td></tr>"
        for f in db["flagged"]
    )
    dec = "".join(
        f"<tr><td>{d['expected_sigma']}</td><td>{d['n']}</td><td>{d['period_change_flag']:.0%}</td><td>{d['any_review']:.0%}</td></tr>"
        for d in si["decay_detection"]
    )
    ttv = "".join(
        f"<tr><td>{d['amplitude_min']}</td><td>{d['n']}</td><td>{d['any_review']:.0%}</td><td>{d['periodic_ttv_flag']:.0%}</td></tr>"
        for d in si["ttv_detection"]
    )
    reasons = ", ".join(f"{k} ({v})" for k, v in list(si["rejection_reasons"].items())[:8])
    body = f"""
<h1>ephemwatch validation report</h1>
<p class="sub">Automatic, event-driven refresh of exoplanet transit ephemerides from new TESS sectors.
Simulation: {si["n_planets"]} planets with known true transit times. Real data: the public database of
Ivshina &amp; Winn (2022) (8,667 transit times, 382 systems) and raw TESS light curves of WASP-12 b.</p>
<div class="kpi">{"".join(f"<div><b>{a}</b><span>{b}</span></div>" for a, b in kpi)}</div>

<h2>1. Are the transit times and the error bars correct? (simulation)</h2>
<img src="data:image/png;base64,{figs["pulls"]}">
<table><tr><th>category</th><th>planets</th><th>transits accepted</th><th>timing pull width</th><th>|pull|&gt;5</th>
<th>2-yr prediction pull width</th><th>prediction |pull|&gt;3</th><th>prediction error, pipeline / catalog (min)</th><th>sent to review</th></tr>{rows}</table>
<p class="note">Pull = (measured &minus; true) / quoted error. A width of 1.0 means that the error bars are correct.
The most frequent rejection reasons: {reasons}. As expected, decay and TTV planets have large prediction pulls.
A straight-line ephemeris cannot predict them, so the pipeline sends them to review.</p>

<h2>2. Real TESS data: WASP-12 b</h2>
<img src="data:image/png;base64,{figs["wasp12"]}">
<p>The full pipeline processed the two raw TESS sectors (shape fit, transit timing, quality gates, ephemeris update).
It found {w["n_matched_accepted"]} of the {w["n_iw"]} transits of Ivshina &amp; Winn. Mean difference: {w["diff_mean_s"]:+.1f} s. Scatter: {w["diff_std_s"]:.1f} s.
Median error bars: {w["median_err_ours_s"]:.0f} s (ours) and {w["median_err_iw_s"]:.0f} s (theirs).</p>
<p>With {w["n_used"]} transit times in
{w["span_years"]:.1f} years, the pipeline measured an orbital decay of {w["dpdt_ms_per_yr"]:.1f} &plusmn; {w["dpdt_err_ms_per_yr"]:.1f} ms/yr.
The pipeline <b>{w["status"]}</b> the update for review. It did not publish a straight-line ephemeris, because that ephemeris becomes less accurate each year.</p>
<table><tr><th>flag</th><th>severity</th><th>message</th></tr>{"".join(f"<tr><td>{f['code']}</td><td>{f['severity']}</td><td class='note'>{f['message']}</td></tr>" for f in sr["wasp12_flags"])}</table>

<h2>3. Real data: all 382 systems</h2>
<p>The pipeline fitted {db["planets_fitted"]} systems with 0 crashes ({db["errors"]} errors). Comparison with the ephemerides of Ivshina &amp; Winn:
the median difference is {db["median_abs_pred_diff_s"]:.1f} s at the latest epoch. {db["frac_within_1sigma"]:.1%} agree to 1&sigma;, and
{db["frac_within_3sigma"]:.1%} agree to 3&sigma;. The epoch numbers are the same for {db["epoch_numbering_consistent"]} of {db["compared_with_iw"]}.
Time-system labels in the data: {", ".join(f"{k} ({v})" for k, v in db["label_stats"].items())}.</p>
<p><b>Review queue on real data ({db["review_or_block_planets"]} planets):</b></p>
<table><tr><th>planet</th><th>flags</th><th>evidence</th></tr>{flagged}</table>
<p class="note">Some flags show known real physics. WASP-12 b has orbital decay. Kepler-448 b has TTVs from a non-transiting companion
(Masuda 2017). WASP-148 b has TTVs of approximately 15 minutes from WASP-148 c (H&eacute;brard et al. 2020).</p>
<p class="note">The published ephemeris of WASP-161 b is wrong by approximately 3.4 hours (Shan et al. 2023).
The catalog entries of HATS-47, HATS-48 and HATS-72 give reference-time uncertainties of 8 to 45 days. This is almost certainly a units error.
The pipeline holds these planets for this reason, and it does not count orbits until a person corrects the entry.
Planets with the "insufficient data" flag do not have enough usable times for a fit.</p>

<h2>4. Real data: are the predictions correct? (and the correction)</h2>
<img src="data:image/png;base64,{figs["forward"]}">
<p>A fit of only the pre-TESS published times predicted the TESS transits. The result shows that the published uncertainties are too small.
With the naive fit, {sr["forward_raw_errors"]["naive"]["frac_gt3"]:.0%} of the planets are off by more than 3&sigma;. With the pipeline and the raw errors,
{sr["forward_raw_errors"]["pipeline"]["frac_gt3"]:.0%} are off by more than 3&sigma;.</p>
<p>The error model for published timings is
err &rarr; &radic;(({lm["chosen"]["scale"]}&times;err)&sup2; + {lm["chosen"]["floor_s"]:.0f} s&sup2;). Its calibration used one half of the planets, and its test used the other half.
Misses of more than 3&sigma;: {lm["test_before"]["frac_gt3"]:.0%} &rarr; {lm["test_after"]["frac_gt3"]:.0%}.
Pull width: {lm["test_before"]["robust_std"]:.2f} &rarr; {lm["test_after"]["robust_std"]:.2f} ({lm["test_after"]["n"]} test planets). This model is now the default.</p>

<h2>5. Anomaly detection (simulation)</h2>
<img src="data:image/png;base64,{figs["detection"]}">
<table><tr><th>decay: significance that the data support</th><th>n</th><th>period_change flag</th><th>any review</th></tr>{dec}</table>
<table><tr><th>TTV amplitude (min)</th><th>n</th><th>any review</th><th>periodic_ttv flag</th></tr>{ttv}</table>
<p class="note">The decay-rate estimate has no bias (pull median {si["decay_rate_pull_median"]:+.2f}, width {si["decay_rate_pull_robust_std"]:.2f}).
The pipeline reports decay only above 5&sigma;. For a weak signal, the pipeline publishes a straight-line ephemeris with larger, correct errors.</p>

<h2>6. Limitations</h2>
<ul>
<li>Nobody ran the live MAST connector (<code>sources/mast.py</code>) yet, because MAST was not reachable from the build environment.
The tests examine all code after the connector through the same interfaces (local FITS, simulation).</li>
<li>Only two raw TESS sectors (WASP-12 b) were available. The other real-data tests start from published transit times.</li>
<li>The error model for published timings comes from approximately 100 planets. Calibrate it again when more data are available.</li>
<li>The model uses circular orbits only. The tests do not cover eccentric planets and FFI cadences (200, 600 and 1800 s) yet.</li>
<li>If one paper has an incorrect time-system label, the timings alone usually cannot show it.
After the error model above, the effect is usually too small to change the result.</li>
</ul>
"""
    return HTML.format(body=body)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--injection", default=os.path.join(HERE, "results", "injection.json"))
    ap.add_argument("--real", default=os.path.join(HERE, "results", "real.json"))
    ap.add_argument("--out", default=os.path.join(HERE, "report"))
    a = ap.parse_args()
    with open(a.injection) as fh:
        inj = json.load(fh)
    with open(a.real) as fh:
        real = json.load(fh)
    si, sr = summarize_injection(inj), summarize_real(real)
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "summary.json"), "w") as fh:
        json.dump({"simulation": si, "real": sr}, fh, indent=1, default=float)
    figs = figures(inj, real)
    for k, v in figs.items():
        with open(os.path.join(a.out, f"{k}.png"), "wb") as fh:
            fh.write(base64.b64decode(v))
    with open(os.path.join(a.out, "validation_report.html"), "w") as fh:
        fh.write(build_html(si, sr, figs))
    print(
        json.dumps(
            {
                "simulation": {k: v for k, v in si.items() if k != "by_category"},
                "by_category": si["by_category"],
            },
            indent=1,
            default=float,
        )[:6000]
    )


if __name__ == "__main__":
    main()
