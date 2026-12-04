<p align="center">
  <img src="docs/images/banner.svg" alt="ephemwatch: fresh transit predictions for every TESS planet" width="100%">
</p>

<p align="center">
  <a href="https://github.com/binvant/ephemwatch/actions/workflows/ci.yml"><img src="https://github.com/binvant/ephemwatch/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <img src="https://img.shields.io/badge/python-3.10%20%7C%203.11%20%7C%203.12-3776ab?logo=python&logoColor=white" alt="Python 3.10 | 3.11 | 3.12">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-2e8b57" alt="MIT license"></a>
  <a href="https://github.com/astral-sh/ruff"><img src="https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json" alt="Ruff"></a>
  <img src="https://img.shields.io/badge/types-mypy-2a6db2" alt="Checked with mypy">
  <img src="https://img.shields.io/badge/coverage-95%25-2e8b57" alt="Coverage 95%">
</p>

<p align="center">
  <b>Keep exoplanet transit predictions fresh, automatically.</b><br>
  ephemwatch watches for new TESS data, re-measures every transit, refits each planet's timetable
  with honest error bars, publishes the routine updates, and sends the surprises to a human.
</p>

<p align="center">
  <a href="#quick-start">Quick start</a> &#183;
  <a href="#how-it-works">How it works</a> &#183;
  <a href="#results-on-real-data">Results</a> &#183;
  <a href="#validation">Validation</a> &#183;
  <a href="#development">Development</a>
</p>

---

## Why

An **ephemeris** is a planet's transit timetable: a reference mid-transit time `T0` and a period `P`,
so the n-th transit happens at `T0 + n·P`. Every period is uncertain, and that error adds up with every
orbit, so predictions go stale. For a typical TESS discovery, the prediction is off by more than half an
hour within about a year, which is too late to schedule JWST or ground-based follow-up.

<p align="center"><img src="docs/images/staleness.png" alt="Prediction uncertainty grows until a new TESS sector refreshes it" width="90%"></p>

Refreshing ephemerides is routine work, but doing it blindly is dangerous: published timings mix time
systems (BJD vs HJD, TDB vs UTC), quoted errors are often optimistic, and a straight-line fit silently hides
real physics such as orbital decay or transit-timing variations (TTVs). ephemwatch automates the routine
and flags everything else.

## Features

- **Hands-off refresh**: processes each new TESS sector once; safe to re-run, restart or backfill.
- **Honest error bars**: profile-likelihood transit timing, rescaled to the measured scatter and inflated
  for correlated noise. Validated: errors are within 4% of ideal in simulation.
- **Quality gates**: partial transits, gaps, low SNR, red noise, flares and wrong-depth events are rejected,
  and kept with the reason, so nothing disappears silently.
- **Strict time systems**: everything is BJD_TDB; labels like `HJD`, `BJD`, `HJD_TBD` are parsed strictly,
  assumptions are recorded, unknown labels are refused.
- **Never guesses a cycle count**: transits are numbered only when the prediction is unambiguous.
- **Physics-aware checks**: orbital decay, periodic TTVs, UTC/TDB mix-ups, outliers, sudden jumps.
- **Human in the loop**: three severities (`info`, `review`, `block`); blocked updates never go live.
- **Auditable**: every timing, every ephemeris version and every decision is stored with provenance.

## How it works

<p align="center"><img src="docs/images/pipeline.svg" alt="Pipeline: new TESS sector, measure transits, quality gates, fit ephemeris, anomaly checks, then publish or review" width="100%"></p>

| Stage | What happens | Module |
|---|---|---|
| Trigger | Finds TESS sectors that have not been processed yet. | [`pipeline.py`](ephemwatch/pipeline.py), [`sources/mast.py`](ephemwatch/sources/mast.py) |
| Shape | Fits one transit shape per planet per sector from the stacked transits. | [`shape.py`](ephemwatch/shape.py) |
| Timing | Mid-time of each transit with the baseline solved analytically and a dense grid search (no local minima). | [`transit_fit.py`](ephemwatch/transit_fit.py) |
| Gates | Accept or reject each transit, recording why. | [`quality.py`](ephemwatch/quality.py) |
| Time systems | Parse and convert every published time to BJD_TDB. | [`timesys.py`](ephemwatch/timesys.py) |
| Ephemeris | Epoch numbering, robust linear fit, fitted extra scatter, calibrated error model for published times. | [`ephemeris.py`](ephemwatch/ephemeris.py) |
| Checks | Decide: publish, publish and review, or hold. | [`anomaly.py`](ephemwatch/anomaly.py) |
| State | SQLite with timings, versions, processed sectors and the review queue. | [`store.py`](ephemwatch/store.py) |
| Publish | Versioned catalog (JSON/CSV), changelog, review queue. | [`publish.py`](ephemwatch/publish.py) |

All data sources implement one small [protocol](ephemwatch/sources/base.py), so the pipeline cannot tell
live TESS data from local FITS files or simulations. That is what makes it fully testable offline.

## Installation

```bash
git clone https://github.com/binvant/ephemwatch.git
cd ephemwatch
pip install -e ".[mast]"     # live TESS access via lightkurve + astroquery
```

Python 3.10 or newer. Without the `mast` extra, everything except live downloads works.

## Quick start

```bash
ephemwatch --db state.db load-catalog --exoplanet-archive    # planets + starting ephemerides
ephemwatch --db state.db ingest-timings my_timings.csv       # optional history: planet,tc,tc_err,label,reference
ephemwatch --db state.db poll                                # process every new TESS sector
ephemwatch --db state.db publish --out public/               # catalog.json, catalog.csv, CHANGELOG.md
ephemwatch --db state.db review                              # what needs a human
```

Or from Python:

```python
from ephemwatch.pipeline import Pipeline
from ephemwatch.sources.local import LocalSource
from ephemwatch.store import Store

with Store("state.db") as store:
    pipe = Pipeline(store, LocalSource({("WASP-12", 20): "wasp12_s20.fits"}))
    for report in pipe.poll():
        print(report)  # SectorReport(sector=20, planets=1, published=1, held=0, ...)
```

The published catalog is plain JSON: `T(n) = t0_bjd_tdb + n * period_days`, with uncertainties in seconds.

### Running it as a service

[`.github/workflows/ephemwatch.yml`](.github/workflows/ephemwatch.yml) runs `poll` and `publish` and
commits the outputs. It is manual-only until the live MAST connector has been run once against the
real archive (see [Limitations](#limitations)); then uncomment its `schedule`.

## Results on real data

The pipeline was run on the public transit-timing database of
[Ivshina & Winn (2022)](https://github.com/transit-timing/tt): raw TESS light curves of WASP-12 b and
8,667 published transit times for 382 systems.

<p align="center"><img src="docs/images/wasp12_oc.png" alt="WASP-12 b observed minus predicted transit times following a downward parabola" width="90%"></p>

- **WASP-12 b**: from the raw TESS light curves it recovered all 40 of Ivshina & Winn's transits
  (median difference 9.6 s, error bars 44 s vs their 43 s). It then found the planet's shrinking orbit,
  dP/dt = −34.7 ± 3.5 ms/yr (published: −29.8 ± 0.9 ms/yr), and **held the update for review** instead of
  publishing a straight-line ephemeris that would keep drifting.
- **382 systems**: ephemerides agree with Ivshina & Winn's to a median of 3.3 s; orbit numbering is
  identical for 314/314 planets.
- **13 planets routed to review**, including known real signals (WASP-12 b decay; Kepler-448 b and
  WASP-148 b TTVs from companion planets) and catalog problems (WASP-161 b's published ephemeris is off by
  about 3.4 hours; three catalog entries list impossible reference-time errors).
- **Published errors are optimistic**: predicting TESS transits from pre-TESS papers alone, 20% of planets
  missed by more than 3σ. An error model calibrated on half the planets cut that to 2% on the other half,
  and is now the default.

## Validation

400 simulated planets with known truth (realistic noise, gaps, flares, decay, TTVs and mislabelled time
systems) run through the full event-driven pipeline:

<p align="center"><img src="validation/report/pulls.png" alt="Timing errors divided by quoted errors follow a unit Gaussian" width="90%"></p>

| Check | Result |
|---|---|
| Timing error bars (pull width, ideal 1.00) | **1.04** |
| Accepted transits off by more than 5σ | **0.04%** (vs 5.7% of rejected ones) |
| Clean planets wrongly sent to review | **0 / 200** |
| Prediction error 2 years out, ephemwatch vs catalog | **~0.2 min vs ~6-7 min** |
| Orbital decay flagged when the data support 5-10σ / >10σ | **90% / 100%** (and the rate estimate is unbiased) |
| Planets with TTVs sent to review | **82%** |

The full report with all figures is in [`validation/report/`](validation/report/)
(download `validation_report.html` and open it in a browser). Reproduce everything:

```bash
pip install -e ".[dev]"
python validation/run_injection.py --n-scale 2 --seed 7      # 400 simulated planets, ~5 min
git clone https://github.com/transit-timing/tt /tmp/tt
python -I validation/run_real.py --tt /tmp/tt                 # real data, ~1 min
python validation/make_report.py
python -I docs/make_figures.py --tt /tmp/tt                   # README figures
```

## Configuration

Every threshold lives in [`config.py`](ephemwatch/config.py) as a frozen dataclass, so a deployment can
tighten or relax policy explicitly:

```python
from ephemwatch.config import Config, EphemerisConfig, GateConfig

cfg = Config(
    gates=GateConfig(min_snr=12.0),
    ephemeris=EphemerisConfig(period_change_min_sigma=4.0),
)
pipe = Pipeline(store, source, cfg)
```

## Project layout

```
ephemwatch/
├── pipeline.py        orchestration: poll -> measure -> update -> publish/hold
├── transit_fit.py     per-transit mid-times and errors
├── shape.py           transit geometry, batman wrapper, per-sector shape fit
├── quality.py         per-transit gates
├── ephemeris.py       epoch assignment, linear/quadratic fits, jitter
├── anomaly.py         checks that decide publish / review / block
├── timesys.py         BJD/HJD/JD and TDB/TT/UTC conversions
├── store.py           SQLite state with typed records
├── publish.py         catalog, changelog, review queue
├── cli.py             command-line interface
└── sources/           data sources behind one protocol
    ├── base.py        LightCurveSource protocol, NullSource
    ├── mast.py        live TESS (lightkurve / astroquery)
    ├── local.py       local FITS files
    ├── synthetic.py   simulated sectors with known truth
    ├── catalog.py     planet catalogs (NASA Exoplanet Archive, CSV)
    └── published.py   published transit times
tests/                 77 unit and integration tests
validation/            simulation + real-data validation and report
docs/                  README figures and the script that makes them
```

## Development

```bash
pip install -e ".[dev]"
pre-commit install          # optional: ruff + mypy on every commit
pytest --cov                # 77 tests, ~95% coverage
ruff check . && ruff format --check . && mypy
```

Conventions: internal times are BJD_TDB in days ([`units.py`](ephemwatch/units.py) holds conversions);
thresholds live in `config.py`; checks return `Flag` objects and never publish by themselves; the store
returns typed records, never raw rows. CI runs lint, types and tests on Python 3.10-3.12.
See [CONTRIBUTING.md](CONTRIBUTING.md).

## Limitations

- The live MAST connector ([`sources/mast.py`](ephemwatch/sources/mast.py)) follows the lightkurve and
  astroquery APIs but has not yet been run against the real archive. Everything downstream of it is tested.
- Circular orbits only; 2-minute cadence validated, full-frame-image cadences not yet.
- The published-timing error model (errors ×2.5 with a 90 s floor) was calibrated on ~100 planets.
- A time-system mislabel in a single paper is usually undetectable from timings alone (and usually too
  small to matter after the error model).

## Roadmap

- [ ] First live run against MAST, then enable the daily schedule
- [ ] Full-frame-image cadences (200 s / 600 s / 1800 s)
- [ ] Eccentric orbits and joint TTV modelling
- [ ] Public catalog page and API

## Citation and acknowledgements

If you use ephemwatch, please cite it via [`CITATION.cff`](CITATION.cff).
Validation uses the public database and light curves of Ivshina & Winn (2022, ApJS 259, 62), which are not
redistributed here. TESS data are provided by the Mikulski Archive for Space Telescopes (MAST). Transit models use
[batman](https://github.com/lkreidberg/batman) (Kreidberg 2015); time conversions use [Astropy](https://www.astropy.org).

## License

[MIT](LICENSE) © 2026 Binvant Bajwa
