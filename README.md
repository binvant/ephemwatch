<p align="center">
  <img src="docs/images/banner.svg" alt="ephemwatch: up-to-date transit predictions for TESS planets" width="100%">
</p>

<p align="center">
  <a href="https://github.com/binvant/ephemwatch/actions/workflows/ci.yml"><img src="https://github.com/binvant/ephemwatch/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <img src="https://img.shields.io/badge/python-3.10%20%7C%203.11%20%7C%203.12-3776ab?logo=python&logoColor=white" alt="Python 3.10 | 3.11 | 3.12">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-2e8b57" alt="MIT license"></a>
  <a href="https://github.com/astral-sh/ruff"><img src="https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json" alt="Ruff"></a>
</p>

ephemwatch keeps the transit predictions for known exoplanets up to date. When TESS releases a new
sector, ephemwatch measures the transits again, refits the timetable of each planet and publishes the
new values. If the data show an unusual result, it does not publish automatically. It puts the planet
in a review queue, and a person decides.

## Why I made this

An *ephemeris* is the transit timetable of a planet. It has two values: a reference mid-transit time
`T0` and an orbital period `P`. Transit number `n` occurs at `T0 + n·P`.

The period always has an error, and this error grows with each orbit. For a typical planet that TESS
found, the predicted transit time is wrong by more than 30 minutes after approximately one year. Then
the prediction is not accurate enough to schedule observations with JWST or with telescopes on the
ground.

<p align="center"><img src="docs/images/staleness.png" alt="The prediction error of a simulated TESS planet grows with time, and each new TESS sector makes it small again" width="90%"></p>

A straight-line refit is easy. The difficult part is to know when the refit is wrong. Published transit
times use different time systems (BJD or HJD, TDB or UTC), and many of their error bars are too small.
A straight line can also hide real physics, for example orbital decay or transit-timing variations
(TTVs). I wanted a tool that does the routine updates automatically and sends all other cases to a
person.

## What it does

ephemwatch:

- processes each new TESS sector one time. If you process a sector again, the new results replace the
  old results.
- measures each mid-transit time with an error bar that agrees with the real scatter. In the
  simulations, the error bars are correct to 4%.
- rejects bad transits: partial transits, gaps, low signal-to-noise, red noise, flares and the wrong
  depth. It keeps each rejected transit with the reason.
- converts all times to BJD_TDB. It reads labels such as `HJD`, `BJD` and `HJD_TBD` strictly, records
  each assumption and refuses labels that it does not know.
- gives a transit an epoch number only when the prediction is clear. It never guesses a cycle count.
- examines each fit for orbital decay, periodic TTVs, UTC/TDB mix-ups, outliers and sudden jumps.
- gives each flag one of three severities: `info`, `review` or `block`. It never publishes a blocked
  update.
- stores each timing, each ephemeris version and each decision with its source.

## How it works

<p align="center"><img src="docs/images/pipeline.svg" alt="Pipeline: a new TESS sector, transit measurement, quality gates, ephemeris fit and anomaly checks, then the catalog or the review queue" width="100%"></p>

| Step | What it does | Code |
|---|---|---|
| Trigger | Finds the TESS sectors that ephemwatch did not process yet. | [`pipeline.py`](ephemwatch/pipeline.py), [`sources/mast.py`](ephemwatch/sources/mast.py) |
| Shape | Fits one transit shape for each planet in each sector, from all the transits in that sector. | [`shape.py`](ephemwatch/shape.py) |
| Timing | Measures the mid-time of each transit. A dense grid search finds the global minimum. | [`transit_fit.py`](ephemwatch/transit_fit.py) |
| Gates | Accepts or rejects each transit and records the reason. | [`quality.py`](ephemwatch/quality.py) |
| Time systems | Converts each published time to BJD_TDB. | [`timesys.py`](ephemwatch/timesys.py) |
| Ephemeris | Gives each transit an epoch number and fits a line. It removes outliers and adds extra scatter if the data show it. | [`ephemeris.py`](ephemwatch/ephemeris.py) |
| Checks | Decides the result: publish, publish and review, or hold. | [`anomaly.py`](ephemwatch/anomaly.py) |
| State | Keeps the timings, the versions, the processed sectors and the review queue in SQLite. | [`store.py`](ephemwatch/store.py) |
| Publish | Writes a versioned catalog (JSON and CSV), a changelog and the review queue. | [`publish.py`](ephemwatch/publish.py) |

All data sources use the same small [protocol](ephemwatch/sources/base.py). The pipeline does not know
if its data come from live TESS, from local FITS files or from a simulation. Because of this, the tests
can run the full pipeline offline.

## Install

```bash
git clone https://github.com/binvant/ephemwatch.git
cd ephemwatch
pip install -e ".[mast]"     # the mast extra adds live TESS downloads
```

You must have Python 3.10 or later. Without the `mast` extra, all features work except live downloads.

## Quick start

```bash
ephemwatch --db state.db load-catalog --exoplanet-archive    # add the planets and their first ephemerides
ephemwatch --db state.db ingest-timings my_timings.csv       # optional: add published transit times
ephemwatch --db state.db poll                                # process each new TESS sector
ephemwatch --db state.db publish --out public/               # write catalog.json, catalog.csv, CHANGELOG.md
ephemwatch --db state.db review                              # show the items for a person to examine
```

The timings file is a CSV with the columns `planet,tc,tc_err,label,reference`.

You can also use ephemwatch from Python:

```python
from ephemwatch.pipeline import Pipeline
from ephemwatch.sources.local import LocalSource
from ephemwatch.store import Store

with Store("state.db") as store:
    pipe = Pipeline(store, LocalSource({("WASP-12", 20): "wasp12_s20.fits"}))
    for report in pipe.poll():
        print(report)  # SectorReport(sector=20, planets=1, published=1, held=0, ...)
```

The catalog is plain JSON. Transit `n` occurs at `t0_bjd_tdb + n * period_days`, and the
uncertainties are in seconds.

### Run it as a service

The workflow [`.github/workflows/ephemwatch.yml`](.github/workflows/ephemwatch.yml) runs `poll` and
`publish` every 6 hours. It keeps the state and the outputs on the
[`data`](https://github.com/binvant/ephemwatch/tree/data) branch. Each run replaces that branch with one
new commit, so the history of `main` has only code. The catalog is
[`public/catalog.json`](https://github.com/binvant/ephemwatch/blob/data/public/catalog.json) on that
branch.

A run does not start a new sector after 240 minutes (`poll --time-budget-min 240`), and the next run
continues. The service downloads light curves in parallel. A sector for the full catalog takes
approximately 0.5 to 3 minutes (sectors 1 and 2: 181 s and 29 s). The first backfill of 109 sectors
takes some hours. After that, a run has work only when TESS releases a new sector, approximately one
time each month.

MAST sometimes closes a connection or does not reply in time. ephemwatch tries each MAST request
three times, with a longer wait each time. If a planet still fails, the next run tries it again, up
to three runs. After that, the error stays in the review queue.

If more than 20% of the planets in a
sector fail, the sector stays open, and the next run tries the full sector again. If MAST is not
available for a full run, the run stops without an error, and the next run continues. A run fails
only if a sector stays open, or if four runs in sequence cannot reach MAST. To start again from the
catalog, start the workflow manually with `start_over` set to `yes`.

## Results on real data

I tested the pipeline on the public transit-timing database of
[Ivshina & Winn (2022)](https://github.com/transit-timing/tt). The database contains raw TESS light
curves of WASP-12 b and 8,667 published transit times for 382 systems.

<p align="center"><img src="docs/images/wasp12_oc.png" alt="Observed minus predicted transit times of WASP-12 b. The points follow a curve that goes down with time." width="90%"></p>

WASP-12 b is the best-known case of orbital decay, so it is a good test. From the raw TESS light
curves, ephemwatch found all 40 transits that Ivshina & Winn measured. The median difference is 9.6 s,
and the error bars are 44 s (theirs are 43 s).

The fit then measured the orbital decay: dP/dt = −34.7 ± 3.5 ms/yr. The published value is
−29.8 ± 0.9 ms/yr, so the difference is 1.4σ. ephemwatch held the update for review. A straight-line
ephemeris for this planet becomes less accurate each year, so it did not publish one.

For all 382 systems:

- The ephemerides agree with Ivshina & Winn to a median of 3.3 s.
- The orbit numbers are the same for 314 of 314 planets.
- 13 planets went to the review queue. Some are known real signals: the decay of WASP-12 b, and the
  TTVs of Kepler-448 b and WASP-148 b from companion planets. Others are catalog problems. The
  published ephemeris of WASP-161 b is wrong by approximately 3.4 hours, and three catalog entries
  give reference-time errors that are not possible.
- Published error bars are too small. I fit only the timings from before TESS and predicted the TESS
  transits. For 20% of the planets, the prediction was wrong by more than 3σ. An error model that I
  calibrated on one half of the planets decreased this to 2% on the other half. It is now the default.

## Live archive tests

My build environment cannot reach MAST, but the GitHub runners can. The `live-archives` workflow runs
[`validation/run_live.py`](validation/run_live.py) on a runner each week, and you can also start it
from the Actions tab. It compares the live data with the reference files of Ivshina & Winn. The first
run gave these results ([`live.json`](validation/report/live.json)):

| Check | Result |
|---|---|
| Catalog download (NASA Exoplanet Archive) | 4,736 transiting planets. The period of WASP-12 b agrees to 0.04 s. |
| Sector discovery | Sector 109 is the newest. The search used 5 queries and 2 s. |
| Target query | WASP-12 is in sectors 20, 43, 44, 45, 71 and 72, with no false hits. |
| Light curves, sectors 20 and 43 | The same cadences as the reference files. Transit times agree to a median of 0.4 s. |
| Full poll for WASP-12 b | 109 sectors in 35 s. ephemwatch accepted 119 of 122 TESS transits and held the update for review. |
| One sector for the full catalog | Sector 109: 72 planets, 49 updates published, 0 errors. |

This first run downloaded the light curves one at a time, and sector 109 took 41 minutes. Now the
pipeline downloads them in parallel, and a sector takes a few minutes.

With all six TESS sectors, the decay rate of WASP-12 b is −35.1 ± 1.7 ms/yr, from 226 transit times
in 15.8 years. Recent papers give −30.9 ± 0.8 ms/yr (Sodickson & Grunblatt 2025) and
−32.0 ± 0.8 ms/yr ([Biswas et al. 2025](https://arxiv.org/abs/2510.06589)). My value is 2.2σ and
1.7σ higher, and I did not find the cause yet.

The live run also showed a false flag. The periodic-TTV check reported WASP-12 b with a period of 5,286
orbits. That is the full data span, so the signal was the decay curve and not a periodic TTV.

I corrected the check. It now uses only periods with two or more cycles in the data. When the period
changes, it examines the residuals of the quadratic model. The review rates in the simulation did not
change, and WASP-12 b now has only the period-change flag.

## Independent timing check

A timing flag can come from the light curves or from my timing code. For a TTV candidate, I
measure the transit times again with a second method that does not use the ephemwatch timing
code: [`validation/run_independent_timing.py`](validation/run_independent_timing.py). It fits a
trapezoid model to each transit, and its predictions come only from the catalog ephemeris. Then
it compares the two sets of times for each sector.

To run it, start the `independent-timing` workflow from the Actions tab and type the planet names.
Each run adds one JSON file to the [`results`](https://github.com/binvant/ephemwatch/tree/results)
branch, in one folder for each UTC date. For example, the run for my six TTV candidates made
[`independent-timing/2026-12-16/024027Z_run-49703464194.json`](https://github.com/binvant/ephemwatch/blob/results/independent-timing/2026-12-16/024027Z_run-49703464194.json).

The workflow does not replace or delete files on that branch, so the branch keeps all results.
The [README of the branch](https://github.com/binvant/ephemwatch/blob/results/README.md) describes
the contents of the files.

## Simulation tests

The simulation has 400 planets with known true transit times. It adds realistic noise, gaps, flares,
orbital decay, TTVs and incorrect time-system labels. Then the full pipeline processes each planet one
sector at a time, as it does with live data.

<p align="center"><img src="validation/report/pulls.png" alt="Timing errors divided by the quoted errors follow a unit Gaussian" width="90%"></p>

| Test | Result |
|---|---|
| Timing error bars (pull width, 1.00 is ideal) | 1.04 |
| Accepted transits that are wrong by more than 5σ | 0.04% (rejected transits: 5.7%) |
| Clean planets sent to review by mistake | 0 of 200 |
| Prediction error 2 years later (ephemwatch / catalog) | ~0.2 min / 6 to 7 min |
| Orbital decay flagged (5 to 10σ / more than 10σ) | 90% / 100% |
| Planets with TTVs sent to review | 82% |

The full report with all the figures is in [`validation/report/`](validation/report/). Download
`validation_report.html` and open it in a browser.

To run all the tests again:

```bash
pip install -e ".[dev]"
python validation/run_injection.py --n-scale 2 --seed 7      # 400 simulated planets, ~5 min
git clone https://github.com/transit-timing/tt /tmp/tt
python -I validation/run_real.py --tt /tmp/tt                 # real data, ~1 min
python validation/make_report.py
python -I docs/make_figures.py --tt /tmp/tt                   # README figures
```

## Configuration

All thresholds are in [`config.py`](ephemwatch/config.py), as frozen dataclasses. To change a policy,
give a different value:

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
├── pipeline.py        the main loop: poll -> measure -> update -> publish or hold
├── transit_fit.py     mid-time and error of each transit
├── shape.py           transit geometry, the batman wrapper, shape fit for each sector
├── quality.py         quality gates for each transit
├── ephemeris.py       epoch numbers, linear and quadratic fits, jitter
├── anomaly.py         checks that decide: publish, review or block
├── timesys.py         BJD/HJD/JD and TDB/TT/UTC conversions
├── store.py           SQLite state with typed records
├── publish.py         catalog, changelog, review queue
├── cli.py             command-line interface
└── sources/           data sources with one protocol
    ├── base.py        LightCurveSource protocol, NullSource
    ├── mast.py        live TESS data (lightkurve, astroquery)
    ├── local.py       local FITS files
    ├── synthetic.py   simulated sectors with known true values
    ├── catalog.py     planet catalogs (NASA Exoplanet Archive, CSV)
    └── published.py   published transit times
tests/                 106 unit and integration tests
validation/            simulation tests, real-data tests and the report
docs/                  README figures and the script that makes them
.github/               CI, the service, the archive checks, and the script that saves results
```

## Development

```bash
pip install -e ".[dev]"
pre-commit install          # optional: run ruff and mypy at each commit
pytest --cov                # 88 tests, ~95% coverage
ruff check . && ruff format --check . && mypy
```

Some rules for the code:

- All times in the package are BJD_TDB, in days. [`units.py`](ephemwatch/units.py) has the conversion
  constants.
- All thresholds are in `config.py`.
- Checks return `Flag` objects. Only the pipeline publishes.
- The store returns typed records, not raw database rows.
- Comments, docstrings, messages and documentation use ASD-STE100 Simplified Technical English.

CI runs lint, type checks and tests on Python 3.10, 3.11 and 3.12. The `live-archives` workflow runs
the live tests each week. For more information, see
[CONTRIBUTING.md](CONTRIBUTING.md).

## Limitations

- GitHub turns off scheduled workflows in a public repository after 60 days with no activity. If this
  occurs, turn on the `ephemwatch` workflow again in the Actions tab.
- In sector 109, ephemwatch rejected 286 of 604 transits. I did not examine the reasons yet.
- The model uses circular orbits only. I tested 2-minute cadence data, but not full-frame-image
  cadences.
- I calibrated the error model for published timings (errors × 2.5, with a 90 s floor) on
  approximately 100 planets.
- If one paper has an incorrect time-system label, the timings alone usually cannot show it. After the
  error model, the effect is usually too small to change the result.

## Roadmap

- [x] Run the connectors against the live archives
- [x] Limit the time of each run, and start the schedule
- [x] Ignore periodic-TTV signals with a period longer than half of the data span
- [ ] Find why ephemwatch rejects many transits in the full catalog
- [ ] Add full-frame-image cadences (200 s, 600 s and 1800 s)
- [ ] Add eccentric orbits and joint TTV models
- [ ] Make a public catalog page and an API

## Citation and credits

If you use ephemwatch, please cite it with [`CITATION.cff`](CITATION.cff).

The tests use the public database and light curves of Ivshina & Winn (2022, ApJS 259, 62). This
repository does not contain copies of them. The TESS data come from the Mikulski Archive for Space
Telescopes (MAST). The transit models use [batman](https://github.com/lkreidberg/batman)
(Kreidberg 2015), and the time conversions use [Astropy](https://www.astropy.org).

## License

[MIT](LICENSE) © 2026 Binvant Bajwa
