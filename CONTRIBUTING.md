# Contributing

Thank you for your interest in ephemwatch. You can open issues and pull requests.

## Set up

```bash
git clone https://github.com/binvant/ephemwatch.git
cd ephemwatch
pip install -e ".[dev]"
pre-commit install
```

## Before you open a pull request

Run these commands:

```bash
ruff check . && ruff format --check .
mypy
pytest --cov
```

CI runs the same checks on Python 3.10, 3.11 and 3.12.

If a change affects a connector in `ephemwatch/sources/`, start the `live-archives` workflow from the
Actions tab. Examine the results before you merge the change.

## Rules for changes

- If a change affects measured times, error bars, gates or flags, add a test.
- For such a change, run `validation/run_injection.py --seed 7` before and after the change. Compare
  the two results. With the same seed, the results are identical on each run.
- Put thresholds in `config.py`. Do not write them in other modules.
- Use BJD_TDB in days for all times in the package. Convert times only at the inputs, with
  `timesys.py`.
- A new data source must implement `sources/base.LightCurveSource`. Do not change the pipeline for a
  new source.
- A new check must return `Flag` objects with a `FlagCode` and a `Severity`. A check must not publish.
  Only the pipeline publishes.
- Each commit must contain one change. In the commit message, write what changed and why.

## Writing style

All documentation, comments, docstrings and messages use ASD-STE100 Simplified Technical English
(Issue 9). The standard is free of charge from [asd-ste100.org](https://asd-ste100.org).
These are the main rules:

- Write instructions with 20 words or fewer in each sentence. Write descriptions with 25 words or
  fewer in each sentence.
- Write one instruction in each sentence, and use the imperative.
- Put a condition before its instruction: "If the label is unknown, reject the row."
- Use the active voice and simple tenses. Do not use "-ing" forms, except in technical names.
- Use only "can", "must" and "will" as modal verbs.
- Do not use one word for two different things. For example, use "make sure" or "examine" as
  verbs. Do not use "check", "verify" or "ensure" as verbs.
- Do not use semicolons, em dashes or contractions.
- Write paragraphs with six sentences or fewer.

These technical names and verbs are approved for this project:

- Physics names: ephemeris, epoch, transit, mid-transit time, timing, O−C, TTV, jitter, pull, prior,
  red noise, cycle count, BJD_TDB, SNR.
- Pipeline names: sector, cadence, light curve, gate, flag, check, review queue.
- Verbs: fit, refit, publish, ingest, poll, parse, convert, normalize, calibrate, clone, commit, push,
  install, run, download.

## Report a problem with a planet

Open an issue. Give the planet name and the message from the review queue. If you know the published
reference with the incorrect timings, give it too, with its time-system label.
