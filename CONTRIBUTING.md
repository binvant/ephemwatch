# Contributing

Thanks for your interest in ephemwatch. Issues and pull requests are welcome.

## Setup

```bash
git clone https://github.com/binvant/ephemwatch.git
cd ephemwatch
pip install -e ".[dev]"
pre-commit install
```

## Before you open a pull request

```bash
ruff check . && ruff format --check .
mypy
pytest --cov
```

CI runs the same checks on Python 3.10, 3.11 and 3.12.

## Guidelines

- **Science changes need evidence.** Anything that changes measured times, error bars, gates or
  flags should come with a test, and ideally a before/after run of
  `validation/run_injection.py --seed 7` (results are reproducible bit for bit).
- **Thresholds go in `config.py`**, not inline.
- **Times are BJD_TDB in days** everywhere inside the package. Convert at the edges with `timesys.py`.
- **New data sources** implement `sources/base.LightCurveSource`; the pipeline must not need changes.
- **New checks** return `Flag` objects with a `FlagCode` and `Severity`; they never publish anything
  themselves.
- Keep commits focused and messages descriptive (what and why).

## Reporting a problem with a planet

Open an issue with the planet name, the review-queue message, and if possible the published
reference whose timings look wrong (time-system label included).
