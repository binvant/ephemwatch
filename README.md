# ephemwatch results

This branch keeps the results of the checks that I start manually in
[binvant/ephemwatch](https://github.com/binvant/ephemwatch). The workflows only add files to
this branch. They do not replace or delete files, so the branch keeps all results and their history.

## independent-timing/

The `independent-timing` workflow adds one JSON file for each run, in one folder for each UTC date:

```
independent-timing/YYYY-MM-DD/HHMMSSZ_run-<run id>.json
```

The date and time are the start of the measurement, in UTC. The run ID links to the run page:
`https://github.com/binvant/ephemwatch/actions/runs/<run id>`.

Each file has three parts:

| Key | Contents |
|---|---|
| `meta` | Start and end times (UTC), planets, search half width (hours), code commit, run URL |
| `results` | For each planet: the transit shape (`t14_h`, `t12_h`) and each transit. A transit has the sector, the epoch, the mid-time `tc` (BJD_TDB), the error `err_s` (seconds), and the ephemwatch time of the same transit. |
| `summaries` | For each planet: the comparison with the ephemwatch times, in total and for each sector |

The method is in
[`validation/run_independent_timing.py`](https://github.com/binvant/ephemwatch/blob/main/validation/run_independent_timing.py).

## Get all results

```
git clone --branch results --single-branch https://github.com/binvant/ephemwatch ephemwatch-results
```
