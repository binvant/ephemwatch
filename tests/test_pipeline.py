import json

from ephemwatch.config import Config
from ephemwatch.models import FlagCode, Status
from ephemwatch.pipeline import Pipeline
from ephemwatch.publish import export
from ephemwatch.sources.base import LightCurveSource, NullSource
from ephemwatch.sources.synthetic import SyntheticSource


def test_sources_satisfy_protocol(make_sim):
    sim = make_sim()
    assert isinstance(sim.source, LightCurveSource)
    assert isinstance(NullSource(), LightCurveSource)


def test_end_to_end_and_idempotent(make_sim):
    sim = make_sim()
    pipe = Pipeline(sim.store, sim.source)
    reports = pipe.poll()
    assert [r.sector for r in reports] == [5, 32, 60]
    assert all(r.errors == 0 for r in reports)
    n_timings = len(sim.store.timings("SIM", accepted_only=False))
    assert pipe.poll() == []  # nothing new
    pipe.process_sector(32)  # a forced second run replaces the results and does not add duplicates
    assert len(sim.store.timings("SIM", accepted_only=False)) == n_timings
    rec = sim.store.latest_ephemeris("SIM")
    assert rec is not None
    # the published prediction for 2 years later agrees with the truth to 4 sigma
    tp, sp = rec.as_prior().predict(900)
    assert abs(tp - sim.truth.tc(900)) < 4 * sp


def test_versions_accumulate(make_sim):
    sim = make_sim()
    Pipeline(sim.store, sim.source).poll()
    history = sim.store.ephemeris_history("SIM")
    assert [h.version for h in history] == list(range(1, len(history) + 1))
    assert len(history) == 3


def test_failure_isolated_to_one_planet(make_sim):
    sim = make_sim()

    class Broken(SyntheticSource):
        def get_lightcurve(self, planet, sector):
            raise RuntimeError("temporary archive fault")

    rep = Pipeline(sim.store, Broken([sim.truth])).process_sector(5)
    assert rep.errors == 1
    items = sim.store.review_items()
    assert items
    assert items[0].code == FlagCode.PIPELINE_ERROR
    assert "temporary archive fault" in items[0].message


def test_failed_sector_stays_open_and_a_retry_resolves_the_error(make_sim):
    sim = make_sim()

    class Broken(SyntheticSource):
        def get_lightcurve(self, planet, sector):
            raise RuntimeError("temporary archive fault")

    rep = Pipeline(sim.store, Broken([sim.truth])).process_sector(5)
    assert not rep.complete
    assert not sim.store.is_processed(5, sim.source.name)
    assert [i.evidence["sector"] for i in sim.store.review_items()] == [5]
    pipe = Pipeline(sim.store, sim.source)
    assert [r.sector for r in pipe.poll(max_sectors=1)] == [5]  # the next poll tries again
    assert sim.store.is_processed(5, sim.source.name)
    assert not [i for i in sim.store.review_items() if i.code == FlagCode.PIPELINE_ERROR]


def test_publish_outputs(make_sim, tmp_path):
    sim = make_sim()
    Pipeline(sim.store, sim.source).poll()
    assert export(sim.store, tmp_path)["catalog"] == 1
    cat = json.loads((tmp_path / "catalog.json").read_text())
    entry = cat["planets"][0]
    assert entry["planet"] == "SIM"
    assert entry["period_err_s"] > 0
    assert cat["meta"]["time_system"] == "BJD_TDB"
    assert (tmp_path / "CHANGELOG.md").read_text().startswith("# Changelog")
    assert (tmp_path / "catalog.csv").exists()


def test_catalog_only_planet_uses_prior(make_sim):
    sim = make_sim(seed=3, sectors=(12,), with_history=False)
    pipe = Pipeline(sim.store, sim.source)
    pipe.poll()
    res = pipe.last_update["SIM"]
    assert res.fit is not None
    assert res.fit.used_prior or any(f.code == FlagCode.CATALOG_INCONSISTENT for f in res.flags)


def test_update_with_too_few_timings(make_sim):
    sim = make_sim(with_history=False)
    res = Pipeline(sim.store, NullSource()).update_ephemeris("SIM", "test")
    assert res.status == Status.INSUFFICIENT_DATA
    assert sim.store.latest_ephemeris("SIM") is None


def test_poll_limits_continue_in_the_next_poll(make_sim):
    sim = make_sim()
    pipe = Pipeline(sim.store, sim.source)
    assert [r.sector for r in pipe.poll(max_sectors=1)] == [5]
    assert pipe.pending_sectors == [32, 60]
    assert pipe.poll(time_budget_s=0) == []
    assert pipe.pending_sectors == [32, 60]
    reports = pipe.poll()
    assert [r.sector for r in reports] == [32, 60]
    assert pipe.pending_sectors == []
    assert all(r.runtime_s >= r.download_s >= 0 for r in reports)


def test_parallel_downloads_give_the_same_result(make_sim):
    results = []
    for workers in (1, 8):
        sim = make_sim()
        Pipeline(sim.store, sim.source, Config(download_workers=workers)).poll()
        results.append([(m.tc, m.tc_err, m.accepted) for m in sim.store.timings("SIM", accepted_only=False)])
    assert results[0] == results[1]


def test_failed_planets_are_tried_again_up_to_a_limit(make_sim):
    sim = make_sim()

    class Broken(SyntheticSource):
        def get_lightcurve(self, planet, sector):
            raise ConnectionError("temporary archive fault")

    cfg = Config(max_sector_error_fraction=1.0)  # the sector is done, but the planet failed
    broken = Pipeline(sim.store, Broken([sim.truth]), cfg)
    broken.process_sector(5)
    assert sim.store.is_processed(5, sim.source.name)
    assert [r.retry for r in broken.retry_failed()] == [True]  # second attempt, fails again
    assert len(broken.retry_failed()) == 1  # third attempt
    assert broken.retry_failed() == []  # no more attempts. A person examines the errors.
    assert sim.store.open_pipeline_errors() == {("SIM", 5): 3}

    sim2 = make_sim()
    Pipeline(sim2.store, Broken([sim2.truth]), cfg).process_sector(5)
    reports = Pipeline(sim2.store, sim2.source, cfg).poll()
    assert [(r.sector, r.retry) for r in reports] == [(5, True), (32, False), (60, False)]
    assert sim2.store.open_pipeline_errors() == {}
