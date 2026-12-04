import numpy as np
import pytest

from ephemwatch.ephemeris import fit_model
from ephemwatch.models import Flag, FlagCode, Planet, Severity, Shape, Status, TransitMeasurement
from ephemwatch.store import Store


def _planet(name="P1"):
    return Planet(name=name, period=3.0, t0=2456000.0, period_err=1e-5, t0_err=1e-3, duration=0.1, depth=0.01,
                  shape=Shape(0.1, 9.0, 88.0))  # fmt: skip


def _fit():
    n = np.arange(10.0)
    return fit_model(n, 2456000.0 + 3.0 * n, np.full(10, 1e-3), 1)


def test_planet_roundtrip_and_require():
    with Store() as st:
        st.upsert_planet(_planet())
        p = st.require_planet("P1")
        assert p.shape == Shape(0.1, 9.0, 88.0)
        assert st.get_planet("nope") is None
        with pytest.raises(KeyError):
            st.require_planet("nope")


def test_timings_dedupe_and_sector_replace(store):
    st = store
    m = TransitMeasurement(planet="P1", tc=2456003.0, tc_err=1e-3, source="literature", reference="r1")
    st.add_timings([m, m])  # same reference + same time -> one row
    assert len(st.timings("P1")) == 1
    a = TransitMeasurement(planet="P1", tc=2456006.0, tc_err=1e-3, source="TESS-SPOC", sector=4)
    b = TransitMeasurement(
        planet="P1", tc=2456009.0, tc_err=1e-3, source="TESS-SPOC", sector=4, accepted=False
    )
    st.replace_sector_timings("P1", "TESS-SPOC", 4, [a, b])
    st.replace_sector_timings("P1", "TESS-SPOC", 4, [a, b])
    assert len(st.timings("P1", accepted_only=False)) == 3
    assert len(st.timings("P1")) == 2


def test_ephemeris_versions_and_status(store):
    st = store
    flags = [Flag(FlagCode.EXCESS_SCATTER, Severity.INFO, "x")]
    st.add_ephemeris("P1", _fit(), flags, Status.PUBLISHED, "t1")
    st.add_ephemeris("P1", _fit(), [], Status.HELD, "t2")
    pub = st.latest_ephemeris("P1")
    held = st.latest_ephemeris("P1", Status.HELD)
    assert pub is not None
    assert held is not None
    assert (pub.version, held.version) == (1, 2)
    assert pub.flag_codes == ["excess_scatter"]
    assert [r.planet for r in st.latest_published()] == ["P1"]


def test_review_queue_only_takes_review_and_block(store):
    st = store
    st.enqueue("P1", [Flag(FlagCode.EXCESS_SCATTER, Severity.INFO, "i"),
                      Flag(FlagCode.PERIOD_CHANGE, Severity.REVIEW, "r"),
                      Flag(FlagCode.PREVIOUS_JUMP, Severity.BLOCK, "b")], None)  # fmt: skip
    items = st.review_items()
    assert [i.severity for i in items] == ["review", "block"]
    st.resolve(items[0].id)
    assert [i.code for i in st.review_items()] == ["previous_jump"]
    assert len(st.review_items(include_resolved=True)) == 2


def test_processed_bookkeeping(store):
    st = store
    assert st.max_processed_sector("TESS-SPOC") is None
    st.mark_processed(7, "TESS-SPOC", 3)
    st.mark_processed(9, "TESS-SPOC", 2)
    assert st.is_processed(7, "TESS-SPOC")
    assert not st.is_processed(8, "TESS-SPOC")
    assert st.max_processed_sector("TESS-SPOC") == 9


def test_file_backed_store_persists(tmp_path):
    path = str(tmp_path / "s.db")
    with Store(path) as st:
        st.upsert_planet(_planet())
    with Store(path) as st:
        assert st.require_planet("P1").period == 3.0
