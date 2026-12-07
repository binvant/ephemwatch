import argparse
import json

import pytest

from ephemwatch.cli import build_parser, cmd_process, main
from ephemwatch.pipeline import Pipeline
from ephemwatch.sources.base import NullSource
from ephemwatch.store import Store


def test_parser_requires_a_command():
    p = build_parser()
    assert p.parse_args(["publish"]).out == "public"


def test_catalog_timings_publish_review(tmp_path, capsys):
    db = str(tmp_path / "s.db")
    cat = tmp_path / "cat.csv"
    cat.write_text(
        "name,tic,ra,dec,period,period_err,t0,t0_err,duration,depth\n"
        "A,1,10,20,3.0,1e-5,2456000.0,1e-3,0.1,0.01\n"
    )
    rows = ["planet,tc,tc_err,label,reference"]
    rows += [f"A,{2456000.0 + 3.0 * n:.6f},0.0007,BJD_TDB,paper" for n in range(0, 400, 20)]
    rows += ["Z,2456000.0,0.001,BJD_TDB,paper"]  # the command skips an unknown planet and continues
    tim = tmp_path / "t.csv"
    tim.write_text("\n".join(rows) + "\n")

    assert main(["--db", db, "load-catalog", "--csv", str(cat)]) == 0
    assert main(["--db", db, "load-catalog", "--csv", str(cat)]) == 0  # idempotent
    assert main(["--db", db, "ingest-timings", str(tim)]) == 0
    out = capsys.readouterr().out
    assert "1 new" in out
    assert "0 new" in out
    assert "for 1 of 2 planets" in out

    with Store(db) as st:
        assert Pipeline(st, NullSource()).update_ephemeris("A", "cli-test").status == "published"

    assert main(["--db", db, "publish", "--out", str(tmp_path / "pub")]) == 0
    catalog = json.loads((tmp_path / "pub" / "catalog.json").read_text())
    assert catalog["planets"][0]["planet"] == "A"
    assert main(["--db", db, "review"]) == 0


class RemoteServiceError(Exception):
    """The same class name as the astroquery error for "Request failed" from MAST."""


class ArchiveDown(NullSource):
    def __init__(self, error):
        self.error = error

    def available_sectors(self):
        raise self.error


POLL = argparse.Namespace(cmd="poll", max_sectors=None, time_budget_min=None)


def test_short_archive_outages_do_not_fail_the_poll(store):
    down = ArchiveDown(RemoteServiceError("Request failed."))
    assert [cmd_process(store, POLL, down) for _ in range(4)] == [0, 0, 0, 1]
    assert store.get_meta("archive_outages") == "4"
    assert cmd_process(store, POLL, NullSource()) == 0  # the archive is back
    assert store.get_meta("archive_outages") == "0"


def test_other_errors_still_fail_the_poll(store):
    with pytest.raises(ValueError, match="bad"):
        cmd_process(store, POLL, ArchiveDown(ValueError("bad")))
