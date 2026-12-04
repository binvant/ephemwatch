import json

from ephemwatch.cli import build_parser, main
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
