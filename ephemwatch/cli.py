"""Command-line entry point.

ephemwatch --db state.db load-catalog --exoplanet-archive
ephemwatch --db state.db ingest-timings timings.csv
ephemwatch --db state.db poll                # process all new TESS sectors
ephemwatch --db state.db process-sector 92
ephemwatch --db state.db publish --out public/
ephemwatch --db state.db review [--resolve ID]
"""

from __future__ import annotations

import argparse
import json
import logging
from collections.abc import Callable, Sequence
from dataclasses import asdict

from .config import Config
from .pipeline import Pipeline
from .publish import export
from .sources.catalog import fetch_exoplanet_archive, load_ivshina_winn_targets, load_planet_csv
from .sources.mast import MastSource, is_transient
from .sources.published import normalise_timings, read_timings_csv
from .store import Store

log = logging.getLogger("ephemwatch.cli")


def cmd_load_catalog(store: Store, args: argparse.Namespace) -> int:
    if args.csv:
        planets = load_planet_csv(args.csv)
    elif args.ivshina_winn:
        planets = load_ivshina_winn_targets(args.ivshina_winn)
    else:
        planets = fetch_exoplanet_archive()
    added = 0
    for pl in planets:
        if store.get_planet(pl.name) is None:  # do not overwrite a shape that the pipeline refined
            store.upsert_planet(pl)
            added += 1
    print(f"catalog: {len(planets)} planets read, {added} new")
    return 0


def cmd_ingest_timings(store: Store, args: argparse.Namespace) -> int:
    by_planet = read_timings_csv(args.csv)
    n = 0
    for name, rows in by_planet.items():
        pl = store.get_planet(name)
        if pl is None:
            log.warning("skipped %s: it is not in the catalog", name)
            continue
        store.add_timings(normalise_timings(pl, rows))
        n += 1
    print(f"ingested timings for {n} of {len(by_planet)} planets")
    return 0


def cmd_process(store: Store, args: argparse.Namespace, source: MastSource | None = None) -> int:
    source = source or MastSource(known_max=store.max_processed_sector(MastSource.name))
    cfg = Config()
    pipe = Pipeline(store, source, cfg)
    try:
        if args.cmd == "poll":
            budget = args.time_budget_min * 60 if args.time_budget_min is not None else None
            reports = pipe.poll(max_sectors=args.max_sectors, time_budget_s=budget)
        else:
            reports = [pipe.process_sector(args.sector)]
    except Exception as ex:
        if not is_transient(ex):
            raise
        # The archive is not available. The sectors that are done stay done, and the
        # next poll continues. Only a long outage fails the command.
        outages = int(store.get_meta("archive_outages", "0")) + 1
        store.set_meta("archive_outages", str(outages))
        log.warning(
            "the archive is not available (%s: %s). Outage %d in sequence.", type(ex).__name__, ex, outages
        )
        return 1 if outages >= cfg.max_archive_outages else 0
    store.set_meta("archive_outages", "0")
    print(json.dumps([asdict(r) for r in reports], indent=1))
    if pipe.pending_sectors:
        print(f"{len(pipe.pending_sectors)} sectors are left for the next poll")
    errors = sum(r.errors for r in reports)
    if errors:
        print(f"{errors} planet errors. They are in the review queue, and the next poll tries them again.")
    # Planet errors do not fail the command. A sector that stays open is a fault for a person.
    return 1 if any(not r.complete for r in reports) else 0


def cmd_publish(store: Store, args: argparse.Namespace) -> int:
    print(json.dumps(export(store, args.out)))
    return 0


def cmd_review(store: Store, args: argparse.Namespace) -> int:
    if args.resolve:
        store.resolve(args.resolve)
    for it in store.review_items():
        print(f"[{it.id}] {it.severity:6s} {it.planet:16s} {it.code}: {it.message}")
    return 0


COMMANDS: dict[str, Callable[[Store, argparse.Namespace], int]] = {
    "load-catalog": cmd_load_catalog,
    "ingest-timings": cmd_ingest_timings,
    "poll": cmd_process,
    "process-sector": cmd_process,
    "publish": cmd_publish,
    "review": cmd_review,
}


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="ephemwatch", description=__doc__.split("\n\n")[0])
    ap.add_argument("--db", default="ephemwatch.db", help="SQLite state file")
    ap.add_argument("-v", "--verbose", action="store_true")
    sub = ap.add_subparsers(dest="cmd", required=True)

    c = sub.add_parser("load-catalog", help="add planets to the catalog")
    g = c.add_mutually_exclusive_group(required=True)
    g.add_argument("--csv", help="planet CSV in the generic format")
    g.add_argument("--ivshina-winn", help="Ivshina & Winn (2022) target list CSV")
    g.add_argument(
        "--exoplanet-archive",
        action="store_true",
        help="download the planets from the NASA Exoplanet Archive",
    )

    t = sub.add_parser(
        "ingest-timings", help="add published transit times (planet,tc,tc_err,label,reference)"
    )
    t.add_argument("csv")

    q = sub.add_parser("poll", help="process all new TESS sectors from MAST")
    q.add_argument("--max-sectors", type=int, default=None, help="do not process more sectors than this")
    q.add_argument(
        "--time-budget-min", type=float, default=None, help="do not start a new sector after these minutes"
    )
    s = sub.add_parser("process-sector", help="process one TESS sector, also if it was processed before")
    s.add_argument("sector", type=int)

    p = sub.add_parser("publish", help="write the catalog, the changelog and the review queue")
    p.add_argument("--out", default="public")

    r = sub.add_parser("review", help="show the review queue and resolve items")
    r.add_argument("--resolve", type=int, metavar="ID")
    return ap


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING, format="%(levelname)s %(name)s: %(message)s"
    )
    with Store(args.db) as store:
        return COMMANDS[args.cmd](store, args)


if __name__ == "__main__":
    raise SystemExit(main())
