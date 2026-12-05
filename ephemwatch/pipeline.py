"""The event-driven orchestrator.

    poll() --> new sector? --> process_sector(s)
                                 for each catalog planet observed in s:
                                     measure_sector()    light curve -> transit times -> gates
                                     update_ephemeris()  times -> fit -> checks -> publish or hold

Each step is idempotent. If you process a sector again, the new results replace
the old results. If one planet fails, the pipeline continues with the other
planets and sends the failure to the review queue.
"""

from __future__ import annotations

import logging
import time
import traceback
from concurrent.futures import Future, ThreadPoolExecutor
from dataclasses import dataclass, field

import numpy as np

from .anomaly import (
    check_clipping,
    check_epoch_assignment,
    check_jump,
    check_period_change,
    check_periodic_ttv,
    check_scatter,
    check_source_offsets,
)
from .config import Config
from .ephemeris import EphemerisFit, Prior, assign_epochs, robust_linear_fit
from .models import Flag, FlagCode, LightCurve, Planet, Severity, Status, TransitMeasurement
from .quality import evaluate
from .shape import ShapeFit, fit_shape, shape_from_duration, t14
from .sources.base import LightCurveSource
from .store import EphemerisRecord, Store
from .transit_fit import fit_transit
from .units import SECONDS_PER_DAY

log = logging.getLogger(__name__)

LITERATURE = "literature"  # source tag of published (historical) timings


@dataclass
class UpdateResult:
    planet: str
    status: Status
    flags: list[Flag] = field(default_factory=list)
    fit: EphemerisFit | None = None
    quadratic: EphemerisFit | None = None
    ephemeris_id: int | None = None


@dataclass
class SectorReport:
    sector: int
    planets: int = 0
    published: int = 0
    held: int = 0
    errors: int = 0
    transits_accepted: int = 0
    transits_rejected: int = 0
    runtime_s: float = 0.0
    download_s: float = 0.0
    complete: bool = True
    retry: bool = False  # True if the report is for a new attempt on failed planets


@dataclass
class _Timings:
    """Accepted timings of one planet, ready for the fit."""

    times: np.ndarray
    errs: np.ndarray  # after the literature error model
    groups: np.ndarray  # source label for the offset checks
    has_history: bool  # True if there are published (pre-pipeline) timings


class Pipeline:
    def __init__(self, store: Store, source: LightCurveSource, config: Config | None = None):
        self.store = store
        self.source = source
        self.cfg = config or Config()
        #: The most recent :class:`UpdateResult` for each planet (for diagnostics).
        self.last_update: dict[str, UpdateResult] = {}
        #: Sectors that the last poll did not process because of its limits.
        self.pending_sectors: list[int] = []

    # ------------------------------------------------------------- triggers
    def poll(self, max_sectors: int | None = None, time_budget_s: float | None = None) -> list[SectorReport]:
        """Process each available sector that the pipeline did not process before.

        First, the poll tries again the planets that failed in earlier polls (see
        :meth:`retry_failed`). Then it processes the new sectors in time order. It does not
        start a new sector after ``max_sectors`` sectors, or after ``time_budget_s`` seconds.
        The next poll continues with the sectors that are left (see :attr:`pending_sectors`).
        """
        retries = self.retry_failed()
        todo = [
            s
            for s in sorted(self.source.available_sectors())
            if not self.store.is_processed(s, self.source.name)
        ]
        start = time.monotonic()
        reports: list[SectorReport] = []
        for i, s in enumerate(todo):
            if max_sectors is not None and len(reports) >= max_sectors:
                self.pending_sectors = todo[i:]
                break
            if time_budget_s is not None and time.monotonic() - start >= time_budget_s:
                self.pending_sectors = todo[i:]
                break
            reports.append(self.process_sector(s))
        else:
            self.pending_sectors = []
        if self.pending_sectors:
            log.info("%d sectors are left for the next poll", len(self.pending_sectors))
        return retries + reports

    def retry_failed(self) -> list[SectorReport]:
        """Process again each planet that failed in a sector that is processed.

        A planet and sector have no more attempts after ``cfg.max_planet_attempts``
        failures. Their errors stay in the review queue for a person.
        """
        todo: dict[int, set[str]] = {}
        for (planet, sector), n in self.store.open_pipeline_errors().items():
            if n < self.cfg.max_planet_attempts and self.store.is_processed(sector, self.source.name):
                todo.setdefault(sector, set()).add(planet)
        if todo:
            log.info("try again: %d planets in %d sectors", sum(map(len, todo.values())), len(todo))
        return [self.process_sector(s, only=names) for s, names in sorted(todo.items())]

    def process_sector(self, sector: int, only: set[str] | None = None) -> SectorReport:
        """Measure and update each catalog planet in ``sector``.

        Parallel threads download the light curves, and the fits run one by one in
        this thread. ``download_s`` in the report is the time that the fits waited
        for downloads. With ``only``, the pipeline processes only these planets, and
        it does not change the processed status of the sector.
        """
        start = time.monotonic()
        planets = self.store.list_planets()
        if only is not None:
            planets = [p for p in planets if p.name in only]
        targets = self.source.targets_in_sector(sector, planets)
        report = SectorReport(sector=sector, planets=len(targets), retry=only is not None)
        with ThreadPoolExecutor(max_workers=max(1, self.cfg.download_workers)) as pool:
            downloads = [pool.submit(self.source.get_lightcurve, p, sector) for p in targets]
            for p, download in zip(targets, downloads, strict=True):
                self._process_planet(p, sector, download, report)
        if only is not None:
            pass
        elif report.errors > self.cfg.max_sector_error_fraction * len(targets):
            report.complete = False
            log.error(
                "sector %s: %d of %d planets failed. The next poll tries again.",
                sector,
                report.errors,
                len(targets),
            )
        else:
            self.store.mark_processed(sector, self.source.name, len(targets))
        report.runtime_s = round(time.monotonic() - start, 1)
        report.download_s = round(report.download_s, 1)
        return report

    def _process_planet(
        self, p: Planet, sector: int, download: Future[LightCurve | None], report: SectorReport
    ) -> None:
        try:
            t_wait = time.monotonic()
            raw = download.result()
            report.download_s += time.monotonic() - t_wait
            if raw is not None:
                ms = self.measure_sector(p, sector, raw)
                report.transits_accepted += sum(m.accepted for m in ms)
                report.transits_rejected += sum(not m.accepted for m in ms)
            res = self.update_ephemeris(p.name, trigger=f"{self.source.name} sector {sector}")
        except Exception as ex:  # one bad planet must not stop the run. A person examines it.
            report.errors += 1
            log.exception("planet %s sector %s failed", p.name, sector)
            err = Flag(
                FlagCode.PIPELINE_ERROR,
                Severity.BLOCK,
                f"sector {sector}: {type(ex).__name__}: {ex}",
                {"sector": sector, "traceback": traceback.format_exc()[-2000:]},
            )
            self.store.enqueue(p.name, [err], None)
            return
        # A success replaces the errors of earlier attempts on this planet and sector.
        self.store.resolve_pipeline_errors(p.name, sector)
        if res.status == Status.PUBLISHED:
            report.published += 1
        elif res.status == Status.HELD:
            report.held += 1

    # ---------------------------------------------------------- measurement
    def current_prior(self, planet: Planet) -> Prior:
        """Return the latest published ephemeris. If there is none, return the catalog."""
        rec = self.store.latest_ephemeris(planet.name)
        if rec is not None:
            return rec.as_prior()
        return Prior.from_errors(planet.t0, planet.t0_err, planet.period, planet.period_err)

    def _sector_shape(
        self, planet: Planet, lc: LightCurve, tc_pred: np.ndarray, sig_pred: np.ndarray, period: float
    ) -> ShapeFit:
        shape0 = planet.shape or shape_from_duration(
            period, planet.duration, planet.depth, ld=self.cfg.fit.limb_darkening
        )
        sf = fit_shape(
            lc,
            list(zip(tc_pred, sig_pred, strict=True)),
            shape0,
            period,
            half_width_durations=self.cfg.fit.half_width_durations,
            min_snr=self.cfg.fit.min_snr_for_shape_fit,
            exptime_s=lc.exptime_s,
        )
        if sf.refit:
            planet.shape = sf.shape
            self.store.upsert_planet(planet)
        return sf

    def measure_sector(
        self, planet: Planet, sector: int, raw: LightCurve | None = None
    ) -> list[TransitMeasurement]:
        """Measure, gate and store each transit of ``planet`` in ``sector``.

        If ``raw`` is not given, the source downloads the light curve.
        """
        if raw is None:
            raw = self.source.get_lightcurve(planet, sector)
        if raw is None:
            return []
        lc = raw.clean()
        prior = self.current_prior(planet)
        P = prior.period
        n0 = int(np.ceil((lc.time.min() - prior.t0) / P))
        n1 = int(np.floor((lc.time.max() - prior.t0) / P))
        epochs = np.arange(n0, n1 + 1)
        if epochs.size == 0:
            return []
        tc_pred, sig_pred = prior.predict(epochs)
        sf = self._sector_shape(planet, lc, tc_pred, sig_pred, P)
        T14 = t14(sf.shape, P)
        out = []
        for n, tp, sp in zip(epochs, tc_pred, sig_pred, strict=True):
            # sf.dt comes from all transits in the sector, so the search for each transit
            # must cover only the offset that is left.
            fit = fit_transit(
                lc.time,
                lc.flux,
                lc.flux_err,
                tc_pred=tp + sf.dt,
                sigma_pred=min(sp, 0.5 * T14),
                shape=sf.shape,
                period=P,
                exptime_s=lc.exptime_s,
                cfg=self.cfg.fit,
            )
            if fit.error == "no_data":
                continue
            reasons = evaluate(fit, self.cfg.gates)
            out.append(
                TransitMeasurement(
                    planet=planet.name,
                    tc=fit.tc,
                    tc_err=fit.tc_err,
                    source=self.source.name,
                    reference=f"sector {sector}",
                    sector=sector,
                    label="BJD_TDB",
                    accepted=not reasons,
                    reasons=reasons,
                    metrics={**fit.metrics(), "epoch_hint": float(n)},
                )
            )
        self.store.replace_sector_timings(planet.name, self.source.name, sector, out)
        return out

    # --------------------------------------------------------------- update
    def _load_timings(self, name: str) -> _Timings:
        rows = self.store.timings(name, accepted_only=True)
        ecfg = self.cfg.ephemeris
        is_lit = np.array([r.source == LITERATURE for r in rows], dtype=bool)
        errs = np.array([r.tc_err for r in rows])
        errs = np.where(
            is_lit,
            np.hypot(ecfg.literature_error_scale * errs, ecfg.literature_error_floor_s / SECONDS_PER_DAY),
            errs,
        )
        groups = np.array([(r.reference or LITERATURE) if r.source == LITERATURE else r.source for r in rows])
        return _Timings(np.array([r.tc for r in rows]), errs, groups, bool(is_lit.any()))

    def _fit_linear(
        self, data: _Timings, epochs: np.ndarray, catalog: Prior
    ) -> tuple[EphemerisFit | None, Prior | None, list[Flag]]:
        """Do a robust linear fit.

        The catalog is a prior only if there is no published history and the data
        agree with the catalog. If there is a published history, the catalog prior adds
        the same information a second time. Return (fit, prior used, flags).
        """
        ecfg = self.cfg.ephemeris
        prior = None if data.has_history else catalog
        flags: list[Flag] = []
        n_assigned = int(np.isfinite(epochs).sum())
        if n_assigned < 2:
            return None, prior, flags
        try:
            fit = robust_linear_fit(epochs, data.times, data.errs, prior=prior, clip_sigma=ecfg.clip_sigma)
        except (ValueError, np.linalg.LinAlgError):
            return None, prior, flags
        if prior is not None and n_assigned >= 3:
            try:
                data_only = robust_linear_fit(epochs, data.times, data.errs, clip_sigma=ecfg.clip_sigma)
            except (ValueError, np.linalg.LinAlgError):
                return fit, prior, flags
            bad = check_jump(
                data_only,
                catalog,
                code=FlagCode.CATALOG_INCONSISTENT,
                severity=Severity.REVIEW,
                reference_name="catalog",
                cfg=ecfg,
            )
            if bad:
                return data_only, None, bad
        return fit, prior, flags

    def _run_checks(
        self, fit: EphemerisFit, prior: Prior | None, groups: np.ndarray, previous: EphemerisRecord | None
    ) -> tuple[list[Flag], EphemerisFit | None]:
        ecfg = self.cfg.ephemeris
        flags = check_clipping(fit, ecfg) + check_scatter(fit, ecfg)
        pc_flags, quad = check_period_change(fit, ecfg, prior)
        # If the period changes, search for periodic TTVs in the residuals of the quadratic model.
        ttv_fit = quad if pc_flags and quad is not None else fit
        flags += pc_flags + check_periodic_ttv(ttv_fit, ecfg) + check_source_offsets(fit, groups, ecfg)
        if previous is not None:
            flags += check_jump(
                fit,
                previous.as_prior(),
                code=FlagCode.PREVIOUS_JUMP,
                severity=Severity.BLOCK,
                reference_name="previous",
                cfg=ecfg,
            )
        return flags, quad

    def update_ephemeris(self, name: str, trigger: str) -> UpdateResult:
        """Refit one planet from its accepted timings, run the checks, and publish or hold the result."""
        planet = self.store.require_planet(name)
        data = self._load_timings(name)
        if data.times.size < 2:
            return UpdateResult(name, Status.INSUFFICIENT_DATA)
        catalog = Prior.from_errors(planet.t0, planet.t0_err, planet.period, planet.period_err)
        previous = self.store.latest_ephemeris(name)
        anchor = previous.as_prior() if previous is not None else catalog
        # Epoch numbers start at the catalog T0. as_prior() converts stored ephemerides
        # back to these numbers.
        epochs = assign_epochs(
            data.times, data.errs, anchor, max_frac=self.cfg.ephemeris.max_epoch_uncertainty_fraction
        )
        flags = check_epoch_assignment(epochs)
        fit, prior, fit_flags = self._fit_linear(data, epochs, catalog)
        flags += fit_flags
        if fit is None:
            flags.append(
                Flag(
                    FlagCode.INSUFFICIENT_DATA,
                    Severity.BLOCK,
                    "there are not enough usable transit times with clear epoch numbers for a fit",
                )
            )
            self.store.enqueue(name, flags, None)
            return UpdateResult(name, Status.HELD, flags)

        check_flags, quad = self._run_checks(fit, prior, data.groups, previous)
        flags += check_flags
        status = Status.HELD if any(f.severity == Severity.BLOCK for f in flags) else Status.PUBLISHED
        eph_id = self.store.add_ephemeris(name, fit, flags, status, trigger)
        self.store.enqueue(name, flags, eph_id)
        res = UpdateResult(name, status, flags, fit, quad, eph_id)
        self.last_update[name] = res
        return res
