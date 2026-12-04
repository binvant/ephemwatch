"""Shared fixtures: a small simulated planet with history and TESS sectors."""

from __future__ import annotations

from collections.abc import Callable, Iterator
from dataclasses import dataclass

import numpy as np
import pytest

from ephemwatch.models import Shape
from ephemwatch.sources.synthetic import SyntheticSource, Truth, history_measurements, make_history
from ephemwatch.store import Store


@dataclass
class Sim:
    truth: Truth
    store: Store
    source: SyntheticSource


@pytest.fixture
def make_sim() -> Iterator[Callable[..., Sim]]:
    """Factory for a simulated planet already loaded into an in-memory store."""
    stores: list[Store] = []

    def _make(seed: int = 1, sectors: tuple[int, ...] = (5, 32, 60), with_history: bool = True) -> Sim:
        rng = np.random.default_rng(seed)
        truth = Truth(
            name="SIM",
            period=2.2,
            t0=2456500.1,
            shape=Shape(0.12, 7.5, 87.0, 0.35, 0.25),
            ra=80.0,
            dec=-60.0,
            sectors=list(sectors),
            white_ppm=800,
            red_ppm=150,
        )
        planet, rows = make_history(truth, rng, 3)
        store = Store()
        stores.append(store)
        store.upsert_planet(planet)
        if with_history:
            store.add_timings(history_measurements(planet, rows))
        return Sim(truth, store, SyntheticSource([truth], seed=seed))

    yield _make
    for st in stores:
        st.close()


@pytest.fixture
def store() -> Iterator[Store]:
    """An empty in-memory store, closed after the test."""
    with Store() as st:
        yield st
