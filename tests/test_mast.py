"""Sector discovery in MastSource, with a fake archive (no network)."""

import pytest

from ephemwatch.sources.mast import MastSource, estimate_latest_sector

JD_2026_12_04 = 2461378.5


def fake_source(monkeypatch, have, **kw):
    calls = []

    def has_data(sector):
        calls.append(sector)
        return sector in have

    src = MastSource(now_jd=JD_2026_12_04, **kw)
    monkeypatch.setattr(src, "_sector_has_data", has_data)
    return src, calls


def test_estimate_latest_sector():
    assert estimate_latest_sector(JD_2026_12_04) == 109
    assert estimate_latest_sector(2458324.5) == 1


@pytest.mark.parametrize(
    ("have", "latest", "max_calls"),
    [
        (set(range(1, 110)), 109, 6),  # the estimate is correct
        (set(range(1, 100)), 99, 15),  # the estimate is too high
        (set(range(1, 116)), 115, 12),  # the archive is ahead of the estimate
        (set(range(1, 110)) - {109}, 108, 8),  # the estimate is in a gap
        (set(range(1, 110)) - {105, 106}, 109, 6),  # a gap below the estimate
    ],
)
def test_discovery_uses_few_queries(monkeypatch, have, latest, max_calls):
    src, calls = fake_source(monkeypatch, have)
    assert src.available_sectors() == list(range(1, latest + 1))
    assert len(calls) <= max_calls


def test_known_max_starts_the_search(monkeypatch):
    src, calls = fake_source(monkeypatch, set(range(1, 111)), known_max=108)
    assert src.available_sectors()[-1] == 110
    assert calls[0] == 109


def test_no_data(monkeypatch):
    src, _ = fake_source(monkeypatch, set())
    assert src.available_sectors() == []
