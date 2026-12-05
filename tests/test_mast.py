"""Sector discovery in MastSource, with a fake archive (no network)."""

import pytest

from ephemwatch.sources.mast import (
    MastDownloadError,
    MastSource,
    estimate_latest_sector,
    is_transient,
    with_retries,
)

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


class FakeTimeoutError(Exception):
    """The same class name as astroquery.exceptions.TimeoutError, which is not the builtin."""


FakeTimeoutError.__name__ = "TimeoutError"


class Flaky:
    def __init__(self, faults):
        self.faults, self.calls = list(faults), 0

    def __call__(self, x):
        self.calls += 1
        if self.faults:
            raise self.faults.pop(0)
        return x * 2


def test_retries_transient_faults():
    waits = []
    fn = Flaky([ConnectionResetError("reset"), FakeTimeoutError("Timeout limit of 600 exceeded.")])
    assert with_retries(fn, 21, attempts=3, delay_s=15.0, sleep=waits.append) == 42
    assert fn.calls == 3
    assert waits == [15.0, 60.0]


def test_does_not_retry_other_errors():
    fn = Flaky([ValueError("bad data")])
    with pytest.raises(ValueError, match="bad data"):
        with_retries(fn, 1, sleep=lambda _: None)
    assert fn.calls == 1


def test_gives_up_after_the_last_attempt():
    fn = Flaky([ConnectionError("down")] * 3)
    with pytest.raises(ConnectionError):
        with_retries(fn, 1, attempts=3, sleep=lambda _: None)
    assert fn.calls == 3


def test_transient_fault_detection():
    class Response:
        status_code = 503

    class HTTPError(Exception):
        response = Response()

    chained = RuntimeError("wrapper")
    chained.__cause__ = ConnectionResetError("reset")
    assert is_transient(HTTPError("503"))
    assert is_transient(chained)
    assert is_transient(MastDownloadError("incomplete"))
    assert not is_transient(ValueError("bad data"))
    assert not is_transient(FileNotFoundError("missing file"))
