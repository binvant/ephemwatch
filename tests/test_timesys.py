import numpy as np
import pytest

from ephemwatch.timesys import TimeSystemError, from_bjd_tdb, parse_label, to_bjd_tdb


@pytest.mark.parametrize(
    ("label", "canonical", "assumed"),
    [
        ("BJD_TDB", "BJD_TDB", False),
        ("BJD TDB", "BJD_TDB", False),
        ("bjd-tdb", "BJD_TDB", False),
        ("BJD", "BJD_TDB", True),
        ("HJD", "HJD_UTC", True),
        ("HJD_TBD", "HJD_TDB", False),  # common typo in the literature
        ("HJD_UTC", "HJD_UTC", False),
        ("BJD_TT", "BJD_TT", False),
        ("BTJD", "BTJD_TDB", True),
    ],
)
def test_parse_label(label, canonical, assumed):
    lab = parse_label(label)
    assert lab.canonical == canonical
    assert lab.assumed is assumed


@pytest.mark.parametrize("bad", ["MJD", "BJD_HJD", "", "seconds", None])
def test_parse_label_rejects_unknown(bad):
    with pytest.raises(TimeSystemError):
        parse_label(bad)


def test_utc_offset_magnitude():
    # In 2020, TT-UTC = 69.184 s, and TDB-TT is less than 2 ms.
    b = np.array([2459000.5])
    utc = from_bjd_tdb(b, "BJD_UTC")
    assert abs((b - utc)[0] * 86400 - 69.184) < 0.01


@pytest.mark.parametrize("label", ["HJD_UTC", "BJD_UTC", "HJD_TDB", "JD_UTC", "BJD_TT", "BTJD"])
def test_roundtrip(label):
    b = np.array([2455100.25, 2457800.75, 2459900.5])
    x = from_bjd_tdb(b, label, ra=250.0, dec=40.0)
    y, _ = to_bjd_tdb(x, label, ra=250.0, dec=40.0)
    assert np.max(np.abs(y - b)) * 86400 < 1e-3


def test_hjd_needs_coordinates():
    with pytest.raises(TimeSystemError):
        to_bjd_tdb([2455000.0], "HJD_UTC")
