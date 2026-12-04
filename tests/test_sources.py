import numpy as np
from astropy.io import fits

from ephemwatch.models import Planet
from ephemwatch.sources.catalog import load_ivshina_winn_targets, load_planet_csv, parse_exoplanet_archive
from ephemwatch.sources.local import LocalSource, read_fits_lightcurve
from ephemwatch.sources.published import normalise_timings, read_timings_csv
from ephemwatch.timesys import BTJD_OFFSET

PLANET = Planet(name="P", period=3.0, t0=2456000.0, period_err=1e-5, t0_err=1e-3, duration=0.1, depth=0.01,
                ra=120.0, dec=-30.0)  # fmt: skip


def test_normalise_timings_converts_and_rejects():
    rows = [
        (2456003.0, 1e-3, "BJD_TDB", "a"),
        (2456006.0, 1e-3, "HJD_UTC", "b"),
        (2456009.0, 1e-3, "MJD", "c"),  # unknown label: the row stays, with the rejected status
        (2456012.0, 0.0, "BJD", "d"),  # no uncertainty: the row stays, with the rejected status
    ]
    ms = normalise_timings(PLANET, rows)
    assert [m.accepted for m in ms] == [True, True, False, False]
    assert ms[2].reasons[0].startswith("time_system:")
    assert ms[3].reasons == ["missing_uncertainty"]
    assert ms[3].metrics["time_scale_assumed"] == 1.0
    assert (
        abs(ms[1].tc - 2456006.0) * 86400 > 60
    )  # the HJD_UTC -> BJD_TDB conversion moved it by more than 1 min


def test_read_timings_csv(tmp_path):
    p = tmp_path / "t.csv"
    p.write_text("planet,tc,tc_err,label,reference\nP,2456003.0,0.001,BJD_TDB,x\nQ,2456004.0,0.002,HJD,\n")
    rows = read_timings_csv(p)
    assert rows["P"] == [(2456003.0, 0.001, "BJD_TDB", "x")]
    assert rows["Q"][0][3] == ""


def test_load_planet_csv_skips_incomplete_rows(tmp_path):
    p = tmp_path / "c.csv"
    p.write_text(
        "name,tic,ra,dec,period,period_err,t0,t0_err,duration,depth\n"
        "A,123,10,20,3.0,1e-5,2456000.0,1e-3,0.1,0.01\n"
        "B,,10,20,,1e-5,2456000.0,1e-3,0.1,0.01\n"
    )
    planets = load_planet_csv(p)
    assert [x.name for x in planets] == ["A"]
    assert planets[0].tic == 123


def test_ivshina_winn_negative_zero_declination(tmp_path):
    p = tmp_path / "tl.csv"
    p.write_text(
        "System,RAh,RAm,RAs,Decd,Decm,Decs,duration,depth,t0,T0err,period,Perioderr,TIC,R_b_over_R_A_squared\n"
        "X-1,1,0,0,-0,30,0,0.1,1.0,2456000.0,0.001,3.0,0.00001,42,0.01\n"
    )
    (pl,) = load_ivshina_winn_targets(p)
    assert pl.dec is not None
    assert abs(pl.dec + 0.5) < 1e-9  # "-0 30 00" is -0.5 deg, not +0.5
    assert pl.ra is not None
    assert abs(pl.ra - 15.0) < 1e-9


def test_parse_exoplanet_archive_units():
    text = (
        "pl_name,tic_id,ra,dec,pl_orbper,pl_orbpererr1,pl_tranmid,pl_tranmiderr1,pl_trandur,pl_trandep\n"
        "Foo b,TIC 99,1,2,3.5,,2459000.5,0.0005,2.4,1.2\n"
        "Bar b,,1,2,,,,,,\n"
    )
    (pl,) = parse_exoplanet_archive(text)
    assert pl.tic == 99
    assert abs(pl.duration - 0.1) < 1e-12  # hours -> days
    assert abs(pl.depth - 0.012) < 1e-12  # percent -> fraction
    assert pl.meta["errors_assumed"] is True


def test_local_fits_source(tmp_path):
    t = np.linspace(1500.0, 1510.0, 200)
    cols = [
        fits.Column(name="TIME", format="D", array=t),
        fits.Column(name="PDCSAP_FLUX", format="D", array=np.full(t.size, 100.0)),
        fits.Column(name="PDCSAP_FLUX_ERR", format="D", array=np.full(t.size, 0.1)),
        fits.Column(name="QUALITY", format="J", array=np.zeros(t.size, int)),
    ]
    hdr = fits.Header()
    hdr["SECTOR"] = 12
    path = tmp_path / "lc.fits"
    fits.HDUList([fits.PrimaryHDU(header=hdr), fits.BinTableHDU.from_columns(cols)]).writeto(path)
    lc = read_fits_lightcurve(str(path), sector=0)
    assert lc.sector == 12
    assert abs(lc.time[0] - (1500.0 + BTJD_OFFSET)) < 1e-9
    src = LocalSource({("P", 12): str(path)})
    assert src.available_sectors() == [12]
    assert src.targets_in_sector(12, [PLANET]) == [PLANET]
    assert src.get_lightcurve(PLANET, 13) is None
