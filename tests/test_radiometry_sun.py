import numpy as np
import pytest
from datetime import datetime, timezone

from thermoscene.radiometry import (Band, DEFAULT_BAND, SIGMA, blackbody_fraction, sensor_radiance,
                                    apparent_temperature, emissivity_from_reading)
from thermoscene.sun import solar_position, sun_vector, air_mass, clear_sky, swinbank_sky_temperature


def test_stefan_boltzmann_constant_matches_codata():
    assert SIGMA == pytest.approx(5.670374419e-8, rel=1e-9)


@pytest.mark.parametrize("T", [230.0, 273.15, 300.0, 350.0, 600.0, 1000.0])
def test_band_quadrature_equals_exact_series(T):
    lo, hi = DEFAULT_BAND.lam_lo, DEFAULT_BAND.lam_hi
    exact = (blackbody_fraction(hi * T) - blackbody_fraction(lo * T)) * SIGMA * T ** 4 / np.pi
    assert DEFAULT_BAND.radiance(T) == pytest.approx(exact, rel=1e-12)


def test_whole_spectrum_recovers_stefan_boltzmann():
    wide = Band(0.2e-6, 1000e-6, n=3000)
    T = 300.0
    tails = blackbody_fraction(0.2e-6 * T) + 1 - blackbody_fraction(1000e-6 * T)
    assert wide.radiance(T) == pytest.approx((1 - tails) * SIGMA * T ** 4 / np.pi, rel=1e-10)


def test_inversion_and_fast_table():
    T = np.linspace(200, 900, 57)
    assert np.max(np.abs(DEFAULT_BAND.temperature(DEFAULT_BAND.radiance(T)) - T)) < 1e-9
    assert np.max(np.abs(DEFAULT_BAND.radiance_fast(T) / DEFAULT_BAND.radiance(T) - 1)) < 2e-5


def test_measurement_equation_round_trip():
    L = sensor_radiance(333.15, 0.08, 255.0, tau=0.9, T_atm=290.0)
    assert apparent_temperature(L, 0.08, 255.0, 0.9, 290.0) == pytest.approx(333.15, abs=1e-9)
    # a camera left at eps = 0.95 reads a hot low-emissivity surface far too cold
    assert apparent_temperature(L, 0.95, 293.15, 0.9, 290.0) < 280.0


def test_emissivity_recovered_from_a_reading():
    for eps in (0.05, 0.3, 0.9):
        T_app = apparent_temperature(sensor_radiance(330.0, eps, 296.0), 0.95, 293.0)
        assert emissivity_from_reading(T_app, 0.95, 293.0, 330.0, 296.0) == pytest.approx(eps, abs=1e-10)


def test_sun_position_against_nrel_spa():
    pvlib = pytest.importorskip("pvlib")
    import pandas as pd
    worst = 0.0
    for lat, lon in [(60.17, 24.94), (59.33, 18.07), (8.5, 76.95), (-33.9, 18.4), (69.6, 18.9)]:
        times = pd.date_range("2026-01-01", "2026-12-31 23:00", freq="53h", tz="UTC")
        ref = pvlib.solarposition.get_solarposition(times, lat, lon, method="nrel_numpy")
        for t, (_, r) in zip(times, ref.iterrows()):
            if r["elevation"] <= 0:
                continue
            z, a = solar_position(t.to_pydatetime(), lat, lon)
            c = sun_vector(z, a) @ sun_vector(r["zenith"], r["azimuth"])
            worst = max(worst, np.degrees(np.arccos(min(1.0, c))))
    assert worst < 0.03


def test_sun_at_equinox_noon_and_air_mass():
    z, _ = solar_position(datetime(2026, 3, 20, 12, 7, tzinfo=timezone.utc), 0.0, 0.0)
    assert z < 1.0
    pvlib = pytest.importorskip("pvlib")
    for zen in (0.0, 30.0, 60.0, 80.0, 89.0):
        assert air_mass(zen) == pytest.approx(pvlib.atmosphere.get_relative_airmass(zen, "kastenyoung1989"), rel=1e-12)


def test_clear_sky_and_sky_temperature():
    dni, dhi, ghi = clear_sky(0.0)
    assert dni == pytest.approx(1353 * 0.7 ** (air_mass(0.0) ** 0.678))
    assert ghi == pytest.approx(1.1 * dni)
    assert clear_sky(95.0) == (0.0, 0.0, 0.0)
    assert swinbank_sky_temperature(293.15) == pytest.approx(0.0552 * 293.15 ** 1.5)
