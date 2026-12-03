"""Sun position, clear-sky irradiance and sky temperature.

Sun position follows the NOAA solar-calculator equations (after Meeus). It is checked against
pvlib's implementation of NREL's Solar Position Algorithm in the tests.
Clear-sky irradiance is the simple Meinel air-mass model with diffuse = 10 % of direct, as given by
PVEducation; it is a screening model, not a measured-weather model.
"""
from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timezone

import numpy as np

from .radiometry import SIGMA


def solar_position(when: datetime, lat_deg: float, lon_deg: float):
    """Return (zenith_deg, azimuth_deg) of the sun; azimuth clockwise from north.

    Uses the equations of NOAA's solar-calculator spreadsheet (after Meeus, Astronomical
    Algorithms): Julian century, mean longitude and anomaly, equation of centre, apparent longitude,
    corrected obliquity, declination and equation of time. `when` must be timezone-aware.
    No atmospheric refraction correction (true, not apparent, zenith)."""
    t = when.astimezone(timezone.utc)
    jd = t.timestamp() / 86400.0 + 2440587.5
    jc = (jd - 2451545.0) / 36525.0
    L0 = (280.46646 + jc * (36000.76983 + jc * 0.0003032)) % 360
    M = 357.52911 + jc * (35999.05029 - 0.0001537 * jc)
    e = 0.016708634 - jc * (0.000042037 + 0.0000001267 * jc)
    Mr = np.radians(M)
    Ceq = (np.sin(Mr) * (1.914602 - jc * (0.004817 + 0.000014 * jc))
           + np.sin(2 * Mr) * (0.019993 - 0.000101 * jc) + np.sin(3 * Mr) * 0.000289)
    om = np.radians(125.04 - 1934.136 * jc)
    app_long = L0 + Ceq - 0.00569 - 0.00478 * np.sin(om)
    obliq0 = 23 + (26 + (21.448 - jc * (46.815 + jc * (0.00059 - jc * 0.001813))) / 60) / 60
    obliq = np.radians(obliq0 + 0.00256 * np.cos(om))
    decl = np.arcsin(np.sin(obliq) * np.sin(np.radians(app_long)))
    y = np.tan(obliq / 2) ** 2
    L0r = np.radians(L0)
    eqtime = 4 * np.degrees(y * np.sin(2 * L0r) - 2 * e * np.sin(Mr) + 4 * e * y * np.sin(Mr) * np.cos(2 * L0r)
                            - 0.5 * y * y * np.sin(4 * L0r) - 1.25 * e * e * np.sin(2 * Mr))   # minutes
    minutes = t.hour * 60 + t.minute + t.second / 60 + t.microsecond / 6e7
    tst = (minutes + eqtime + 4 * lon_deg) % 1440
    ha = np.radians(tst / 4 - 180)
    lat = np.radians(lat_deg)
    cosz = np.sin(lat) * np.sin(decl) + np.cos(lat) * np.cos(decl) * np.cos(ha)
    zen = np.arccos(np.clip(cosz, -1, 1))
    az = np.arctan2(np.sin(ha), np.cos(ha) * np.sin(lat) - np.tan(decl) * np.cos(lat)) + np.pi
    return float(np.degrees(zen)), float(np.degrees(az) % 360)


def sun_vector(zenith_deg, azimuth_deg):
    """Unit vector towards the sun in the scene frame (x = east, y = north, z = up)."""
    z, a = np.radians(zenith_deg), np.radians(azimuth_deg)
    return np.array([np.sin(z) * np.sin(a), np.sin(z) * np.cos(a), np.cos(z)])


def air_mass(zenith_deg):
    """Kasten & Young (1989) relative optical air mass."""
    z = np.asarray(zenith_deg, dtype=float)
    return 1.0 / (np.cos(np.radians(z)) + 0.50572 * (96.07995 - z) ** -1.6364)


def clear_sky(zenith_deg):
    """Return (DNI, DHI, GHI) in W/m2 from the Meinel model: DNI = 1353 * 0.7**(AM**0.678),
    diffuse on the horizontal = 0.1 * DNI."""
    if zenith_deg >= 90.0:
        return 0.0, 0.0, 0.0
    dni = 1353.0 * 0.7 ** (air_mass(zenith_deg) ** 0.678)
    dhi = 0.1 * dni
    ghi = dni * np.cos(np.radians(zenith_deg)) + dhi
    return float(dni), float(dhi), float(ghi)


def swinbank_sky_temperature(T_air):
    """Clear-sky effective (broadband) sky temperature, Swinbank (1963): T_sky = 0.0552 T_air**1.5."""
    return 0.0552 * np.asarray(T_air) ** 1.5


@dataclass
class Weather:
    """Boundary conditions at one instant."""
    T_air: float = 293.15          # K
    wind: float = 2.0              # m/s, free-stream wind speed
    dni: float = 0.0               # W/m2
    dhi: float = 0.0               # W/m2
    ghi: float = 0.0               # W/m2
    sun_dir: np.ndarray | None = None   # unit vector to the sun, or None at night
    T_sky: float | None = None     # broadband effective sky temperature; Swinbank if None
    T_ground_far: float | None = None   # far-field ground beyond the mesh; T_air if None
    albedo_env: float = 0.2        # diffuse reflectance assumed for surroundings (shortwave)

    def sky_T(self):
        return float(swinbank_sky_temperature(self.T_air)) if self.T_sky is None else self.T_sky

    def ground_T(self):
        return self.T_air if self.T_ground_far is None else self.T_ground_far

    def sky_longwave(self):
        return SIGMA * self.sky_T() ** 4


def clear_day_weather(when, lat, lon, T_air, wind=2.0, **kw):
    zen, az = solar_position(when, lat, lon)
    dni, dhi, ghi = clear_sky(zen)
    return Weather(T_air=T_air, wind=wind, dni=dni, dhi=dhi, ghi=ghi,
                   sun_dir=sun_vector(zen, az) if zen < 90 else None, **kw)
