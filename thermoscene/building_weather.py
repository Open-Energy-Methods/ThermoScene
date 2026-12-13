"""Civilian building sensible-heat weather forcing, without weather mutation.

Non-leap, hourly EPW data in local standard time. Hour-ending records are
represented by interval starts in a nominal calendar (year 2001), not actual
observation dates. No humidity, solar or ground-temperature model is inferred.
"""
from dataclasses import dataclass
from datetime import datetime, timedelta
from pathlib import Path
from numbers import Integral, Real
import csv
import hashlib
import io
import zipfile
import numpy as np

CALENDAR = tuple(datetime(2001, 1, 1) + timedelta(hours=i) for i in range(8760))


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _sha(raw):
    return hashlib.sha256(raw).hexdigest()


@dataclass(frozen=True)
class HourlyWeather:
    dry_bulb_C: np.ndarray
    city: str
    region: str
    country: str
    source: str
    station: str
    latitude: float
    longitude: float
    utc_offset_hours: float
    elevation_m: float
    record_years: tuple
    minute_convention: int
    epw_sha256: str
    archive_sha256: str
    filename: str | None = None
    epw_member: str | None = None


def parse_epw(data: bytes, *, archive_sha256=None, filename=None, epw_member=None):
    """Strict dry-bulb parser matching EP06's supported calendar subset.

    This is not a full EPW validator: other weather fields are not screened.
    Mixed source years are permitted for typical meteorological years.
    """
    rows = list(csv.reader(io.StringIO(data.decode('utf-8-sig'))))
    _require(len(rows) == 8768, 'Expected eight headers and 8760 hourly records')
    loc = rows[0]
    _require(len(loc) >= 10 and loc[0] == 'LOCATION', 'Invalid location header')
    period = rows[7]
    _require(len(period) >= 3 and period[0] == 'DATA PERIODS' and tuple(map(int, period[1:3])) == (1, 1), 'Expected one hourly data period')
    numbers = tuple(map(float, loc[6:10]))
    _require(np.isfinite(numbers).all(), 'Invalid location metadata')
    temps = np.empty(8760); years = set(); minutes = set()
    for i, (row, t) in enumerate(zip(rows[8:], CALENDAR)):
        _require(len(row) == 35 and tuple(map(int, row[1:4])) == (t.month, t.day, t.hour+1), f'Invalid calendar or field count at record {i+1}')
        years.add(int(row[0])); minutes.add(int(row[4]))
        v = float(row[6])
        _require(np.isfinite(v) and -70 < v < 70, f'Invalid dry bulb at record {i+1}')
        temps[i] = v
    _require(minutes in ({0}, {60}), 'Mixed or invalid EPW minute convention')
    temps.flags.writeable = False
    digest = _sha(data)
    return HourlyWeather(temps, *loc[1:6], *numbers, tuple(sorted(years)), next(iter(minutes)), digest, archive_sha256 if archive_sha256 is not None else digest, filename, epw_member)


def load_weather(path, *, expected_station=None, expected_epw_sha256=None):
    """Read an EPW or ZIP with exactly one EPW, retaining raw checksums."""
    path = Path(path); raw = path.read_bytes(); member = None
    if zipfile.is_zipfile(io.BytesIO(raw)):
        with zipfile.ZipFile(io.BytesIO(raw)) as archive:
            entries = [i for i in archive.infolist() if not i.is_dir() and i.filename.lower().endswith('.epw')]
            _require(len(entries) == 1, 'Expected exactly one EPW in ZIP')
            member = entries[0].filename; data = archive.read(entries[0])
    else:
        data = raw
    w = parse_epw(data, archive_sha256=_sha(raw), filename=path.name, epw_member=member)
    _require(expected_station is None or w.station == expected_station, 'Weather station mismatch')
    _require(expected_epw_sha256 is None or w.epw_sha256 == expected_epw_sha256, 'EPW SHA-256 mismatch')
    return w


def interval_forcing(hourly_C, dt_s, *, mode, previous_C=None):
    """Return (hours, subintervals) constant temperature forcing in Celsius.

    hourly_held: EP06 envelope / original network convention.
    minute_endpoint_mean: exact arithmetic mean of minute-endpoint linearly
    interpolated samples in each subinterval (not the continuous linear mean).
    This reproduces the EP06 mapped ventilation convention for integer-minute
    subdivisions of one hour. The predecessor of the first record MUST be
    supplied explicitly (e.g. last hour of day for repeated-day warmup, last
    hour of year for annual wrap). No automatic wrap or weather correction.
    """
    a = np.asarray(hourly_C, dtype=float)
    _require(a.ndim == 1 and a.size > 0 and np.isfinite(a).all(), 'Expected finite nonempty hourly vector')
    _require(isinstance(dt_s, Integral) and not isinstance(dt_s, (bool, np.bool_)) and dt_s > 0 and 3600 % dt_s == 0, 'Expected integer timestep dividing 3600 seconds')
    sub = 3600 // dt_s
    if mode == 'hourly_held':
        _require(previous_C is None, 'Predecessor is not used in hourly-held mode')
        out = np.repeat(a[:, None], sub, axis=1)
    elif mode == 'minute_endpoint_mean':
        _require(dt_s % 60 == 0, 'Minute endpoint means require integer-minute intervals')
        _require(isinstance(previous_C, Real) and not isinstance(previous_C, (bool, np.bool_)) and np.isfinite(previous_C), 'Explicit finite first predecessor required')
        prev = np.r_[float(previous_C), a[:-1]]
        fraction = (np.arange(sub)+.5)/sub + 1/120
        out = prev[:, None] + (a-prev)[:, None]*fraction
    else:
        raise ValueError('Unknown forcing mode')
    _require(np.isfinite(out).all(), 'Nonfinite forcing result')
    out.flags.writeable = False
    return out
