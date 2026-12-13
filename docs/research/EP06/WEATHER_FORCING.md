# Building weather and boundary forcing — consolidation stage 3

This additive module is for civilian sensible building-energy analysis. It does not modify the validated benchmark runners, their weather or acceptance criteria.

## Supported data and provenance

`load_weather(path, expected_station=None, expected_epw_sha256=None)` reads a plain EPW or ZIP with exactly one EPW. `parse_epw(raw_bytes)` reads EPW bytes. Both return `HourlyWeather`, including an immutable-by-convention read-only dry-bulb array, location metadata, record years, minute convention and SHA-256 provenance. The archive hash is over original input bytes; the EPW hash is over the actual weather member. Nominal calendar year 2001 is used only for indexing, not actual weather dates. Mixed source years are allowed for TMY data. The supported subset is one hourly non-leap annual period, 8760 records, 35 fields each, uniform minute field 0 or 60, and finite dry-bulb temperatures strictly between -70 and 70 C. This is not a full EPW validator: humidity, pressure, solar radiation, and all other non-dry-bulb fields are outside this module's screening scope. The previous psychrometric audit remains separate.

## Explicit forcing conventions

`interval_forcing(hourly_C, dt_s, mode=..., previous_C=...)` returns an array of shape `(hours, 3600 // dt_s)`, with constant forcing for each subinterval. Arrays can be flattened in chronological order. The timestep must be an integer divisor of 3600 seconds.

- `hourly_held`: use each hour-ending EPW value throughout that hour. No predecessor is accepted. This is the original EP06 envelope and original network convention.
- `minute_endpoint_mean`: use the arithmetic mean of minute-endpoint linearly interpolated values in each subinterval; requires integer-minute timesteps and an explicit first predecessor. For `s` subdivisions of an hour, and zero-based subinterval index `j`, the interpolation fraction is `(j + 0.5)/s + 1/120`. This reproduces the mapped EP06 ventilation convention, not a continuous-time linear forcing integral. The solver still uses constant forcing during each subinterval.

The predecessor for a repeated first-day warmup is the last record of that day; for the archived annual mapped calculation it is the final record of the year. A different initialization policy must be deliberately specified. Do not silently use the first-day predecessor in the annual simulation or vice versa.

```python
from thermoscene.building_weather import load_weather, interval_forcing
w = load_weather('geometry/weather/DEU_BW_Karlsruhe.107270_TMYx.2011-2025.zip', expected_station='107270')
a = w.dry_bulb_C
outdoor = interval_forcing(a, 900, mode='hourly_held')
ventilation_outdoor = interval_forcing(a, 900, mode='minute_endpoint_mean', previous_C=a[-1])
first_day_warmup = interval_forcing(a[:24], 900, mode='minute_endpoint_mean', previous_C=a[23])
```

Ground temperature remains an explicit scalar input to `TransientSolver.step`; this layer does not infer a ground model. Ventilation forcing is prepared here but not yet coupled to the shared solver. Thermostat and gains integration remain future stages.

## Verification

- 30 new tests, 62 tests including the existing 32 network/transient tests, passed in the development container.
- Synthetic 8760-record EPW parsed identically to `benchmark_fzk_internal_gains.parse_epw` for minute fields 0 and 60 (maximum temperature difference 0 K).
- Arithmetic means checked against explicit minute samples at 1, 2, 5, 15 and 60 minute timesteps.
- Independent comparison with both 240-record January 12 outdoor dry-bulb traces in `EP06_psychrometric_evidence.zip`: maximum absolute error 4.440892098500626e-16 K in each trace. This is a local archived-window check, not an annual EnergyPlus rerun.
- Invalid calendar, missing/nonfinite dry bulb, mixed minute convention, archive member ambiguity, checksum/station mismatch and invalid interpolation input rejection tested.

The full Karlsruhe EPW was not available in the development container. Run the new tests and annual local archive comparison before integration. No physical demand or wet-bulb validation is implied by these forcing tests.
