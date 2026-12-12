# Building performance comparison — Stage 8

Read-only analysis of two Stage 7 schema-1 annual archives. This is a
civilian equivalent-building sensible-energy comparison, not experimental
validation, equipment sizing, or a new EnergyPlus comparison. No simulation
is launched and the source archives are not modified.

## Run (Windows, repository root)

```powershell
.\.venv-ep06\Scripts\python.exe -m thermoscene.building_performance `
    --baseline 'geometry/reproducibility/stage7/constant_20_ventilation.zip' `
    --candidate 'geometry/reproducibility/stage7/night_setback_gains.zip' `
    --contract 'validation/energyplus/EP06_network_contract.json' `
    --output 'geometry/reproducibility/stage8/annual_comparison.zip'
```

Use a new output filename; existing outputs are not overwritten. The optional
contract is used only for labels, and must match the archived byte checksum.
If omitted, stable Z01, Z02, ... labels are used; full IFC IDs remain in CSV
and JSON. Python, NumPy and Matplotlib are already included in the tested
Stage 1 environment. Use the same isolated interpreter as Stage 7.

## Output

- `comparison.json`: input hashes, provenance, both configurations, changed
  settings, annual ledgers, energy comparison, peak-day index, recovery-hour
  summary, zone metrics, and analysis source hash.
- `monthly_comparison.csv`: six energy components for each month and case.
- `zone_comparison.csv`: zone ID, label, volume, annual heating, endpoint
  exceedance above 26°C, and endpoint deficit below each case's heating target.
- `monthly_heating.png`, `load_duration.png`, `zone_heating.png`,
  `zone_exceedance.png`, `zone_deficit.png`, `peak_day_heating.png`,
  `peak_day_temperatures.png`: seven static figures.
- `README.md`: scope and interpretation notes.
- `manifest.json`: byte lengths and SHA-256 digests of the eleven payloads.

## Data checks

The original verifier checks archive member inventory, CRC and payload hashes.
The new reader additionally checks row ordering and complete nominal annual
calendar, finite numeric values, positive zone volumes, zone and building
heating integrals, per-interval energy balances, monthly and annual ledgers,
summary extrema, volume-weighted endpoint indicators, and zone totals.
Comparisons require matching zone IDs/order, volumes, timesteps, network and
EPW hashes, and envelope outdoor forcing. Ventilation-forcing settings may
change; provenance and configurations are recorded. The archive's checksums
are not signatures and cannot prove authenticity or physical accuracy.

## Interpretation

A complete non-leap year beginning January 1 is required. Hours are nominal
local standard time, not observation timestamps. Loads are interval means;
load-duration curves and recovery comparisons aggregate to hourly means.
Recovery hours contain an upward candidate target transition. The worst
candidate peak day is plotted for both cases; small floating-point differences
can affect selection among tied maxima. Temperatures are interval-end samples,
not hourly averages or continuous temperature trajectories. Degree-hours are
computed from endpoint samples with interval duration weights; 26°C is a
reporting threshold, not a normative comfort criterion. Tiny target deficits
can be numerical tolerance effects. The first-zone target is labelled on the
peak-day temperature figure. The two Karlsruhe configurations differ in both
night target and internal gains; the energy difference is not an isolated
setback effect. The failed EP06-C2/D3B transient comparisons remain unchanged.

The reader buffers CSV records in memory. Hourly annual exports are the
intended use; half-hourly aggregation is tested on a small synthetic network,
not large minute-resolution archives. The optional label contract must be
byte-identical to the one used for export, including line endings.

## Tests

```powershell
.\.venv-ep06\Scripts\python.exe -m pytest -q tests/test_building_performance.py
```

The test fixtures use the seven-zone archived FZK-Haus contract and synthetic
annual forcing, plus a small analytical network. Tests verify compatible and
incompatible inputs, archive integrity and semantic consistency, calendar,
monthly/zone totals, recovery transitions, half-hourly aggregation, plotting,
and overwrite protection. No actual Karlsruhe archive or EnergyPlus runtime
is required for these tests.
