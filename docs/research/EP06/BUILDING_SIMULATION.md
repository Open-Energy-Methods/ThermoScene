# Unified building simulation — consolidation stage 6

The new `thermoscene.building_simulation` module orchestrates the five existing
building-energy modules without changing the original benchmark runners. It
models sensible heating of the equivalent civilian building network. It is not
a validated physical building, a continuous thermostat model or an equipment
sizing model. No radiative gains, solar, moisture, cooling, pressure-dependent
infiltration, heat recovery, or electricity/fuel consumption are included.

## Inputs and initialization

`SimulationConfig` validates a fixed interval dividing one hour, fixed ground
temperature, dry-air properties, uniform ACH, constant floor-area-proportional
convective gains and a daily heating schedule. The optional total capacity is
allocated once in proportion to air volume; spare capacity in one zone is not
reallocated. `null` means unlimited heating, zero means no heating. Input zone
volumes and floor areas are mapped by zone ID. For the CLI, floor areas are
read from the BIM export only after its SHA-256 agrees with the network contract.

The envelope always uses hourly-held dry bulb. Ventilation may instead use
minute-endpoint interpolated interval means. Periodic initialization explicitly
wraps the final hourly temperature to the first hour for interpolated ventilation.
Fixed initialization requires an explicit predecessor for interpolated forcing
(`--previous-ventilation-C`). The hourly-held convention rejects a predecessor.

Unless the library caller supplies `initial_C`, the starting state uses daytime
zone air temperatures and equilibrated fabric with `initial_outdoor_C` and
`ground_C`. Periodic initialization repeats the full forcing period (whole days)
until the maximum absolute state mismatch is at or below `closure_tolerance_K`.
Only the converged final period is returned. `max_cycles` includes the reported
period. Failure to converge raises an exception; fixed initialization is explicitly
not a periodic result even if the state happens to close. The default 6 cycles
is intended for an annual period, not a short warmup experiment.

## API

```python
from thermoscene.building_simulation import SimulationConfig, load_inputs, simulate
from thermoscene.building_weather import load_weather

net, volume, area, _ = load_inputs('validation/energyplus/EP06_network_contract.json',
                                    'geometry/processed/FZK_BIM.json')
w = load_weather('geometry/weather/DEU_BW_Karlsruhe.107270_TMYx.2011-2025.zip',
                 expected_station='107270')
cfg = SimulationConfig(night_C=17, gain_W_m2=2)
r = simulate(net, volume, w.dry_bulb_C, cfg, area_m2_by_zone=area)
print(r.summary())
```

Library results retain interval-end air temperature, target, deficit, interval
mean heating, forcing and six energy components in joules, aligned by zone ID
and interval. Initial and final full state vectors are included. Arrays are
read-only. `summary()` reports kWh totals, hourly and interval peak mean power,
zone heating totals, volume-weighted endpoint degree-hours and balance residuals.
For an 8760-hour period the monthly totals follow the nominal nonleap January-to-
December calendar. All periods start at local midnight; no daylight-saving shift.
Endpoint degree-hours are not continuous comfort metrics. Peak interval mean
power is not instantaneous equipment duty.

## CLI and actual Karlsruhe regression

Run from the repository root using the tested Windows virtual environment.
These are original-network configurations, not the finite-film mapped network.

```powershell
$py = '.\.venv-ep06\Scripts\python.exe'
$weather = 'geometry/weather/DEU_BW_Karlsruhe.107270_TMYx.2011-2025.zip'
$contract = 'validation/energyplus/EP06_network_contract.json'
$bim = 'geometry/processed/FZK_BIM.json'
$sha = '2f78dc3aa8fe41a35d618fffb22a953013bb0e04da299d855da28e2bdb541e2d'
foreach ($case in @('constant_20_ventilation','night_setback_gains')) {
    & $py -m thermoscene.building_simulation --contract $contract --bim $bim --weather $weather --expected-station 107270 --expected-epw-sha256 $sha --config "docs/research/EP06/scenarios/$case.json" --output "geometry/reproducibility/stage6/$case.json"
    if ($LASTEXITCODE -ne 0) { throw "Simulation failed: $case" }
}
```

Outputs are exclusive-create JSON files; choose a fresh output directory to
repeat the run. They contain input checksums, configuration, final-period state
vectors and summary, including monthly ledgers. Interval arrays are accessible
in Python but not yet exported by the CLI. Keep generated output local.

Legacy annual reference values (not rerun here):

| Scenario | Heating kWh | Peak hourly W |
|---|---:|---:|
| constant_20_ventilation | 19622.72155116613 | 5819.490675028521 |
| night_setback_gains | 15429.305316042257 | 9498.849816108543 |

Use a 0.001 kWh absolute energy tolerance and 0.001 W absolute peak tolerance
for this legacy reproduction. These are regression tolerances, not independent
validation thresholds. Do not change them merely to pass. Check periodic closure
<=0.001 K and inspect residuals. The same EPW hash was verified on the user's
Windows machine in stage 3; actual annual execution of this module remains pending.

## Development tests

`python -m pytest -q -s tests/test_building_simulation.py`

The 31 integration tests include configuration rejection, exact and backward
Euler analytical steady-state, fixed capacity and unmet demand, distinct weather
forcing, explicit predecessor, periodic failure detection, BIM checksum, 72-hour
archived trajectory, full synthetic annual ledger and a small end-to-end CLI
EPW simulation (including output overwrite rejection). The full repository suite
must still be checked in the target environment.
