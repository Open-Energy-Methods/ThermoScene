# Building heating control — consolidation stage 4

This additive module implements ideal sensible heating for the civilian building-energy network. It does not change any original benchmark runner or acceptance threshold.

## Formulation

For a fixed step length, the existing transient solver provides the free endpoint air temperature `free_C` and the response matrix `R` (K/W). Column j is the endpoint change resulting from 1 W of constant heat supplied to zone j with zero initial state and zero reservoir temperatures. The network is linear, so the controlled endpoint is `free_C + R @ q`.

For target vector `target_C`, solve the convex quadratic problem

```
minimize 0.5 * q.T @ R @ q - (target_C - free_C).T @ q
subject to 0 <= q <= capacity_W
```

Without a capacity vector the upper bounds are unbounded. The symmetric positive-definite response is validated. Cyclic coordinate minimization uses a projected KKT residual in kelvin, with tolerance 1e-10 K and a maximum of 5000 sweeps. Failure to converge raises an exception. At zero heat, the zone can exceed its target; at an interior positive heat load its endpoint equals the target; at a finite upper bound an unmet target is permitted. Zero capacity disables heating for that zone. A fixed per-zone capacity vector is **not** a shared total-capacity allocation algorithm.

`HeatingController` caches the response by timestep and calls the existing `TransientSolver` for both free and controlled steps. It supports exact or backward Euler integration. A separate signed prescribed sensible gain vector is optional; the returned heating and gain energies sum to the transient solver's supplied heat. Reservoir losses and storage remain in the transient solver's energy ledger. All temperatures are degrees Celsius, time seconds, power watts, and energy joules.

## Example

From the repository root:

```python
from thermoscene.building_network import load_ep06_contract
from thermoscene.building_transient import TransientSolver
from thermoscene.building_control import HeatingController, daily_heating_schedule

network = load_ep06_contract('validation/energyplus/EP06_network_contract.json')
solver = TransientSolver(network, method='exact')
controller = HeatingController(solver)
n = len(network.zone_ids)
t = network.steady_state([20.] * n, 0., 10.)
targets = daily_heating_schedule(96, 900, n)
energy_J = 0.
for target in targets:
    result = controller.step(t, 900, 0., 10., target)
    t = result.thermal.temperature_C
    energy_J += result.heating_J
print('Delivered heating kWh:', energy_J / 3.6e6)
```

The default schedule selects 17 C during intervals starting at 22:00 through 05:59, and 20 C from 06:00 through 21:59. Switches must coincide with interval boundaries. Constant heating uses equal daytime and nighttime targets. The schedule uses local standard time and does not implement daylight-saving changes. The selected target applies at the interval endpoint, not continuously throughout it.

## Verification

Run `python -m pytest -q -s tests/test_building_control.py` from the repository root. The archived regression tests require the previously committed `geometry/processed/FZK_heating_benchmark.json`, `geometry/processed/FZK_heating_capacity_benchmark.json`, and `validation/energyplus/EP06_network_contract.json`. These existing files are not included in the additive package.

The three 288-step, 15-minute FZK-Haus regressions compare all seven zone temperatures and heating powers at every interval against the archived original calculations. For regression only, fixed ventilation conductances (0.6 ACH, 1.2 kg/m3, 1005 J/kg/K) are represented by equivalent resistance-only outdoor paths. This preserves the original 349 storage states but combines ventilation and envelope loss in the outdoor ledger; it is not the final ventilation API.

| Archived case | Heating (kWh) | Max air difference (K) | Max heating difference (W) |
|---|---:|---:|---:|
| Constant 20 C | 350.267755846 | 9.9533e-11 | 5.1730e-8 |
| Night setback | 323.291796125 | 4.9194e-11 | 1.7918e-8 |
| Night setback, fixed 6 kW total split into zone caps | 316.186865125 | 2.1885e-12 | 1.1476e-9 |

Acceptance: 1e-7 K, 1e-4 W, 1e-6 kWh, and 0.01 J maximum step balance residual. All passed in the development environment. The full Windows regression suite has not yet been rerun with stage 4.

## Limitations

This is numerical consolidation, not new independent verification. EP06-C2 and EP06-D3B transient failures remain unchanged. Endpoint deficits are not continuous comfort metrics. Delivered heat is not electrical or fuel consumption. Capacity-limited energy reductions with unmet targets are not equal-service energy savings. No cooling, equipment sizing, actual thermostat dynamics, solar distribution, moisture, or ventilation-specific forcing is implemented in this module. The next stage will add separate ventilation and gain accounting.
