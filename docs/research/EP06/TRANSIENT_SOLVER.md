# Building transient solver — consolidation stage 2

Scope: civilian sensible building-energy analysis with a fixed, validated
EP06-A equivalent thermal network. The original research scripts and results
remain unchanged. This module does not reconstruct missing geometry or provide
thermostat, weather, airflow, radiative or experimental models.

## Interface

```python
from thermoscene.building_network import load_ep06_contract
from thermoscene.building_transient import TransientSolver

network = load_ep06_contract('validation/energyplus/EP06_network_contract.json')
solver = TransientSolver(network, method='exact')
initial = network.steady_state([20.0]*len(network.zone_ids), 0.0, 10.0)
result = solver.step(initial, dt_s=3600, outdoor_C=0.0, ground_C=10.0)
print(result.temperature_C[:len(network.zone_ids)])
print(result.balance_residual_J)
```

Optional `zone_heat_W` is a vector in `network.zone_ids` order, with positive
values adding heat to the zone air. All forcing is held constant within each
step. Use `method='backward_euler'` for the alternative integrator. Each result
contains endpoint temperature (C), integrated temperature (C s), signed input,
outdoor and ground loss, storage change, global residual and maximum absolute
per-state residual (all J). Negative reservoir loss denotes heat gain. Backward
Euler uses endpoint quadrature; it is not exact integration.

The exact solver diagonalizes the symmetric matrix `C^(-1/2) K C^(-1/2)` once,
then reuses its modal coefficients for recurring timesteps. Stable exponential
and small-argument series expressions are used for integrated temperatures.
Both methods assume a positive-capacity, reservoir-connected passive network as
provided by `assemble_network` / `load_ep06_contract`.

## Installation and testing

Extract the three-file stage-2 ZIP at the repository root, after checking that
no same-named files would be overwritten. Stage 1 must already be installed.
Use the qualified Windows Python 3.10 virtual environment:

```powershell
.\.venv-ep06\Scripts\python.exe -m pytest -q -s tests/test_building_network_contract.py tests/test_building_transient.py
.\.venv-ep06\Scripts\python.exe -m pytest -q
```

The archived benchmark at `geometry/processed/FZK_coupled_fvm_benchmark.json`
and local `validation/energyplus/EP06_network_contract.json` are required for
regression. They are intentionally not duplicated in this ZIP.

## Local verification of this package

20 new tests and 12 stage-1 tests passed together using the archived EP06
network contract and original N16 cast-lightweight matched-U cooldown report.
Across all 73 hourly endpoints (including initialization), seven zones, the
maximum air-temperature discrepancy was 1.313e-12 K. The maximum absolute
step-level global or per-state energy residual was 5.030e-8 J. Tests include
analytic decay and integration, fixed equilibrium, variable forcing,
step subdivision, backward Euler refinement, reversed heat flow, short
intervals and rejection of ten invalid inputs.

This regression is against previous ThermoScene output, not a new independent
EnergyPlus simulation. The complete Windows test suite with stage 2 installed
has not yet been run. Heating control, annual weather, gains and ventilation
will be integrated separately. Do not use this regression to claim validation
of rapid heating recovery or actual building physical properties.
