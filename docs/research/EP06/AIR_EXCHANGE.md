# Stage 5 — Sensible air exchange and internal gains

This additive module consolidates the prescribed ventilation and purely
convective internal gains used in the civilian building-energy benchmarks.
It leaves the archived equivalent-envelope contract and its 349 thermal
states unchanged. All new quantities are in SI units.

## Model

For each zone i, the fixed volume flow is V_i ACH_i / 3600 (m³/s), and
H_v,i = rho c_p V_i ACH_i / 3600 (W/K). The defaults are 1.2 kg/m³ and
1005 J/(kg K). ACH is either a scalar or a mapping of exact zone IDs.
Volume and floor area mappings must contain exactly the network zone IDs.
`floor_area_gains` returns purely convective power from floor area and a
nonnegative uniform gain intensity in W/m². It does not derive area from BIM.

With air states first, augment K by diag(H_v) on the air states. The augmented
outdoor vector adds H_v to the original vector. For distinct envelope and
ventilation outdoor temperatures, a constant source correction
H_v (T_vent - T_out) restores the intended ventilation forcing. This allows
the original hourly-held envelope temperature and interpolated ventilation
forcing to be used in the same interval. The fixed conductance factorization
is reused. This is not a time-varying airflow model.

## Physical ledger

Use `BuildingAirStep.energy` for physical accounting, not the numerical
`control.thermal` ledger or `control.gain_J`, which include the augmented
outdoor vector and the source correction. With the integrated state
I = integral T dt, the physical signed losses are:

- Envelope: O dot (I - dt T_out)
- Ground proxy: G dot (I - dt T_ground)
- Ventilation: sum_i H_v,i (I_air,i - dt T_vent)
- Internal gain: sum_i Q_gain,i dt (excludes the source correction)

The physical energy balance is storage + envelope + ground + ventilation
- heating - internal gains = residual. Negative losses indicate heat gain.
For exact integration I is analytic under constant interval forcing; for
backward Euler it uses endpoint quadrature, consistently with that solver.

## Example from the repository root

```python
import json
from pathlib import Path
from thermoscene.building_network import load_ep06_contract
from thermoscene.building_air_exchange import AirExchangeModel, floor_area_gains

p = Path('validation/energyplus/EP06_network_contract.json')
c = json.loads(p.read_text(encoding='utf-8-sig'))
net = load_ep06_contract(p)
volume = {z['id']: z['volume_m3'] for z in c['zones']}
bim = json.loads(Path('geometry/processed/FZK_BIM.json').read_text(encoding='utf-8-sig'))
area = {e['global_id']: e['properties_raw']['BaseQuantities']['NetFloorArea']
        for e in bim['elements'] if e['ifc_class'] == 'IfcSpace'}
gain = floor_area_gains(net, area, 2.)
model = AirExchangeModel(net, volume, ach=.6)
state = net.steady_state([20]*7, 0., 10.)
r = model.step(state, 3600, 0., 10., [20]*7, zone_gain_W=gain)
print(r.energy)
```

## Tests

Run `python -m pytest -q -s tests/test_building_air_exchange.py` from the
repository root. 30 tests cover distinct forcing, signed ventilation gains,
zero ventilation equivalence, capacity limits, energy conservation, invalid
inputs, BIM-area steady-state gains, archived 72-hour setback, and the full
8760-hour synthetic constant-zero-outdoor-temperature setback/gain case.
The latter initializes using a converged repeating day, which gives the same
periodic year for constant outdoor temperature. It uses the committed
`geometry/processed/FZK_internal_gains_synthetic_regression.json` and is not
a Karlsruhe weather simulation. The earlier benchmarks remain unchanged.

## Scope and limitations

Fixed dry-air properties, no moisture transport, no fan energy, no heat
recovery, no wind/pressure-dependent infiltration, no radiation split, no
solar model or occupancy inference. Heating is ideal interval-end control,
not an equipment-sizing calculation. Actual Karlsruhe annual reproduction
and integration with the full repository remain Windows verification tasks.
The earlier EnergyPlus setback failures remain unqualified. This module
is solely for civilian building sensible-energy analysis.
