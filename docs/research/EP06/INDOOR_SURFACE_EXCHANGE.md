# EP06-F3A — Controlled indoor sensible surface exchange

This standalone benchmark uses the four hypothetical external walls from EP06-F2A. It is an indoor building-energy calculation, not identification of the actual construction. The frozen EP06 network and solver are not modified.

## Model

For unit area, the massless indoor interface obeys q = (T_air - T_surface)/R_i = (T_surface - T_cell)/R_half, where R_half is the first cell's half-layer resistance. Hence q = (T_air - T_cell)/(R_i + R_half). R_i denotes a prescribed effective film resistance, not a pure convection correlation. The outdoor film is fixed at 0.04 m² K/W. The numerical mesh has 16 cells per material layer.

Initial conditions are the exact discrete equilibrium at indoor/outdoor air 20/0 °C and indoor film resistance 0.13 m² K/W. Subsequent piecewise constant intervals are:

| Duration | Indoor air °C | Outdoor air °C | Indoor R (m² K/W) |
|---|---:|---:|---:|
| 6 h | 17 | 0 | 0.25 |
| 8 h | 20 | 0 | 0.08 |
| 10 h | 20 | 0 | 0.13 |

These are deliberately chosen stress-test conditions, not an actual operating schedule. Material cell temperatures are continuous across boundary changes; massless interface temperatures need not be continuous. The reported indoor energy is signed energy into the wall, not building heating demand. The 24-hour run is not periodic and ends at a different stored energy.

## Numerical verification

A symmetric modal solution integrates each interval, including exact time integrals of the cell temperatures for the same discrete system. An adaptive Radau solution of the cell ODEs augmented with two integrated boundary energies provides an independent time-integration check. The initial steady flux and indoor interface temperature are checked against the continuum series-resistance formula. Each interval checks passive temperature bounds, indoor film/conduction continuity, and the sum of boundary energies against storage change. Gates: endpoint cell temperature discrepancy < 1e-7 K, boundary energy discrepancy < 0.005 J/m², storage residual < 1e-5 J/m². These thresholds do not certify spatial convergence or physical accuracy.

## Run

From the original repository root, after F2A has produced `wall_layers.json`:

```powershell
.\.venv-ep06\Scripts\python.exe geometry/scripts/benchmark_ep06f3_surface_exchange.py --output geometry/reproducibility/ep06f3/indoor_surface_exchange.json
```

The report stores the SHA-256 of the F2A input. Existing output is not overwritten. No new dependencies are required beyond NumPy and SciPy.

## Limitations

One-dimensional constant-property sensible conduction; fixed effective films; no radiation, solar, moisture, coupled room air balance or experimentally measured properties. This is a temporal and algebraic verification of a controlled construction benchmark, not an independent whole-building validation. The 272-test qualified baseline remains unchanged.
