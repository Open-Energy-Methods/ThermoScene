# EP06-F2B — Internal partition thermal sensitivity

Scope: civilian residential indoor sensible heat exchange. The qualified EP06 baseline is untouched. The F1 audit identifies seven internal wall paths, 53.01345 m² in total, a declared thickness of 0.24 m and U-value of 1.5 W/(m² K). The two illustrative combined surface resistances are each 0.13 m² K/W. These are assumptions, not measurements.

## Method

Use the existing material register and cell-centered slab FVM. Compare three homogeneous reference candidates, a homogeneous effective conductivity fitted to U (using cast lightweight concrete capacity), and two reversed hypothetical cast/reinforced concrete laminates. The laminate thicknesses solve the resistance equation at fixed total thickness. This is a mathematical sensitivity hypothesis, not a structural design or identified IFC construction. Room A and B are arbitrary side labels.

Use exp(i omega t) with a 24 h period. Both boundary heat fluxes are positive into the partition. The independent continuum transfer matrix maps [T_A, q_A] to [T_B, -q_B]; for determinant one, the corresponding two-port admittance is [[-M00,1],[1,-M11]]/M01. The FVM reference is Y = D - B.T @ solve(K + i omega C, B). The steady matrix is U [[1,-1],[-1,1]]. Test each boundary separately and derive common-mode [1,1] and differential [0.5,-0.5] responses. Each amplitude is in W/m² for the specified K phasors. Nonzero common-mode response is energy storage, not steady inter-room transmission. Off-diagonal magnitude is a dynamic coupling indicator, not total heat lost from the driven room. No whole-building load extrapolation is made.

## Acceptance

For each of six cases, use 8, 16, 32, 64 cells per layer. Require steady matrix error <1e-9 W/(m² K), harmonic balance residual <1e-8 W/m², reciprocity error <1e-9 W/(m² K), finest complex matrix error <0.01 W/(m² K), and spatial order between 1.8 and 2.2. Check continuum reciprocity/passivity, matched U to 1e-12, and reversal symmetry to 1e-10. No thresholds are adapted after execution.

## Reproduction

Run from the original repository root after F1 and F2A are installed and F1 has passed:

```powershell
.\.venv-ep06\Scripts\python.exe geometry/scripts/benchmark_ep06f2_internal_partitions.py --output geometry/reproducibility/ep06f2/internal_partitions.json
```

The script checks the material-register hash against the F1 audit. Output is exclusive-create to preserve earlier evidence. No new dependencies or solver modifications. Expected status: `PASS_hypothetical_partition_benchmark_not_building_validation`.

## Interpretation and limitations

The three U-matched hypotheses are not physically identified. Reversing the laminate swaps the diagonal admittances but leaves the reciprocal cross-coupling unchanged. The fitted conductivity is not a measured material property. The study does not validate construction, room air dynamics, finishes, structural viability, moisture, thermal bridges, radiation or annual heating demand. Existing EnergyPlus qualification results remain unchanged.
