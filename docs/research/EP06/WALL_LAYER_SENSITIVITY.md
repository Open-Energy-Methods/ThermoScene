# EP06-F2A — Hypothetical external wall layer sensitivity

Scope: ordinary residential heating-demand modelling. This is a unit-area planar wall experiment, not identification of the actual FZK-Haus wall. The EP06 qualified network is not modified.

## Input and assumptions

The F1 audit supplies 300 mm thickness, declared U = 0.4 W/(m² K), and combined illustrative film resistance 0.17 m² K/W. Split films are 0.13 indoors and 0.04 outdoors. Cast lightweight and low-density concrete property sets are taken from the existing FZK material register. The extra scenario-only mineral fibre slab property set is from IES VE 2026, Table 6, row Mineral Fibre Slab: k = 0.035 W/(m K), cp = 1000 J/(kg K), rho = 30 kg/m³.

Source: https://help.iesve.com/ve2026/table_6_thermal_conductivity__specific_heat_capacity_and_density.htm

The insulation thickness is solved from series resistance with total thickness fixed. This is an inverse construction hypothesis, not a measured assembly or construction recommendation. Compare two permutations of identical layers and two homogeneous references. The fit ignores finishes, fasteners, structural requirements and thermal bridges.

## Verification

The existing `benchmark_building_slab_fvm.py` cell-centred discretization provides capacities and conductances. The independent continuum frequency-domain reference uses each layer's exact transfer matrix for the linear conduction equation and lumped boundary resistance matrices. For an indoor temperature perturbation of 1 K amplitude at a period of 24 h and fixed outdoor temperature, the complex indoor heat-flux admittance describes sensible heating-load response. Positive phase means heat flux leads the prescribed indoor temperature in the exp(i omega t) convention. No warmup approximation is needed for this steady-periodic benchmark. It is not a prediction of morning thermostat recovery or peak equipment demand.

Four meshes (8,16,32,64 cells per layer) are evaluated. The acceptance gates require steady flux uniformity below 1e-8 W/m², U error below 1e-9 W/(m² K), harmonic balance residual below 1e-8 W/m², finest complex admittance error below 0.01 W/(m² K) and spatial convergence order between 1.8 and 2.2 at each refinement. Both matched assemblies must meet thickness and U to 1e-12 absolute and agree in areal heat capacity to 1e-9 J/(m² K).

## Execute

From the original repository root after F1:

```powershell
.\.venv-ep06\Scripts\python.exe geometry/scripts/benchmark_ep06f2_wall_layers.py --output geometry/reproducibility/ep06f2/wall_layers.json
```

The F1 audit and candidate register must be present. The material register hash is checked against F1. The output path must not already exist. The script uses NumPy and the existing slab benchmark; no EnergyPlus rerun or changes to the qualified software are needed.

## Limitations

Only external wall sensitivity is studied here. Indoor and outdoor films remain constant combined resistances; no solar, moisture, air leakage or explicit surface energy balance is included. No scenario has been physically validated, no actual material layers are inferred as fact, and the original EnergyPlus qualification results remain unchanged.
