# EP06-F3B — Coupled indoor air and fabric energy balance

## Scope
This is a hypothetical single-room sensible heat balance, not a reconstruction or validation of a real FZK-Haus room. It consumes the F2A wall hypotheses and reuses the F3A finite-volume assembly. No changes are made to the qualified whole-building solver.

## Controlled inputs
One 20 m² wall, 50 m³ of well-mixed air, density 1.2 kg/m³, specific heat 1005 J/(kg K), 0.6 ACH, 0°C prescribed outside temperature. Air capacitance is 60,300 J/K and ventilation conductance is 10.05 W/K. Fixed effective inside/outside resistances are 0.13/0.04 m² K/W. Initial room temperature is 20°C with a steady wall temperature profile and corresponding equilibrium heating. The heater subsequently supplies 0 W for six hours, 500 W for eight hours, and 200 W for ten hours (6 kWh total). These powers are sensitivity inputs, not equipment selections or thermostat outputs.

## Equations and verification
With q defined positive from air into the fabric, the room balance is C_air dT_air/dt = P - H_vent(T_air - T_out) - q. Each material control volume uses the divergence of its two conductive fluxes. The combined balance cancels q: change in room-plus-fabric storage equals heating minus ventilation and envelope losses. All capacities are scaled by wall area except the room-air capacity. The surface interface is algebraic; it is not the first cell centre.

The exact interval integration uses the symmetric capacity-scaled eigensystem and analytical integrated temperatures. Independent Radau integration evaluates a direct flux-divergence RHS rather than the assembled matrix. The reference solves the same discrete spatial problem and is not independent continuum or experimental validation. The equilibrium check uses the series-resistance U-value. The air, fabric and combined balance gates are each 1e-4 J per interval. Radau temperature and energy tolerances are 1e-7 K and 0.02 J. Meshes with 16, 32 and 64 cells per layer are evaluated; the 32-to-64 maximum air endpoint difference must be below 0.02 K and smaller than the 16-to-32 difference. These mesh differences are not rigorous continuum error bounds.

## Reproduction
From the repository root, after running F2A:

```powershell
.\.venv-ep06\Scripts\python.exe geometry/scripts/benchmark_ep06f3_coupled_air.py --output geometry/reproducibility/ep06f3/coupled_air.json
```

The output refuses to overwrite an existing report. Use a new filename to rerun. The report records the wall-report SHA-256, all interval energy components, separate conservation residuals, room endpoints and mesh differences. Expected status: `PASS_hypothetical_coupled_room_benchmark_not_building_validation`.

## Limitations
This intentionally incomplete room excludes other envelope paths, adjacent rooms, gains, moisture and radiative exchange. No actual room geometry or construction is asserted. The prescribed heat input is the same in all cases; differing temperatures do not establish energy savings or comfort equivalence. There is no equipment-sizing conclusion. Historical EnergyPlus acceptance decisions remain unchanged.
