# EP08C — nonlinear synthetic building thermal screen

This package is an additive civilian building-energy test on the FZK-Haus IFC network. It is not a measured weather replay, empirical validation, spectral infrared model, or live Unreal integration. No EP07 or EP08B files are modified. Execute from the repository root with the EP08B default N16 network already generated:

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
.\.venv-ep06\Scripts\python.exe geometry/scripts/simulate_ep08c_fzk.py
```

The driver recompiles the candidate network from its original audited sources (including the frozen EP07 G4 reports), checks it against the saved EP08B graph, and reproduces the EP08B linear control with its original effective films and no window storage. The new configuration keeps the 52 paths and 104 surface IDs; adds 22 dynamic effective window-side nodes; keeps 432 material cells at N16, and 7 zone air states. The remaining 82 surface temperatures are algebraic. The code integrates in kelvin, converts temperature output to Celsius, and uses signed joule conservation (energy ledger stored in kWh). Each interval starts a fresh auxiliary integral but retains every physical thermal state.

## Equations and choices

Each solid chain has symmetric conductance links with half-cell boundary resistances. The ground proxy retains EP08B's effective extra reservoir resistance and outer film. All interior convection uses 3 W/(m² K); the outdoor vertical forced term uses the directional Emmel coefficient table already documented in EP07-G2B, with the same assumed additive 3 W/(m² K). The roof uses an assumed 3+4v W/(m² K), not a measured correlation. There is no effective combined convection/radiation film applied simultaneously with explicit longwave at the weather-exposed or room surfaces.

For the room-side active patches only, use the conservative gray-diffuse area-mixing surrogate F_ij=A_j/sum(A). This matrix is reciprocal and row-normalized but is **not a geometric view factor matrix** (including nonphysical self-view for planar patches). Solving its gray radiosity equations gives inward radiation q_i = A_i eps_i sigma (sum(A_j eps_j T_j^4)/sum(A_j eps_j) - T_i^4). It exactly conserves exchange over the included patches. This does not close the missing room geometry or represent directional radiation in a real room. Outdoors, use the unobstructed sky fraction (1+cos(tilt))/2 with an assumed sky 10 K below ambient; all remaining longwave view is at outdoor air temperature. Gray emissivities are assumed 0.9 opaque and 0.84 effective window; they are thermal-model parameters, not spectral measurements.

The window thermal core resistance is unchanged; two lumped boundary nodes share an assumed total effective areal capacity of 15,000 J/(m² K). They do not identify actual glass, frames, spacers, or blinds. The whole-window illustrative solar split is 0.12 exterior absorbed, 0.08 interior absorbed, 0.45 transmitted and 0.35 reflected. All transmitted power is deposited once onto non-window interior patches in proportion to area. The opaque exterior absorptance is 0.6. An idealized equinox solar vector at latitude 49.033° (local solar time), constant daytime DNI 650 and DHI 90 W/m², isotropic sky diffuse, ground albedo 0.2 and actual IFC TrueNorth and tilt give incident flux. No shade or optical-angle dependence. Solar coefficients are hypothetical. Night solar is zero.

Ventilation is balanced prescribed 0.6 ACH separately in each room; no interzone exchange, pressure leakage, heat recovery, or humidity. Heating is a hypothetical convective-only saturated proportional controller, target 20 °C, gain 5 W/(m³ K), cap 20 W/m³; no cooling. The uniform 20 °C storage initial condition is not spun up. Ground temperature is 10 °C. These are selected test conditions, not actual building operation or heating equipment sizing.

## Numerical assessment and exports

Newton solves the massless surface equations; the reduced analytic Jacobian uses implicit differentiation of that solve. BDF integrates all temperatures, seven separate energy terms and seven room-temperature integrals. A linear mode independently checks original EP08B cooling endpoints. The default 24h ten-minute screen runs N16, N32, tighter N16 tolerance and unheated N16 with the same synthetic forcing. The gates compare all sampled mean and endpoint air temperatures and all surface endpoints plus whole-run heating energy. They are project-selected numerical criteria, not experimental acceptance limits. They do not test temporal forcing resolution or wall fluxes. The unheated run is an illustrative sensitivity only, not mesh-qualified.

Output `geometry/processed/ep08c_synthetic/24h_10min/` contains four CSVs and `EP08C_FZK_10min_report.json`. The CSVs carry interval end in elapsed hours, air means and endpoints, all 104 stable surface identifiers, signed energy terms, weather inputs and closure diagnostics. Temperature values are for the preceding interval's held forcing at its endpoint. The report records hashes. Different hours or interval resolutions are written to separate directories; rerunning the same configuration replaces that configuration's outputs. The driver has no persistent checkpointing and is intended for short scenarios only.

The 12 unresolved IFC boundary records and 8.5844 m² uncovered room-solid surface remain excluded. Roof, intermediate slab and door storage remain unresolved; no thermal bridges, pressure network, geometric radiation, or measured optical properties have been transferred. Exterior nodes are thermal proxies, not verified exterior mesh faces. No actual weather or measured temperature/heat-flow data were used. A numerical pass is conditional on the selected synthetic case only.

## Boundary-graded refinement

The uniform N16→N32 screen failed (mean air 0.08579 K, air endpoint 0.09781 K, surface endpoint 1.09990 K); the tighter integration-tolerance screen passed. The worst surface is `proxy-exterior-79107` at hour 18+1/6. Do not use the uniform N16 configuration as a numerically screened surface-temperature result. `screen_ep08c_graded_mesh.py` replaces equal widths by cosine-spaced faces x_j/L=(1-cos(pi*j/n))/2. Capacity scales with width, each conductance uses the distance between adjacent midpoint centres (or the boundary and first centre); the total series resistance and material capacitance are unchanged. This improves the N16→N32 maximum surface discrepancy to 0.24489 K but still fails the unchanged 0.1 K threshold. Both failed screens remain available as development reference reports and optionally reproducible diagnostics (the CLI intentionally returns a failure code after publishing these reports).

The targeted refined script `qualify_ep08c_refined_mesh.py` tests graded N32 vs N64 and tighter N32. It writes its separate results under `geometry/processed/ep08c_refined/24h_10min/`. No prior diagnostic run is required. If the preceding graded screen was already executed, the optional `--reuse-graded32` checks the prior report lineage and CSV checksum before using its N32 result. All baseline inputs and physics remain identical. Only the heated scenario is screened in this refined driver. The scripts do not implement persistent checkpoints; they are short 24 h demonstration runs, not multi-week experimental replays.

Development result: graded N32→N64 passes (mean air 0.003817615 K, endpoint air 0.003860489 K, surface endpoint 0.064687587 K, heating relative 0.0001889450); graded N32 tighter tolerance passes (mean air 1.06706e-5 K, endpoint 2.87462e-5 K, surface 6.54476e-5 K, heating relative 2.32887e-9). Largest interval energy residual across these runs 4.113e-5 J. Graded N32 is the candidate for this particular synthetic scenario, not automatically for new weather or physical configurations. The development N32 case was reused from the verified graded16 report; the final N64 and tight32 cases were run explicitly. The three packaged development reference JSONs are historical test results from the supplied handoff, not outputs from the user's Windows machine. Their CSV checksums document the development results; the actual CSVs are regenerated by running the scripts and are not distributed in this small source package.

Recommended execution on Windows (only this driver is needed):

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
.\.venv-ep06\Scripts\python.exe geometry/scripts/qualify_ep08c_refined_mesh.py
```

Expected final status `PASS_EP08C_graded32_synthetic_screen_not_validation`; report `geometry/processed/ep08c_refined/24h_10min/EP08C_FZK_refined_10min_report.json`. Keep the 104 exported surface IDs and 7 zone IDs for the next geometry correspondence work. No surface-to-render-mesh or spectral infrared model is included.
