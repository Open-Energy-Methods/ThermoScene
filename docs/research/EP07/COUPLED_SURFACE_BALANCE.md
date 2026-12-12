# EP07-E1 — Controlled coupled opaque surface balance

Status: `PASS_controlled_coupled_surface_balance_not_building_validation` in the development environment. Windows reproduction pending. This is a new standalone research benchmark, not an update to the frozen solver regression baseline.

## Provenance and scope

Uses the living-room dimensions and six gross-face view factors from EP07-B1/D3 and layer properties from EP07-B2. Source: Paul Strachan and Ingo Heusler, *Empirical Whole Model Validation Modelling Specification*, Twin_House_1, version 6, 20 May 2014, IEA EBC Annex 58; University of Strathclyde dataset DOI 10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228 (CC BY 4.0 as declared by publisher). Input SHA-256 hashes and parent geometry hash relationship are recorded. The model is an artificial closed six-face opaque enclosure; it is NOT the actual living room. West, east, north and south wall assemblies are W south, E, N/S and N/S respectively; floor/ceiling use the cellar/attic assemblies. No glazing, interior openings, bridge conductance, measured forcing or inter-room flow is included. All states start at 20 C.

## Formulation

Cell-centred finite volumes, equal subdivisions within each material layer; intercell conductance is the inverse sum of neighbouring half-cell resistances, in W/K. Capacities include actual gross face area. Inner and outer material surfaces are algebraic unknowns, with no assigned heat capacity. Positive heat into material is the sum of pure convection, net radiation and applicable absorbed solar/heater energy. Solve the nonlinear interface equations by Newton iterations. Interior diffuse-gray radiosity is solved as a linear operator on surface temperatures to the fourth power, with reciprocity and closure checks on the supplied view factors. The outer vertical faces use prescribed incident LW and emitted blackbody radiation times emissivity; outer horizontal faces use convection to prescribed attic/cellar temperatures only. No combined convection-radiation films are applied. The model does not yet solve shortwave reflections in the enclosure.

Convection-only coefficients: interior wall 3, interior horizontal 2, exterior wall 12, outer horizontal 3 W/m2K, selected for this controlled test. Interior heater radiation (30%) is treated as an absorbed area-weighted surface power, with 70% to air. Air density 1.2 kg/m3, cp 1005 J/kgK; ventilation conductance 10.05 W/K to outdoor air, constant. These coefficients and schedule are hypothetical, not tuned to measurements. Exterior wall optical properties and interior emissivities are drawn from B2 (some are estimated in the original specification).

| Interval (h) | Outdoor (C) | Incident exterior LW (W/m2) | South incident SW (W/m2) | Heater (W) |
|---|---:|---:|---:|---:|
| 0–6 | 5 | 310 | 0 | 0 |
| 6–14 | 10 | 350 | 300 | 750 |
| 14–24 | 5 | 310 | 0 | 0 |

Cellar 12 C, attic 15 C throughout. Separate adaptive implicit integration for each piecewise-constant interval; endpoints evaluated on the ending interval's forcing. Integrated energy counters track heater, ventilation, outer convection, exterior LW and absorbed exterior SW. All internal exchanges cancel; whole-system stored energy change must equal the sum of signed cumulative external energy terms. No absolute heating load or empirical error claim follows.

## Reproduction

Run in the existing virtual environment (NumPy and SciPy). Use locally generated `longwave/manifest.json`, not an unrelated reference manifest. The program validates parent geometry SHA-256 equality, upstream status, face geometry, reciprocity and row closure. No experimental records are consumed.

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
.\.venv-ep06\Scripts\python.exe `
    geometry/scripts/benchmark_ep07e1_surface_balance.py `
    --geometry validation/annex58/experiment1/audit/Annex58_EP07B1_geometry.json `
    --construction validation/annex58/experiment1/audit/Annex58_EP07B2_constructions.json `
    --longwave validation/annex58/experiment1/longwave/manifest.json `
    --output validation/annex58/experiment1/audit/Annex58_EP07E1_surface_balance.json
```

## Verification

- Isothermal equilibrium with matching incident LW and zero forcing; independent series-resistance reference with explicit radiation disabled, fixed air temperature; direct radiosity equation check.
- 2, 4, 8, 16 cells per layer using BDF; Radau with 4 cells per layer as a separate time integration method on the same spatial equations. This is not an independent continuum solution.
- Interface residual <1e-6 W; enclosure LW conservation <1e-7 W; cumulative energy residual <0.1 J (all accepted time steps). BDF/Radau endpoint difference <1e-4 K and storage <1e-4 kWh. Spatial differences decrease, finest adjacent mesh endpoint difference <0.02 K for air, inner and outer temperatures. These are selected numerical tolerances, not empirical accuracy requirements or a global spatial error bound.
- Development results: 16-cell air endpoints 19.121328, 23.161752, 19.645218 C; maximum 8-to-16-cell endpoint differences air 0.009050 K, inner surfaces 0.009632 K, outer surfaces 0.002608 K; maximum integrated energy residual across cases 1.073e-4 J. Reference JSON records detailed cumulative energy and endpoint surface temperatures.

Next: qualify conservative directed air transport and flow balancing; then integrate geometry with actual shared partitions, window/blind thermal boundaries, shortwave distribution, bridge paths, and experimental inputs. Do not equate this isolated benchmark with Twin Houses model readiness.
