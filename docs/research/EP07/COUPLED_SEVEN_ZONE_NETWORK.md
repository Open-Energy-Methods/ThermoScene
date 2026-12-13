# EP07-E3A — Controlled coupled seven-zone thermal network

Status: `PASS_controlled_seven_zone_network_not_building_validation` (development run; Windows reproduction pending). This is an integration benchmark, not an Annex 58 empirical prediction. Source: Paul Strachan and Ingo Heusler, Twin_House_1 modelling specification v6 (20 May 2014), and University of Strathclyde Annex 58 Experiment 1 dataset, DOI 10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228, CC BY 4.0 as declared by publisher. Derived geometry and materials are from EP07-B1/B2. No source measurements or observed targets are read for this benchmark.

## Reproduction

Use existing EP06 venv (NumPy, SciPy), and preserve the existing E2 and D2 scripts in the same scripts directory; E3A imports their airflow and optical functions. Use locally generated geometry, constructions, longwave manifest, and airflow manifest. On PowerShell:

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
.\.venv-ep06\Scripts\python.exe `
    geometry/scripts/benchmark_ep07e3a_network.py `
    --geometry validation/annex58/experiment1/audit/Annex58_EP07B1_geometry.json `
    --construction validation/annex58/experiment1/audit/Annex58_EP07B2_constructions.json `
    --longwave validation/annex58/experiment1/longwave/manifest.json `
    --airflow validation/annex58/experiment1/airflow/manifest.json `
    --output validation/annex58/experiment1/audit/Annex58_EP07E3A_network.json
```

The reference JSON contains development results, source hashes, room order, surface identities, thermal elements, endpoint temperatures and energy terms. Local manifests may differ in byte-level hashes across operating systems; local input lineage must match. No production solver modifications.

## Formulation

Seven air capacitances and 44 finite-volume solid elements, including 11 shared partition solids, six sealed-door material components and 14 horizontal assemblies. Each partition stores energy once, with two independently solved surface temperatures. Fifteen massless effective cores represent the seven window glass/frame pairs and the entrance glass insert. There are 123 material or junction surface temperatures, 87 room-side radiative patches (including six aperture sides), and 170 cells per unit of layer resolution. A 16-cell-per-layer mesh has 2,720 material cells plus seven air states and five energy counters. Junction residual patches are massless adiabatic surfaces (no independent fabric storage or conductive bridge). Geometry allocation is an explicit candidate, not an as-built resolution of B1/B2 discrepancies.

A gross face's view factor to another face is distributed among receiving patches in proportion to receiving area. This preserves reciprocity and closure but ignores exact patch locations. Each open doorway is a paired zero-thickness transparent longwave aperture; outgoing radiosity on either side equals irradiation of the opposite side. Global radiosity solves include multiple diffuse reflections. The nonuniform-temperature direct radiosity comparison and aperture-pair balance check exercise cross-room radiation. Each surface solves the algebraic conduction, convection and radiation balance; convection coefficients contain no added radiative film. A sparse implicit transient solver uses a differentiated surface-balance Jacobian with numerical seven-zone airflow derivatives. E2 directed mechanical airflow, makeup/exfiltration allocation, doorway exchange and physical duct transfer are reused; corrected measured duct replay is not applied. The energy ledger includes raw supply/exhaust/makeup plus cellar-to-duct heat, and excludes internal exchanges. Exterior shortwave absorption and transmitted shortwave are separate from reflection and optical rounding residual; no SHGC added.

## Controlled forcing (not measured)

| Duration | Outdoor °C | Raw supply °C | Heater W | South SW W/m² | West SW W/m² | LW W/m² | Supply/exhaust m³/h |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2 h | 5 | 15 | 0 | 0 | 0 | 310 | 118/120 |
| 3 h | 10 | 12 | 750 | 300 | 90 | 350 | 122/120 |
| 3 h | 5 | 18 | 0 | 0 | 0 | 310 | 120/120 |

Cellar 12 °C, attic 15 °C, all dynamic states initially 20 °C. All heater power enters living room (70% convection, 30% distributed absorbed radiation). NFRC optics, fixed 45° beam, area-weighted absorbed indoor transmission (no reflections/escape). Exterior vertical convection 12, interior vertical 3, interior horizontal 2, attic/cellar 3 W/m²K. No attic/cellar exterior LW. E2 hypothetical duct conductances 1 and 6 W/K; Cd 0.65. Open blinds baseline; fixed closed south sensitivity includes lumped external blind absorption and cavity resistance 0.2 m²K/W, with no explicit blind/pane storage. Open frame absorptance 0.6 is assumed; covered frame uses blind absorptance 0.32. Effective window core resistance inferred from component U values minus reference film resistances 0.04 and 0.13 m²K/W, with explicit convection and radiation at interfaces; glass edge included once in glass core. Entrance glazing U=1.1 W/m²K is an unverified assumption; solar transmission through entrance omitted.

## Acceptance and development results

Seven transient runs: BDF 1/2/4/8/16 cells per layer open, Radau 2 open, BDF 16 closed. Every accepted time step checked for cumulative energy closure (0.1 J tolerance); maximum 0.002553 J. Maximum surface residual 2.000e-8 W (limit 1e-6 W); global interior radiation residual 3.641e-11 W (limit 1e-6 W); instantaneous combined energy discrepancy 1.564e-7 W (limit 1e-5 W). Nonuniform direct radiosity comparison 4.263e-12 W. Open-case BDF/Radau endpoint differences 1.557e-7 K (air), 5.261e-7 K (surfaces), 1.466e-7 kWh (storage), each below 1e-4 in its units. Open adjacent spatial differences decrease monotonically; 8→16 maximum 0.010703 K air, 0.018539 K surface (both below 0.02 K). This is self-convergence, not a continuum error bound; closed sensitivity has not independently undergone mesh qualification. The tolerances are chosen numerical acceptance gates, not empirical accuracy requirements.

## Outstanding for E3B/F

Candidate west area midpoint, under-type-3 area set to half the remaining opaque south living face, housings retained in opaque area, sealed-door composition scaled to plan opening, junction patches adiabatic. No thermal bridge conductance, no independent N2 height, no pressure-driven infiltration or humidity, no detailed window reveal/housing allocation, no verified entrance glazing U. Area-proportional view factors, simplified indoor shortwave absorption, constant convection and steady duct/blind cores are not validated physical correlations. Actual experiment requires time-aligned weather and radiation, phase-specific blinds and heater control, initialization, observation exclusion, quality flags, independent duct/replay choice, thermal bridge sensitivities, and temporal/spatial qualification under measured forcing. Do not equate this controlled model's blind difference with heating savings. Runtime for 984 hours and production integration remain untested. EP07-F must report prediction errors before empirical claims.
