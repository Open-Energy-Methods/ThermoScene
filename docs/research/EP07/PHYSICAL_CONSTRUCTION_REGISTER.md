# EP07-B2 — Annex 58 physical construction register

**Status:** `PASS_construction_register_consistency_not_solver_ready` (development execution; Windows reproduction pending).

Source: Paul Strachan and Ingo Heusler, *Empirical Whole Model Validation Modelling Specification*, Test Case Twin_House_1, v6 (20 May 2014), pp. 9–15; supplementary files in University of Strathclyde, Twin Houses Experiment 1, DOI [10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228](https://doi.org/10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228), CC BY 4.0 as declared by publisher. Source archive retained offline/untracked; this register is a transcription and derived analysis, not a republication of the original archive. Source file and consumed geometry hashes are recorded in output.

## Reproduction

Run from the repository root with Python 3.10+ (standard library only):

```powershell
.\.venv-ep06\Scripts\python.exe `
    geometry/scripts/audit_ep07b2_constructions.py `
    --archive validation/annex58/experiment1/source/Supplementary_files.zip `
    --geometry validation/annex58/experiment1/audit/Annex58_EP07B1_geometry.json `
    --output validation/annex58/experiment1/audit/Annex58_EP07B2_constructions.json
```

This is a fixed-source audit: the program checks archive identity, CRC, source checksums, B1 status and selected invariants. It uses manually transcribed Table 2 and Tables 3a/b values; it does not automatically extract those PDF tables. It independently parses the two glazing exports and the conflicting ODS entries. The JSON is not a thermal solver configuration.

## Opaque assemblies

Layers are stored from the outer boundary toward the ground-floor room, or room-to-room for symmetrical partitions. R = sum(d/k); C_A = sum(d rho cp); diagnostic U = 1/(R + R_film,1 + R_film,2). Source colour coding is retained: thickness/absorptance measured, external insulation conductivity from manufacturer, most other thermophysical properties estimated. Separate material thickness and architectural drawing gap. Do not adjust conductivity to force agreement with reported U-values.

| Assembly | Material R (m²K/W) | C_A (kJ/m²K) | Diagnostic U (W/m²K) | Published U |
|---|---:|---:|---:|---:|
| extwall_S_N | 4.844708 | 308.064 | 0.199413 | 0.20 |
| extwall_S_N_under_type3 | 4.390162 | 228.064 | 0.219290 | 0.22 |
| extwall_E | 5.052500 | 305.376 | 0.191479 | 0.19 |
| extwall_Ws | 3.416136 | 305.376 | 0.278852 | 0.28 |
| extwall_Wn | 3.638359 | 305.376 | 0.262580 | 0.26 |
| intwall_1 | 0.782218 | 264.000 | 0.959492 | — |
| int_wall_2 | 0.404575 | 139.000 | 1.504721 | — |
| ceiling | 4.005714 | 629.408 | 0.237772 | 0.233 |
| Ground (cellar slab) | 3.269306 | 664.182 | 0.277062 | 0.29 |

Diagnostic film values are explicitly analyst-selected, not independently measured or the experiment's operating boundary coefficients: outside/inside 0.04/0.13; vertical internal 0.13 each; ceiling 0.10 each; floor 0.17 each, all m²K/W. The floor and ceiling U-value differences are unresolved convention/parameter differences, not evidence that the source is wrong. In particular the supplementary bridge drawings use different temperature gradients and film conventions. Floor/ceiling couple to measured cellar/attic air, not soil or outdoors. These slabs contain thermally decoupling insulation, so total areal capacity is not the same as accessible room-side capacity.

## Mappings and opening conventions

Ten clear exterior room faces, eleven one-side shared partition records, seven floors and seven ceilings, seven windows and three sealed leaves. Open doorways have no fictitious conductive door. Sealed wood and glass are parallel components. Preserve the plan versus leaf area alternatives; the exterior entrance insert lacks an identified U-value. West insulation changes at the midpoint; the living-room window allocation across the split remains bounded, not assumed. The Type 3 under-window special brick assembly is identified but its area stays null. Housing intersections, end faces, columns and N2 height remain open. No whole-building UA is reported.

## Glazing

Specification: 4/16/4 mm double glazing, 90% argon gap, Ug=1.1, Uf=1.0, Uw=1.2 W/m²K, edge psi=0.05 W/mK. Component total H=20.637 W/K, published whole-window convention H=20.664 W/K for 17.22 m². Alternative methods, never summed. Edge psi is distinct from installation bridge psi. The text exports print Ug=1.13 and identify an inner-pane coated-face emissivity of 0.037; their gap line says Air (10%) / Ar but prints Ar: 0%, so do not derive dynamic gap properties from it.

Both Window 6.3 text exports have identical numeric optical arrays matching NFRC Table 3a, despite different filenames. EN410 Table 3b differs. Store both without choosing a spectrum: normal solar transmittance 0.512/0.543; SHGC 0.571/0.602; supplier SHGC 0.62. Directional front energy balance closes to 0.001 in both tables. Hemispherical tau + rho_front + absorption_outer + absorption_inner is 0.990/0.989, respectively; this is larger than tabulation rounding and not silently normalized. Diffuse treatment must be justified separately (e.g. conservative angular integration with documented weighting). Do not add a full SHGC term to explicitly modelled absorbed and transmitted solar energy. Roller blind absorptance 0.32; no complete blind energy balance implemented.

## Thermal bridges

The v6 specification gives thick/thin internal wall–floor psi of 0.378/0.243 W/mK; THERM_PSI_tab.ods lists 0.338/0.198. At provisional B1 lengths 13.875/13.415 m these yield 8.504595 vs 7.345920 W/K (not qualified conductances). Both alternatives are stored. Four column point bridges sum to 2.332 W/K floor and 1.744 W/K ceiling before allocation. The exterior junction calculations apply to two insulation types and a multi-boundary temperature setup (outdoor 0°C, ground floor 20°C, cellar/attic 10°C); the west materials and mixed corners have no matching case. Reference lengths are internal. No extrapolation to unknown psi cases or sum of all bridges into a building loss coefficient. Do not attach the multi-boundary reference psi to an arbitrary single boundary.

## Gates and next work

Pass means source and register consistency, not a physical validation result. It explicitly allows flagged source contradictions. No existing solver file changed. Before empirical prediction, resolve or bracket geometry and bridge allocations, select and qualify optical/film models, handle measured cellar/attic boundaries, mechanical ventilation/ductwork, heater convective/radiative allocation, leakage, open-door flow and radiative exchange. EP07-C will implement the interval-ending UTC+1 boundary data adapter and verify its integrals and quality flags independently of solver integration.
