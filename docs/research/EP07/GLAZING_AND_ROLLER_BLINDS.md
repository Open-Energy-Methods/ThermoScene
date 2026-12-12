# EP07-D2 — glazing and roller blinds

Status: numerical optical partitioning and controlled steady thermal sensitivity, **not building validation or a qualified blind model**. Source: Strachan and Heusler, Annex 58 Twin_House_1 modelling specification v6 (20 May 2014), sections 3.3, 3.5, 3.6, Tables 3a/b, 5 and 8; University of Strathclyde, DOI 10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228, CC BY 4.0 as declared by publisher. Figure 5 inspected. Uses EP07-B2 and D1 output; preserves source data. No ASHRAE material used.

## Run

```powershell
.\.venv-ep06\Scripts\python.exe geometry/scripts/benchmark_ep07d2_glazing.py --construction validation/annex58/experiment1/audit/Annex58_EP07B2_constructions.json --solar validation/annex58/experiment1/solar --output-dir validation/annex58/experiment1/glazing
```

Only Python standard library. Two CSVs and a manifest; keep generated CSVs untracked. CSV contains one row per window per house per interval for the NFRC, measured-total, opaque-closed case. Energies for both spectra, reconstructed Hay vs measured-total paths, and 0/5% effective open-area cases appear in manifest, including phase and south-facade breakdowns. No existing solver changed. Input hashes from actual local artifacts recorded; D1 CSV hashes checked against its local manifest, not against another platform's byte hashes.

## Optical formulation

Direct and Hay circumsolar use D1 effective beam-weighted incidence angle; directional coefficients piecewise-linear in degrees. Diffuse and ground terms use integral of interpolated directional data weighted by 2 sin(theta) cos(theta), midpoint quadrature with exact angular bin weights; isotropic radiance over each half of a vertical plane's incident hemisphere is assumed. The original published hemispherical deficits remain visible, and the directional-table rounding residual is explicitly exported as signed unallocated power (not a physical absorption term). No normalization of source values. Measured nonnegative facade total apportioned according to reconstructed Hay component ratios, or assigned to diffuse if the reconstructed total is zero. Measured totals and reconstructed totals are alternatives. Neither component split nor optical power has independent experimental validation. Effective angle is an approximation, particularly for hourly data; no subinterval nonlinear optical integral, site shading, frame absorption, entrance glazing or interior reflections. Source windows only (12.4 m2 glass). SHGC minus transmission is a separate standardized secondary-gain diagnostic for exposed glazing only; do not add full SHGC to explicit transmission and pane absorption.

South shutters: N2 closed throughout, O5 closed during initialization and reinitialization, otherwise open. Other facades open; phase boundaries from Table 8; after logged end extrapolated and marked exploratory. Closed shutter model is opaque over covered area, measured absorptance 0.32, inferred reflectance 0.68; 5% effective exposed glass area is a hypothetical sensitivity, not measured leakage or a measured transmission. Covered aperture energy incident on blind rather than glazing; ignores frame coverage and multiple reflections. No thermal calculation on partial-open case.

## Controlled center-glass thermal diagnostic

Steady chain: exterior film, optional blind node and effective cavity resistance, outer pane node, effective inter-pane resistance, inner pane node, indoor film. Use 1/Ug (Ug=1.1 W/m2K) minus assumed external and internal film resistances (1/25 and 1/7.7) for inter-pane resistance. This is a reduced effective model, not gas-gap CFD or a detailed pane model. Closed gap conductance 2, 5, 10 W/m2K is a hypothetical sensitivity, not a measured value. Positive heat flux toward room. At a node flux increases by absorbed solar source. Dark conductance, solar-induced room-side flux and transmitted shortwave reported separately. Thermal result excludes frame, thermal bridges, thermal storage, explicit longwave and airflow. Do not apply SHGC simultaneously. No temperatures from measured rooms are used, only synthetic 0/20 C and 500 W/m2 normal incidence. The indoor film represents combined heat exchange, not purely convective air input. Never treat calculated node temperature as a validated infrared surface temperature.

## Checks

22 synthetic check groups across both spectra (including independent resistance-divider source check), diffuse angular refinement 900 vs 1800 bins, D1 manifest and timestamp/phase checks, seven window inventory, nonnegative optical powers except explicit signed rounding residual, optical closure with residual, thermal balance and endpoint closure. Development repeated outputs byte-identical. Windows execution pending. The numerical PASS does not imply thermal/optical model accuracy. Preserve open modelling issues in EP07-D3/E.
