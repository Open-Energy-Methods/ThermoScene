# EP07-G2B: wind-dependent exterior convection sensitivity

## Scope and lineage

Preserve original E3C, F2B, G1 and G2A files. G2B extends G2A `wind_stack` (which includes G1 `mapped`) and uses the same measured hourly forcing and 16-cell mesh, physical duct, 20 C initial state and 1000 W/K controller. No observation target enters the solve. No empirical acceptance threshold or fitted coefficients. This is a new candidate, not an independently mesh-qualified or validated solver.

## Correlation

Emmel et al. (2007), vertical forced convection, as documented in the EnergyPlus Engineering Reference, Outside Surface Heat Balance, EmmelVertical: https://bigladdersoftware.com/epx/docs/26-2/engineering-reference/outside-surface-heat-balance.html#emmel . For wind speed V at weather station 10 m and absolute angle theta between outward facade normal and meteorological wind-from direction, h_f = a V^b. The angular bins ending at 22.5, 67.5, 112.5, 157.5, 180 degrees have (a,b) = (5.15,.81), (3.34,.84), (4.78,.71), (4.05,.77), (3.54,.76). The bin upper endpoints are inclusive. Forced term vanishes at calm wind. Add assumed constant natural component 3 W/m2K (1.5 or 4.5 in sensitivity variants). This is a simplified combination, **not** the complete EnergyPlus adaptive algorithm, not a local roughness or natural-convection correlation. No G2A wind multiplier applied to the convection correlation: it uses the weather-station wind directly. Leakage remains unchanged. Apply common facade coefficient to all 28 exposed vertical patches, including effective frames/glazing/blinds. No change to room-side convection, attic/cellar films, solar optics or longwave emission/irradiation. All coefficients are constant within each hourly forcing interval; abrupt bin changes are a limitation.

At each forcing update replace the original diagonal surface conductance and sensible convection boundary vector with A*h, resetting from original to prevent accumulated changes. The existing surface Newton solve, differentiated surface balance, energy ledger and probe Jacobian then use the same consistent coefficients. The coefficient is independent of thermal state inside an interval. No extra radiation coefficient or heat loss correction. Existing bridge energy remains included in boundary convection and separately disaggregated by G2A. The exterior film modification is not a localized thermal-camera model.

## Execution

```
python geometry/scripts/assess_ep07g2b_convection.py --root validation/annex58/experiment1 --archive validation/annex58/experiment1/source/Supplementary_files.zip --variant emmel_natural3
```

Requires the full G2A wind_stack report and both original G2A prediction caches; verifies lineage and checksums. Writes new cases under `convection_g2b/hourly_n16_emmel_natural3/` and `audit/Annex58_EP07G2B_emmel_natural3.json`. Other variants: `constant12` (numerical control), `emmel_natural15`, `emmel_natural45`; each separately cached. Run default only initially. Generated case directories are not intended for Git. Scoring follows F1/F2B, including outage mask and provisional flux mapping. No fitting.

## Development tests

Analytical wind-angle bins and calm/wrap limits; constant coefficient matrix/RHS equivalence; repeated update idempotence; radiation unchanged; coupled response, directional Jacobian, energy closure. Regenerated original boundary inputs with a local E3A provenance fixture (not rerunning E3A); two continuous first-hour intervals per house for dynamic and constant cases and original G2A control. Highest hourly ROLBS wind interval (8.026277 m/s, 2013-09-09 13:00 fixed UTC+1) tested separately at uniform 25 C initial state for both blind states; not a continuous replay at that timestamp. See smoke reference JSON. Full 888h per house and real Windows cache reuse pending. The local development harness exercises simulation and export, not the full production main with actual Windows prior cases. No prior solver changes.
