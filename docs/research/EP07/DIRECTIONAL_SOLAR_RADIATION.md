# EP07-D1 — Directional solar radiation

**Status:** numerical/measurement comparison executed, not a building-model validation or a qualification of actual glass-plane irradiance. No existing solver changed.

## Provenance and inputs

Strachan and Heusler, *Empirical Whole Model Validation: Modelling Specification*, Twin_House_1, v6, 20 May 2014, sections 3.1, 3.11–3.12; University of Strathclyde, Twin Houses Experiment 1, DOI 10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228, CC BY 4.0 as declared by publisher. Derived numerical summary and renamed/reconstructed radiation components are changes to the dataset. Original measurements unchanged. EP07-C corrected manifest and both weather CSV hashes checked. Fixed UTC+01, 47.874 N, 11.728 E, 680 m, nominal cardinal vertical planes, measured grass albedo .23; no local shading or exact façade azimuth survey included.

## Methods

NOAA fractional-year solar approximation, expressed as east/north/up unit vector (geometric position, no refraction). See https://gml.noaa.gov/grad/solcalc/solareqns.PDF . Project beam onto each outward normal, integrating positive dot products over each averaging interval with 60 s piecewise-linear vector segments split at horizon and face crossings. Refine to 30 s. `dni_equivalent` is a constant equivalent direct normal irradiance inferred from the interval global minus bounded diffuse horizontal and mean positive cosine of zenith. It is not a measured DNI or a claim that DNI is constant within the interval. Clip DHI to [0,GHI] and cap inferred DNI at 1400 W/m² (chosen numerical bound, not a measured atmospheric limit); retain raw values, adjustments and unresolved horizontal beam. No direct beam below geometric horizon. Retain recorded diffuse and reflected contributions even during nominal darkness: twilight and sensor offsets are not separated. Beam-weighted AOI is diagnostic; use full angular quadrature for nonlinear optics.

Isotropic sky: DHI/2 on vertical plane; Lambertian ground: albedo*GHI/2. Hay–Davies comparison adds circumsolar anisotropy using A=clip(DNI/I_extra,0,1), I_extra=1367*(1+.033*cos(2*pi*day_of_year/365)), and ratio of interval-average positive façade to horizontal beam projections. Circumsolar term suppressed when mean positive cosine of zenith is below sin(5 degrees) to avoid near-horizon instability. This is a regularized interval-average variant, not a literal instantaneous Hay–Davies implementation. References: https://pvlib-python.readthedocs.io/en/latest/reference/generated/pvlib.irradiance.isotropic.html and https://pvlib-python.readthedocs.io/en/stable/reference/generated/pvlib.irradiance.haydavies.html . No fitting to vertical measurements. Albedo sensitivity at .17 and .45 assumes entire visible ground has that reflectivity; neither is a site-wide estimate.

## Execution

```
python geometry/scripts/benchmark_ep07d1_solar.py --prepared validation/annex58/experiment1/prepared --output-dir validation/annex58/experiment1/solar
```

Standard library only. Two CSVs and manifest; retain generated CSVs locally. Output contains raw GHI/DHI and measured vertical totals, estimated beam/sky/ground/total (isotropic), Hay total, midpoint geometry, beam-weighted AOI, horizon coverage, flags and residuals. Hay diffuse components can be reconstructed from total minus isotropic beam and ground. Do not add modeled components to measured vertical irradiance; use alternative forcing pathways or an explicitly qualified disaggregation method. The measured total is preferable for conditional replay; model components are independent of measured façade data and useful for optics research. No disaggregation of measured vertical total is claimed.

## Results and checks

All 5904 ten-minute and 984 original hourly intervals processed separately. 10-min RMSE (all intervals) isotropic/Hay N 15.756/14.952, E 23.377/20.506, S 18.694/15.454, W 22.175/16.533 W/m². Daylight-only RMSE and phase metrics in manifest; last 96 h separately labelled, not a primary building evaluation period. The 10-min DHI clipping occurs in 1217 intervals but reduces integral by 0.019515 kWh/m². Unresolved beam 0.014290 kWh/m²; 5 caps. No-sun beam flags reflect source offsets and/or twilight, not necessarily sensor faults. GHI integral 145.770 kWh/m². No measured irradiance altered in source or replay fields.

Nine synthetic check groups; 12 frozen independent ephemeris reference points compared within 0.6° (max 0.479°). Development-only additional comparison: 984 hourly midpoints, Swiss Ephemeris Moshier via pyswisseph `calc_ut(jd,SUN,FLG_MOSEPH|FLG_EQUATORIAL)` then `azalt(jd,EQU2HOR,(lon,lat,680),0,15,ra_dec[:3])`, true altitude (no refraction), azimuth +180 modulo 360. Maximum angular separation 0.480436°, RMS 0.464155°. No Swiss Ephemeris code or dependency bundled. 60/30 s isotropic maximum difference 0.005642 W/m² (10 min) and 0.000501 W/m² (hourly); acceptance <0.02 W/m² for this pinned dataset. Numerical closure <1e-9 W/m²; vector norm squared error <1e-12. Repeated local execution byte-identical; tampered input rejected. Metrics vs observations are diagnostics, no empirical pass threshold asserted. Frozen reference manifest is a Linux/FreeXL-derived reference, not a requirement for cross-platform byte-identical floating point or manifest hashes.

## Limitations and next work

Solar position approximate; no explicit shading, anisotropic ground, subinterval cloud variation, or measured DNI. The good aggregate agreement does not establish direct/diffuse component accuracy. Horizontal and vertical sensors share weather station and measurement uncertainties; comparisons are not independent building validation. No exact site azimuth/horizon audit performed. Hay model comparison is not blind. EP07-D2 must implement angular glazing/roller-blind and energy closure, resolving the EP07-B2 spectrum and diffuse coefficient discrepancies; EP07-D3 handles longwave. No solver regression run claimed. Windows reproduction pending.
