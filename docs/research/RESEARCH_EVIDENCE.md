# Research evidence register

**Status date:** 2026-12-12  
**Scope:** civilian building energy analysis and experimental thermography  
**Evidence status:** development-workspace observations with selected source and audit artifacts consolidated; core Python regressions and selected byte integrity verified in an independent checkout. The later hardware, empirical replay and Unreal observations have not all been repeated there.

## Evidence classes

Analytical verification checks the numerical equations against known solutions. Numerical screening checks mesh or solver sensitivity using identical inputs. Empirical comparison measures disagreement with observations. Functional integration checks data transfer and runtime behaviour. None substitutes for the others.

## EP07 — IEA EBC Annex 58 Twin Houses

Experiment 1, N2 and O5, 888 hours per house, including initialization, controlled heating, randomized on/off heating (ROLBS) and free-floating periods. Compare the same hourly forcing for baseline versus final model; report the 10-minute result separately.

| Metric | N2 | O5 |
|---|---:|---:|
| Baseline hourly ROLBS room-air RMSE (K) | 0.81095 | 2.07523 |
| G3B hourly ROLBS room-air RMSE (K) | 0.37525 | 1.09090 |
| G3B native 10-minute ROLBS room-air RMSE (K) | 0.37642 | 1.08267 |
| Baseline constant-30°C heating error (%) | −26.62 | −32.62 |
| G3B hourly constant-30°C heating error (%) | −14.82 | −19.05 |
| G3B native constant-30°C heating error (%) | −14.78 | −18.96 |

RMSE is equal-room weighted; heating error is (predicted − observed) / observed. The G3B model adds dynamic effective window states after investigating bridge, leakage and exterior-convection assumptions. Both houses were examined during development; this is not a blind validation. The separate Experiment 2 has not been used as a holdout test yet. O5 ventilation-outage observations are excluded as documented in the audit; no state reset.

G4 hourly and native refinement reports pass analyst-selected same-input numerical screens. This does not resolve the heating deficit. In addition, hourly versus native forcing leads to maximum exposed-surface endpoint differences of approximately 13.12 K (N2) and 19.22 K (O5); these are model-to-model differences, not errors against a surface sensor.

Included audit evidence: `validation/annex58/experiment1/audit/Annex58_EP07G4A_consolidated.json`, `Annex58_EP07G4_10min_numerical.json`, `Annex58_EP07G4_60min_numerical.json`, and the G3B scoring reports. The source supplementary archive is not needed in Git history.

Dataset: Strachan, P. (Creator), 2015, *Twin Houses Empirical Dataset: Experiment 1*, University of Strathclyde, [DOI 10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228](https://doi.org/10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228), CC BY 4.0. See [third-party notices](THIRD_PARTY_NOTICES.md) for attribution and adaptations.

## EP08 — IFC-derived building thermal network

FZK-Haus provides a separate geometric case, not the Annex 58 houses. The candidate network uses seven air zones, 52 heat-transfer paths, 104 surface IDs and 893 physical states after graded N32 refinement. The nonlinear screen includes multilayer conduction, convection, longwave exchange, solar gains, effective dynamic window nodes and prescribed ventilation/heating. The 24-hour case uses synthetic inputs and effective construction/ground assumptions.

The final graded N32→N64 comparison yielded maximum room-air endpoint difference about 0.00386 K, surface difference 0.06469 K and heating-energy difference 0.0189%. These are discretization sensitivity metrics, not measurement errors. Uniform-grid and earlier graded-grid failures are retained in the development history.

Geometry source: KIT / Institute for Automation and Applied Informatics, [KIT IFC examples](https://www.ifcwiki.org/index.php?title=KIT_IFC_Examples), AC20-FZK-Haus.ifc. KIT publishes the model for unrestricted use and requests attribution. Original IFC and new derived engine assets are excluded from this candidate; preserve the attribution and source digest.

## EP09–EP10 — spectral camera and Unreal playback

The idealized 8–14 µm model integrates Planck radiance with a flat band response, emissivity and diffuse reflected longwave contributions. The exterior mapping includes 29 surface IDs; six ground proxies are not rendered. The default transparent atmospheric path and assumed emissivities are not camera-specific calibrations.

The standalone Unreal playback imported 144 time samples for 29 surfaces and three scalar fields (physical temperature, apparent blackbody temperature, leaving band radiance). Comparison against the original JSON covered 12,528 values; maximum absolute differences were approximately 1.904e-6 °C, 1.888e-6 °C and 1.907e-6 W m⁻² sr⁻¹, respectively. Saved-map reload and PIE playback were demonstrated. Texture colours, optical sensor response and packaged deployment were not independently validated.

## EP11 — physical thermography laboratory

A P1 live measurement interface and synthetic orientation test were demonstrated in a separate laboratory map. The Python acquisition and native C++ runtime are separate from the building simulation; no measured-to-simulated field comparison has yet been performed.

| Metric | Observed |
|---|---:|
| Native detector samples | 160 × 120 |
| Focused Unreal engine FPS | 59.99 |
| Thermal texture-upload callback rate | 24.9/s |
| Independent shared-memory read duration | 30 s |
| Frames observed | 748 |
| Reader sequence gaps | 0 |
| Rejected read attempts | 0 |
| Independent reader mean host timestamp age | 8.34869 ms |
| Maximum reader age | 33.1515 ms |

The frame-rate observation is not a sustained acceptance test. Focus loss and screen capture coincided with lower engine FPS; the exact throttling cause was not isolated. Frame age is measured relative to a host timestamp, not optical exposure-to-display latency. The raw-code arithmetic `18416 / 64 − 273.15 = 14.600°C` matched the display for a selected pixel. This verifies arithmetic, not physical accuracy. No claim is made for traceability, NETD or absolute temperature error.

## Next qualification

Freeze this functional milestone. Complete sustained performance and lifecycle tests, warm-up stability, repeatability, reference-surface temperature comparison, emissivity/reflection analysis and uncertainty propagation before claiming experimentally calibrated LWIR prediction.
