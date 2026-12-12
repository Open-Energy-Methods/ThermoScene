# EP07-F1 — Frozen baseline empirical assessment

## Scope and status

Read-only comparison of ThermoScene EP07-E3C prediction tables against Annex 58 Experiment 1 observations (Strachan, University of Strathclyde, 2015, DOI 10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228, CC BY 4.0). The 888 h primary window is 2013-08-21 00:00 through 2013-09-27 00:00, fixed UTC+01:00. No solver integration, fitting, parameter changes, or edits to previous scripts. Both houses were previously inspected; this is a retrospective, conditional assessment, not blind validation. The hourly baseline passed numerical mesh/tolerance screening; the 10-minute and physical sensitivity configurations have not independently passed full spatial qualification. Numerical conservation is not a measure of empirical accuracy.

## Run

From the ThermoScene root, with the original EP06 Python environment and all completed upstream directories intact:

```powershell
.\.venv-ep06\Scripts\python.exe geometry/scripts/assess_ep07f_empirical.py --root validation/annex58/experiment1
```

Optional `--self-test` executes only the metric/exclusion fixtures. The report is `validation/annex58/experiment1/audit/Annex58_EP07F1_empirical_assessment.json`. No observation or prediction CSV is copied to the report. Status `PASS_empirical_scoring_execution_accuracy_not_qualified` means the scorer executed successfully; it does not mean the thermal model met any empirical acceptance criteria. No accuracy threshold was selected or fitted.

## Input integrity

Verify the prepared manifest, source archive digest recorded in that manifest, input/solver identities and environment, original hourly mesh gates, completed sensitivity and corrected native summaries, all eight case manifests and prediction hashes, observation-file hashes, phase boundaries, exact fixed-offset timestamps, evaluation roles, quality flags, room order, heater modes, blind schedules, and measured phase heating-energy integrals. The source archive itself need not be reopened on the target machine: its recorded digest is checked against the previously audited value. The original source tables were regenerated in development. Prediction integrity checks reuse the original E3C `read_case` implementation. Any incompatible or corrupt input aborts scoring. No edits to existing caches. The current environment must match the simulation identity, as in prior audit tools.

## Scoring roles (carried forward from EP07-C)

| Phase | Duration | Primary result | Diagnostic only |
|---|---:|---|---|
| Initialization | 48 h | None | Air temperature, heating energy |
| Constant 30 C | 168 h | Six-heater electrical energy and power | Controlled air temperature |
| ROLBS | 360 h | Seven interval-average air temperatures | Prescribed measured heater input agreement |
| Reinitialization | 144 h | None | Air temperature, heating energy |
| Free floating | 168 h | Seven interval-average air temperatures | Prescribed residual measured heater input agreement |
| Post logged end | 96 h | Excluded | Not scored |

N2 valid ROLBS intervals: 360 hourly or 2160 native. O5: 354 hourly or 2132 native. The conservative O5 outage flag excludes six hourly records (endpoints 04:00 through 09:00 inclusive) or 28 native records (04:00 through 08:30 inclusive), on 2013-09-03. No interpolation or repair in scoring; the simulation still retains its continuous history. Outage flags apply to all scored target channels. Measured heating powers are inputs in the dynamic phases, not independent prediction targets. The controller's setpoint, weather, attic and cellar conditions, and ventilation are supplied; results conditional on those boundaries.

## Metric definitions and comparisons

Temperature error is prediction minus observation. Report bias, MAE, RMSE, 95th percentile absolute error, maximum absolute error, observed/predicted means, and sample count per room/phase. The pooled measure weights each room and interval equally (not volume or floor-area weighted). Use the living room 125 cm sensor as the primary observation; 67 cm and 187 cm measurements are supplementary diagnostics of vertical stratification and sensor-height sensitivity. Map model `bath` to source `bathroom_C` and `heater_bathroom_W`. The corridor has no heater.

Heating energy = sum(interval-average watts × interval hours / 1000). Relative signed error = 100 × (predicted − observed) / observed; null if abs(observed) < 1 kWh, to avoid unstable percentages. No clipping of measured residual power. For controlled phases, report total power error and individual heater energy integrals. For prescribed-power phases, verify the channel-by-channel replay, report the energy difference only as forcing consistency.

Evaluate original hourly baseline, 25 C initial-state sensitivity and 4000 W/K controller sensitivity against original hourly observations. Evaluate corrected ten-minute baseline against native ten-minute observations. No case is optimized or chosen based on these results. For a fair hourly-versus-native temperature comparison also aggregate native interval-average temperatures over six aligned records and compare both predictions against the same original hourly observations, using the union of outage flags. This is not a pure numerical time-step convergence study. Compare O5-minus-N2 temperatures on common valid records, and total heating contrast in the constant-temperature phase. This is a paired-house contrast, not an isolated causal measurement of the blinds: house geometry, forcing and other conditions need not be identical.

## Surface temperatures and infrared limitation

Do not score the 123 interval-end predicted surface values directly against interval-average measured point sensors. The west-facade sensor positions and layer/flux mapping require a separate qualification, and interval-average surface predictions are not present in the existing CSVs. The large hourly-versus-native differences in effective window/frame nodes are consistent with solar forcing contrasts and massless approximations. They are not measured temperature errors. Future work: transient glazing/frame/blind physics, source-supported surface sensor mapping and interval-average surface/heat-flux output; then physical discrepancy analysis (thermal bridges, infiltration, convection, construction areas and control). Do not use effective-core temperatures as validated LWIR radiating surfaces.

## Development evidence

Metric sign/denominator, exact alignment, deliberate forcing mismatch rejection, outage masking, role separation, native aggregation, and paired contrast fixtures pass. All four observation tables regenerated from the original archive using the existing EP07-C FreeXL backend (numeric formula caches handled by the corrected parser); observation time grid, roles, hashes and phase energy integrals verified. Synthetic predictions made by adding exactly +1 K to the actual observations produce 1 K RMSE in every phase and house, zero heating-integral error and zero paired-house contrast error; common-hourly comparison produces the expected valid counts. These are tests of the scoring pipeline, NOT experimental thermal predictions. The user's full prediction CSVs and Windows environment are not present in development; end-to-end cache ingestion with those actual files remains to be run on Windows. The original solver and frozen 272-test baseline have not been changed or rerun.
