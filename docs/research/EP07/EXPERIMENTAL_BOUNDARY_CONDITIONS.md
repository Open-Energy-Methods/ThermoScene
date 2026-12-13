# EP07-C — Annex 58 Experiment 1 boundary and observation preparation

**Status:** `PASS_interval_inputs_and_targets_not_solver_ready` (parser correction 1; corrected FreeXL run and numeric-reader simulation passed; actual Windows xlrd reproduction pending).

## Provenance
Paul Strachan (2015), Twin Houses — Experiment 1, University of Strathclyde, DOI [10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228](https://doi.org/10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228), CC BY 4.0 as recorded in EP07-A. The original source archive is not redistributed. The code only reads the six original XLS workbooks. Source changes: canonical channel labels, fixed-offset interval timestamps, phase/quality annotations and input/observation partitioning. The specification is Version 6 (20 May 2014), sections 3.8–3.12, 4, 5 and 7; outage and end-of-test dates checked against the experimental minute book. See the EP07-A audit for independent source statistics and flags.

## Reproduction
From repository root, install the portable legacy XLS reader in the existing environment if needed:

```powershell
.\.venv-ep06\Scripts\python.exe -m pip install xlrd==2.0.2
.\.venv-ep06\Scripts\python.exe `
    geometry/scripts/prepare_ep07c_boundaries.py `
    --archive validation/annex58/experiment1/source/Supplementary_files.zip `
    --output-dir validation/annex58/experiment1/prepared `
    --backend xlrd
```

Linux development run used FreeXL via ctypes (`--backend freexl`); auto selects xlrd when installed and FreeXL otherwise. The Windows reader is implemented but not exercised in development because xlrd was unavailable. The exact original archive SHA-256, CRC, file count, headers, units, row counts, timestamp grid and genuine missing-cell count and exact formula-cache coordinates are enforced. No Excel application is needed. The reference manifest is stored under `audit/Annex58_EP07C_reference_manifest.json`. Compare phase statistics and gate results, not necessarily CSV byte hashes across different readers. Do not edit the source archive or recompute its checksum to bypass validation.

## Outputs
- `weather_10min.csv`, `weather_60min.csv`: measured outdoor air, global/diffuse horizontal and measured global vertical irradiance (four directions), horizontal and west longwave irradiance, wind speed/direction, RH, labelled ground temperatures.
- `N2_inputs_10min.csv`, `O5_inputs_10min.csv`, corresponding `60min`: interval timestamps, phase, conservative outage flag, scheduled south blind state, heating mode, nominal heated-zone setpoint, attic east/west and cellar temperatures, ventilation outdoor and raw/corrected supply air temperatures, measured supply/exhaust flows, signed kitchen duct heat correction, six measured heater powers only outside setpoint phases.
- `N2_observations_10min.csv`, `O5_observations_10min.csv`, corresponding `60min`: measured temperatures, wall fluxes and wall temperatures, heater powers, exhaust air temperature, fan electricity, ventilation thermal power; evaluation role and outage flag.
- `manifest.json`: provenance, workbook hashes and canonical/source channel maps, prewindow records, formula-cache locations and values, genuine missing-data locations, per-phase statistics and output hashes.

The first source endpoint is the average for the interval preceding 21 Aug 00:00 and is preserved separately in the manifest, not treated as an instantaneous initial state. Every exported row represents `[interval_start, interval_end)` in fixed UTC+01:00 (no daylight saving shift). Phase is assigned using interval start, so an endpoint exactly at midnight belongs to the preceding period. 5904 ten-minute intervals or 984 hourly intervals cover 984 h. Both resolutions are the original source products, not resampled equivalents. There is no gap filling, smoothing, unit conversion of the observations, or interpolation of temperatures. All 26 formula-derived ventilation thermal-power values are preserved as their original numeric BIFF caches; observations carry `vent_thermal_is_formula` (1 at those locations, 0 otherwise). All numerical heater readings, including residual powers during free-float and the ROLBS transition, are retained. The minute book notes that the non-living-room heater fuses were switched off at 08:00 on 30 Aug, so do not substitute the nominal 500 W binary schedule for measured heat input.

## Boundary conditions and controls

| Phase | Hours | Heating mode | Evaluation |
|---|---:|---|---|
| Initialization | 48 | nominal 30 C, heating only | state preparation |
| Constant temperature | 168 | nominal 30 C, heating only | heater energy |
| ROLBS | 360 | measured heater power | zone temperatures |
| Reinitialization | 144 | nominal 25 C, heating only | state preparation |
| Free float to logged end | 168 | measured residual powers | zone temperatures |
| Post logged end | 96 | exploratory measured power | excluded from main scoring |

Setpoints apply to six heated rooms; the corridor has no heater, and must not be clamped to a setpoint. Measured temperatures in the controlled periods remain observations; overshoot is possible with heating-only control. Heater convective/radiative split is 70/30 as specified, to be implemented in the solver (not pre-applied to the electrical input). South blinds down in N2, and in O5 initialization/reinitialization; up in O5 constant/ROLBS/free-float phases. Other facade blinds open; attic blinds down during experiment. After the logged end, south blind state is unknown in prepared inputs. The choice of nominal setpoints rather than measured-temperature control is explicit; alternative measured setpoint cases must be identified separately.

### Mechanical ventilation and ductwork
Figure 6: one supply in living room, two extracts in bathroom and children's room. Nominal extract split is 50/50; neither instantaneous branch flow nor bidirectional doorway flow is individually measured. The measured total supply and exhaust flows are retained separately; their small imbalance is not artificially corrected. Solver integration needs an explicit mass-balancing/leakage assumption, not direct use of n50 as operating ACH. Preserve the three sealed doors and three open doorways. For the conditional replay pathway use `supply_corrected_C` at living-room inlet and `duct_kitchen_signed_W` in the kitchen balance, not an additional explicit duct model or the measured whole-system `vent_thermal_W` forcing. These two correction channels are calculated using measured quantities including kitchen temperature; the replay is not a fully independent prediction of kitchen temperature. The alternative raw supply pathway needs an explicit cellar and kitchen duct model. Do not treat raw-to-corrected supply temperature difference as exclusively kitchen heat transfer: the duct includes the insulated cellar segment. Fan electricity and measured exhaust temperature are observation/diagnostic quantities, not extra room heat inputs.

### Data quality / limitations
- O5 outage 3 Sep 04:00–08:24 (minute book, supported by EP07-A; specification says 30 Aug). Conservatively flag endpoints 04:00–08:30 inclusive at 10min, 04:00–09:00 inclusive at hourly resolution. 28 / 6 rows flagged; do not score interpolated observations. Boundary values during these rows also require review. Keep continuity of simulation rather than deleting time steps. 23 / 3 formula-derived ventilation thermal-power values are observations only, not forcing; FreeXL originally omitted these formula caches. No genuine blank measurement cells occur in the six primary worksheets. This supersedes the missing-cell classification in the EP07-A audit without editing that historical record. No automatic substitution of N2 data.
- Ground sensor workbook labels 0/50/100/200 cm conflict with specification depths. Preserve labelled channels; withhold from soil modelling until reconciled.
- After 27 Sep 00:00 the source still contains 96 h. Keep for exploratory analysis; no assumption about blind position after the logged end.
- No beam-normal irradiance reconstruction, sky distribution, blind optics, surface-film correlation, leakage law, air mixing law, dynamic duct simulation, radiative heat distribution or solver integration yet. Direct vertical measurements are global plane irradiance; do not add calculated vertical solar on top. Longwave is measured only for horizontal and west orientations.
- EP07-B1/B2 geometry and construction ambiguities remain open. No empirical model accuracy claim; no full 272-test regression was run because existing solver code is untouched.

## Development checks
Six workbooks passed exact alignment, header/unit and zero-genuine-missing-cell and exact formula-location checks. Twelve 10min per-phase heater energy sums reproduce EP07-A to maximum absolute error 5.684e-14 kWh. An independent CSV inspection checked exact input/observation timestamps, withheld heater power in controlled phases, absence of measured zone temperatures/exhaust temperature/ventilation thermal-power in input files, and outage exclusion roles. A second full run reproduced all ten CSVs and manifest byte-for-byte on the development backend. Wrong archive rejected. Source data were not modified. Windows xlrd backend is pending reproduction; FreeXL and xlrd may differ at the last digits of floating-point representation.

## Parser correction 1 — cross-reader provenance
The original EP07-C Windows run raised `Missing-count mismatch`. Direct inspection of all six primary BIFF worksheets identified exactly 26 numeric FORMULA records, all in O5 `vent_thP`: 23 in the 10-minute workbook and three in the hourly workbook. The known source archive is SHA-pinned. A small archive-specific CFB/BIFF reader checks exact formula coordinates and finite cached numerical results. FreeXL can omit the cached cells; xlrd is expected to return the numeric cache, which must agree with the direct source value (absolute tolerance 1e-10 W). The parser never recalculates formulas. Genuine unexpected missing values still fail. The observations carry a formula flag; all formula-derived cells fall within the existing conservative outage exclusion window. Formula thermal power remains excluded from the simulation inputs.

Development tests: corrected full FreeXL execution, byte-identical repeat, numeric-cache reader simulation for both O5 resolutions (identical normalized records), rejection of an incorrect cache value, rejection of a genuinely unexpected blank, and CSV observation flag / no-target-leakage checks. Actual xlrd execution remains pending because xlrd is not available in the development environment. The original EP07-A audit is unchanged; the corrected reference manifest documents the superseding interpretation.
