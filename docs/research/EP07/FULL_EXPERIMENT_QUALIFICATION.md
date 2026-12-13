# EP07-E3C — Continuous experiment execution and numerical screening

## Scope
This is a research-driver extension of E3B, not empirical validation. It imports the existing replay module without changing its source, preserves all physical assumptions, and runs continuously from 2013-08-21 00:00 UTC+01:00 to 2013-09-27 00:00 UTC+01:00 (888 hours). The remaining 96 hours are excluded. No observation CSV is read. The supplied heating powers are used only in the prescribed-power phases. Initialization and reinitialization use the existing nominal setpoints and bounded proportional heating controller. There are no state resets at experimental phase or blind transitions.

## Run stages
Use the same eight source paths as E3B and `--output-dir` with a **new** directory for E3C. On the first run choose `--stage baseline` (both houses, hourly, 16 cells/layer). For a quick local check, use `--stage smoke` with a DIFFERENT output directory; that runs the first two hours at 16 and 32 cells/layer. Subsequent full stages use the same full-run output directory, so previously completed house/cases are reused after verification. `--houses N2` or `--houses O5` permits independent runs; rerun with both houses to obtain a two-house summary. A failed or interrupted house is restarted from hour zero; there is no within-house checkpoint. Completed case directories are atomically published and checked against input, code, environment and output hashes. Do not mix smoke and full runs in one directory. A changed input, script or environment requires a new output directory.

| Stage | Case(s), per house | Interpretation |
|---|---|---|
| baseline | 16 cells/layer, 60 min | Continuous candidate predictions; not mesh-qualified |
| mesh | baseline, 32 cells/layer, 16 cells/layer with 10x tighter relative tolerance | Hourly numerical screening over all five phases |
| resolution | baseline, 16 cells/layer with native 10-min input | Input-resolution sensitivity, not a pure time-discretization study |
| sensitivity | baseline, 25°C uniform initial state, 4,000 W/K controller gain | Two independent perturbations; not calibration |
| all | All six full cases | Complete driver matrix; not empirical validation |

Default physical duct treatment, 20°C initial temperatures, 1,000 W/K gain and 2,000 W nameplate power cap per heated room; relative tolerance 2e-7 except tighter case (2e-8), absolute tolerance inherited from E3B. The higher gain and warmer initial temperature are hypothetical sensitivity cases. The solver retains its earlier unresolved construction/thermal bridge, convection, glazing and duct assumptions. The 16-cell candidate has 2,720 material cells plus seven air states; the 32-cell comparison has 5,440 material cells plus seven air states. The latter is computationally more demanding. `--stage baseline` is recommended before launching the other stages.

## Numerical screening gates
Conservation, source provenance and per-interval heater/energy ledgers are checked in every run. Compare matched hourly interval-average and endpoint air temperatures; use interval-end surface temperatures. Native 10-minute averages are averaged across each six-record hour, endpoints use the last record, energy sums across the interval. Require the exact experiment phase order and duration. Numerical criteria are proposed engineering screening tolerances rather than empirical accuracy thresholds. They are applied to all hours and each phase, including initialization.

| Gate | Air mean max (K) | Air endpoint max (K) | Surface endpoint max (K) | Relative heating difference |
|---|---:|---:|---:|---:|
| Spatial (16/32) | 0.05 | 0.05 | 0.10 | 0.005 |
| Temporal tolerance (16/16) | 0.002 | 0.002 | 0.005 | 0.0005 |

Relative heating difference uses max(abs(other heating kWh), 1 kWh) as denominator. The floor prevents ill-conditioned near-zero phase energies. The tighter tolerance study does not independently verify time discretization or spatial convergence. No numeric pass/fail threshold is imposed on the input-resolution and physical sensitivity cases. Passing the hourly screen does not qualify the native 10-minute spatial mesh. If a gate fails, retain the outputs and investigate the worst phase; do not lower tolerances after the fact. No empirical scoring is performed.

## Development smoke evidence
Two-hour actual-input tests for both houses, at 8/16 and 16/32 cells/layer, were completed. The 8/16 screen failed the surface criterion (0.10634 K max). The 16/32 screen passed the proposed numerical limits for these two hours (0.02048 K max surface, 0.00844 K max average air, 0.00703 K max endpoint air, 0.123% max relative heater difference). The 8/16 failure is retained in the reference JSON; it motivated the finer candidate rather than a relaxed limit. The current driver was also checked for aggregation correctness, rejected misaligned comparisons, and reused completed cases in a repeat invocation. No complete 888-hour run or full-phase numerical gate has yet been executed in development. The smoke case cannot qualify a full experiment.

## Output
Each case/house directory contains a prediction CSV and manifest (including model surface mapping, identity hashes and numerical diagnostics). Stage summaries contain comparison statistics by phase and for all hours. Store these generated outputs outside Git pending review. `PASS_replay_execution_only_not_qualified` means only that the requested execution passed its numerical checks; `PASS_hourly_numerical_screen_not_empirical_validation` requires complete two-house hourly mesh and tighter-tolerance checks. A failed hourly screen yields `FAIL_hourly_numerical_screen` and exit code 2, preserving the diagnostics. These statuses are not empirical validation claims.
