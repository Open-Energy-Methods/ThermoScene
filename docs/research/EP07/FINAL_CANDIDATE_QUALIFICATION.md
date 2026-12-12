# EP07-G4 — Final candidate assessment and restartable numerical screening

## Scope and evidence

G3B is the candidate for subsequent building integration, not an empirically qualified whole-building or LWIR model. Preserve the frozen original E3C baseline and all G1–G3B cases. No coefficients are fitted or modified here. Both houses were inspected during development; this is not a blind validation. The external data remain in the local, excluded source archive. The G4 package contains no measurement or prediction tables.

## G4A: consolidation (no solver runs)

From the repository root, run:

```powershell
.\.venv-ep06\Scripts\python.exe `
    geometry/scripts/qualify_ep07g4.py `
    --root validation/annex58/experiment1 `
    --archive validation/annex58/experiment1/source/Supplementary_files.zip `
    --stage report
```

The driver reads the original hourly baseline, G1 mapped, G2A wind_stack, G2B emmel_natural3 and both G3B resolutions. It verifies all source/input/script hashes, environment and manifest identity, completed prediction file hashes, time grids and energy ledgers. The original wall metrics are recomputed from the equivalent F2B instrumented run. It recomputes air, energy and wall scores against the original observations; the O5 outage is excluded using the previous policy. It also recomputes paired-house contrasts, compares hourly and aggregated native room predictions to identical hourly targets, and extracts the worst common-hour exposed window temperature differences with timestamp and blind state. The latter are forcing-resolution sensitivity, not measured window errors. The full report is `audit/Annex58_EP07G4A_consolidated.json`.

## G4B: same-input numerical qualification

Run `--stage hourly` (both houses, mesh and tolerance cases by default). This reuses the already completed G3B n16 baseline; it executes n32 at rtol 2e-7 and n16 at rtol 2e-8 separately for each house. Run `--stage native` later for the native candidate. Optional `--houses N2` or `--houses O5`, `--kind mesh` or `--kind tight` limit the execution. Subsequent invocations discover all matching completed refinement cases at that resolution; partial results never qualify a complete configuration. The same-input comparisons preserve every native ten-minute interval, rather than reducing to hourly endpoints. Comparisons are against the reference n16 trajectory; metrics are assessed over each phase and all hours, including flagged observations (these are numerical tests, not empirical scores).

| Metric | Mesh | Tight tolerance |
|---|---:|---:|
| Interval-mean air temperature maximum | 0.05 K | 0.002 K |
| Air endpoint maximum | 0.05 K | 0.002 K |
| Surface endpoint maximum | 0.1 K | 0.005 K |
| All 42 window state endpoint maximum | 0.1 K | 0.005 K |
| Three wall probe mean temperatures maximum | 0.05 K | 0.002 K |
| Three mean wall fluxes maximum | 0.25 W/m² | 0.02 W/m² |
| Relative phase or total heating energy difference | 0.5% | 0.05% |

Relative heating difference denominator is `max(abs(refined energy), 1 kWh)`. These are engineering numerical screens selected before full G4 runs, not empirical accuracy targets or proof of continuum convergence. Air/surface/heating criteria follow E3C; window and wall probe criteria are newly selected. A failed gate is retained and returns code 2 for a complete campaign. It must not be changed after viewing results merely to obtain PASS.

Reports: `audit/Annex58_EP07G4_60min_numerical.json` and `audit/Annex58_EP07G4_10min_numerical.json`. They include phase-wise maxima, RMS, worst interval/column, all gates, output hashes and empirical sensitivity metrics. No rerun of an existing completed valid refinement case is required.

## Checkpoints

The new G4 driver uses the G3B model class and a copy of the original interval-stepping loop with explicit persistence hooks. Previous G3B scripts and completed files are unchanged. Each checkpoint contains the full physical state (including material cells, glazing and stowed blind states), local auxiliary integrals, cumulative energy and phase heating, output rows, time/blind state, switches/retries and diagnostic maxima. The checkpoint payload is gzip-compressed JSON with a SHA-256 integrity digest; a temporary file is flushed and fsynced before atomic replacement. No pickle. All physics/code/environment/input hashes and settings must match when restarting. The checkpoint prefix, timestamps, temperatures, energy and phase ledgers are verified before resuming; there is no interpolation or reinitialization of physical states. Since BDF is restarted at every boundary interval in G3B already, internal solver-history preservation is not needed across those boundaries.

By default, save after every 24 simulated hours (24 hourly or 144 native intervals) and at completion. `--checkpoint-hours 4` saves more frequently, at higher I/O cost. Interrupt with Ctrl+C; run the same command later. Only work after the last successfully written checkpoint is lost. A corrupted or mismatched checkpoint is rejected, not silently deleted. Never launch two processes for the same case simultaneously. Completed cases are validated and published by the existing atomic case driver; the checkpoint is deleted only after completed-case validation. If interruption precedes the first checkpoint, that case starts from the beginning. This cannot recover previously interrupted G3B runs; applies only to new G4 runs.

Exclude generated outputs from Git:

```powershell
Add-Content .git/info/exclude "/validation/annex58/experiment1/qualification_g4/"
```

Do not exclude the compact audit JSONs, unless project policy requires it. Do not commit the raw source archive or generated prediction tables.

## Development checks

`--self-test` runs native-peak detection (including a hidden/stowed state), timestamp rejection, checkpoint checksum and identity rejection, and the previous scorer fixtures. Optional `--restart-test` executes four short coupled tests using actual source inputs, including a controlled down/up/down blind schedule fixture. It compares uninterrupted G3B against an interrupted and restarted G4 loop; all four files and reports were identical in local development. An independent full-schema synthetic cache test using real observation tables and deliberately prescribed 0.5 K errors/0% heating error passed; these synthetic values are not model predictions. Completed-case atomic publication and reuse passed a short test. Local development used a provenance-only E3A fixture tied to regenerated inputs, not the user's Windows caches. Full G4 runs have not been executed. The reference JSON reports short restart results only.

## Remaining physical and validation limitations

The model does not resolve measured local crack distribution, detailed thermal bridges or spatial surface gradients, actual frame/shutter thermal masses, independent window-temperature targets or spectral radiometry. G3B has residual heat-demand underprediction and house/room-specific errors. Numerical qualification cannot remove these physical uncertainties. Freeze the candidate once the numerical screens and residuals are documented; transfer only appropriate verified physics to FZK-Haus, with separate geometry/boundary checks and spectral LWIR verification. Empirical scores from inspected houses do not establish held-out validation or IR camera accuracy.
