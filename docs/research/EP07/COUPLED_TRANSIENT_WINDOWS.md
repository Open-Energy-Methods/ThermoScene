# EP07-G3B: Coupled transient window states

## Scope and reproducibility

This standalone Annex 58 Experiment 1 research driver extends G2B. It leaves all previous scripts, source data, and prediction caches unchanged. It requires the complete G2B `emmel_natural3` result and locally reproduced G3A report. Input/script identity, prediction checksums, observation provenance and interval alignment are checked. The original source is the CC BY 4.0 dataset, DOI 10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228. No measurement targets enter the prediction; prescribed heater inputs in dynamic phases are not predictions. No parameter fitting or empirical accuracy gates.

## State mapping and equations

For each of seven windows, glass and frame are treated as separate areal components. Each has an outer-side and inner-side lumped thermal state and a blind state, even where the blind is never deployed. This adds 42 states: 28 pane/frame-side states and 14 blind-area proxies. At 16 cells per solid layer, there are 2769 thermal states, 95 algebraic surface unknowns and 25 local integration ledgers/probes (2794 integrated states). The 123 existing surface IDs are retained for output compatibility: 28 now expose dynamic states. The original entrance glass insert remains massless. `window_mapping_open` and `window_mapping_closed` in each case report specify the state identities; the legacy case manifest's generic surface mapping is inherited from E3A, not a new window-state inventory.

The original G2B matrices are constructed separately for open and closed south blinds. The 14 window massless core links are removed. A new conservative state-state conductance A/(1/U_ref - 0.17) joins the two window component sides, retaining the glass-edge term already contained in U_ref. A closed blind connects to the outer side by 5 A W/K. Glass side capacity is 7500 A J/K from the source pane thickness, density and heat capacity; assumed total frame capacity 15000 A J/K split equally, blind proxy capacity 2700 A J/K. No reference film is added to the core. On closed south windows the exterior surface ID follows the blind proxy; on open windows it follows the outer pane/frame side. Indoor surface IDs follow inner-side states. The stowed blind has zero heat exchange and retains its state on deployment, with no reset. Its stored energy remains in the total energy ledger. Separate glass-area and frame-area blind proxies do not exchange laterally; no housing exchange or movement work is represented.

For dynamic surface set d, the algebraic surface vector is constrained by s_d = T_window. On all other rows, solve R_a = D s + H T + external forcing + absorbed radiant heat + L s^4 = 0 by Newton. The residual R_d is not zeroed; it is the net power to the corresponding dynamic state. Add it to the conservative core/cavity conductance terms and divide by capacitance. Thus interior convection and nonlinear multi-room radiosity act directly on inner-side states, and exterior convection and emitted longwave act on the currently exposed state. The original solar partition is retained; closed outer-pane absorption is moved from the exposed proxy to the pane state, without changing total absorbed energy. No additive SHGC. G1 bridges, G2A pressure network, and G2B Emmel convection remain active. Interior shortwave/radiant heat remains the original area-weighted approximation. Implicit differentiation of the reduced algebraic solve provides the analytic thermal/probe Jacobian; existing air network derivatives use centered finite differences. Interval-local integrated ledgers and heater-bound retries are inherited from F2B.

Outputs include all original room/wall probes, existing surface endpoints, 56 window endpoint columns (outer, inner, blind and exposed for each of 14 components), and signed window-storage change. Output checks confirm the exposed mapping and continuity of insulated stowed states. Whole-system integrated conservation includes all 42 added states. Instantaneous window residual checks verify conservative core/cavity accounting; they are not independent integrated window flux measurements. Dark frozen-fabric steady reduction to G2B checks the effective resistance network, not the empirical validity of the steady U-values.

## Execution

From the repository root (PowerShell):

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
.\.venv-ep06\Scripts\python.exe `
    geometry/scripts/assess_ep07g3b_coupled_windows.py `
    --root validation/annex58/experiment1 `
    --archive validation/annex58/experiment1/source/Supplementary_files.zip `
    --minutes 60
```

Optional `--smoke` executes only the first two hours per house, in a separate cache. Full results reside under `windows_g3b/hourly_n16_transient/{N2,O5}` with a report at `audit/Annex58_EP07G3B_60min.json`. After completing the hourly case, rerun with `--minutes 10` (not `--smoke`) for native forcing; it requires the completed hourly G3B case and adds common-hourly temperature and matched exposed-window endpoint comparisons. Native versus hourly G2B is explicitly mixed physics/resolution; G3B versus G3B is the within-model resolution diagnostic. Observation masks and phase roles are unchanged from F1. Cases are atomically published using E3C; completed cases may be reused when identities match, interrupted house cases restart. No within-case checkpoints. Exclude `windows_g3b/` and `windows_g3b_smoke/` locally from Git. Report hashes are machine-specific; do not overwrite source-qualified Windows reports with the local smoke reference.

## Limitations

The full coupled 888-hour run and native mesh convergence have not been performed in development. The local smoke reference uses regenerated original inputs plus an explicitly local E3A provenance fixture, not a qualified full-building cache. Full comparison against the user's G2B cache must run on Windows. The assumed thermal masses are not measured; no detailed frame profile, multiple pane nodes through thickness, spectral emissivity, separate gas-gap radiation/convection, real blind housing, local surface roughness, or view-factor refinement. Window temperatures are lumped physical proxies, not validated LWIR radiance. No independent window-temperature observations. The driver is a research candidate and is not production solver integration. Hourly results cannot establish ten-minute numerical qualification.
