# EP07-G1 — Incremental thermal bridge sensitivity

Status: development smoke tests passed; full 888-hour physical variant and empirical comparison pending Windows execution. This is a new scenario, not a calibrated or numerically qualified replacement for the frozen hourly baseline.

## Source and allocation

Paul Strachan and Ingo Heusler, *Empirical Whole Model Validation Modelling Specification*, Twin_House_1 v6, 20 May 2014, section 3.7, Tables 4a–d and window installation coefficients; supplementary `thermal_bridge_drawings.pdf` (pp. 1–2), `THERM_PSI_tab.ods`, dataset DOI 10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228, CC BY 4.0 as declared by publisher. B1 candidate dimensions and B2 transcribed coefficients used without fitting. Archive SHA and B2 source file hashes are checked. The internal wall–floor drawing has room-side 20 C and cellar-side 10 C reference temperatures; ODS external floor/ceiling reference has room 20, outside 0, cellar/attic 10 C and normalizes excess by 20 K. A scalar external psi cannot identify a multi-boundary conductance matrix. The two optional allocations are reference-equivalent hypotheses, not rigorous bounds. Unmatched west EPS/mineral-wool cases and mixed corners omitted.

Default `mapped`: internal wall–floor lengths deduct six nominal opening widths (0.935 m), ceiling lengths retain full clear overlap. Equal conductance allocation to two adjacent rooms, only one total psi*L per physical junction. v6 floor and ceiling coefficients; alternative ODS floor values retained. Door threshold geometry unresolved. Installation sill/lintel/reveal lengths from B1 without housing; these psi values are distinct from the existing glass-edge psi, and are analogues from DIN rather than measurements of this installation. No entrance installation coefficient invented. Column positions not mapped and excluded by default. Gross lengths, ODS coefficients, area-weighted columns and external reference allocation scenarios selectable separately; no combined scenario fitted to the observed discrepancy.

| Category | Mapped H (W/K) | Destination |
|---|---:|---|
| Internal wall–floor | 6.762690 | Cellar |
| Internal wall–ceiling | 4.587865 | Attic |
| Window sill | 1.484000 | Outdoors |
| Window lintel | 0.530000 | Outdoors |
| Window reveals | 1.857600 | Outdoors |

`spec_full`: floor 8.504595 W/K; `ods_net`: floor 5.842440 W/K; `columns`: adds 2.332 W/K floor and 1.744 W/K ceiling distributed by room area (hypothetical allocation). `ext_outdoor` / `ext_adjacent`: additional reference loss 104.9923 W for N/E/S clear wall floor and ceiling junctions, at the reference gradients 20 K and 10 K. In the first scenario assign all excess to outdoor (5.249615 W/K); in the second assign all to cellar/attic (10.499230 W/K). Neither is a measured or uniquely identified actual path. No extrapolation to west, gaps, corner or entrance. Do not sum across destinations as a single outside UA.

## Integration and accounting

For each room i and boundary b use q_i = sum H_ib*(T_b - T_i), signed positive inward. This is an additive steady air-to-boundary path whose reference films are implicit in the source coefficient. It does not resolve local multidimensional junction storage, actual junction surface temperatures, or local convection/radiation split. Existing opaque/window/airflow heat-transfer equations and F2B wall probes unchanged. The additional term is inserted into the *actual* probe RHS and its analytical Jacobian, not an unused inherited RHS. Initial development test revealed that an override of `replay_rhs` was bypassed by F2B's explicit super call; corrected by overriding `rhs_probe` and `jac_probe`; regression gate checks actual temperature trajectory differs. No old scripts edited.

To preserve legacy ledger checks, `boundary_convection_kWh` includes the bridge contribution in these variant outputs only. `bridge_signed_kWh` and `ordinary_boundary_convection_kWh` are an exact split of that combined column, not additional terms. Bridge integral is computed from interval-average air temperature and constant boundary, independently verified against the sum of individual paths. Report includes category and phase signed energies, whole-building storage closure, local wall storage closure, and comparable room/heat/wall scores using F1/F2B. Observation files are opened only after the new predictions complete. Legacy baseline and F2B reports/checksums are checked; original predictions read only. The new physical variant needs its own numerical qualification before accuracy claims; do not treat these data as an independent holdout.

## Run

From repository root (existing E3C mesh and F2B output caches required; no new dependencies):

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
.\.venv-ep06\Scripts\python.exe `
    geometry/scripts/assess_ep07g1_bridges.py `
    --root validation/annex58/experiment1 `
    --archive validation/annex58/experiment1/source/Supplementary_files.zip `
    --variant mapped
```

Optional `--smoke` runs 2-hour local tests in a separate directory without requiring full baseline outputs. Full run reuses completed new cases if provenance matches. Run one variant at a time; no reason to execute all alternatives before inspecting the mapped result. Output `audit/Annex58_EP07G1_mapped.json`, generated CSVs under `bridges_g1/hourly_n16_mapped/{N2,O5}`. Status `PASS_G1_bridge_sensitivity_scoring_accuracy_not_qualified`. Do not modify previous scripts or caches. Exclude generated `bridges_g1/` and `bridges_g1_smoke/` from git.

## Development smoke

Actual regenerated Annex 58 inputs, first two hours per house, 16 cells/layer. A local provenance fixture (E3A reference with regenerated input hashes) used rather than the Windows qualification file. Mapped scenario N2 heating +0.234436 kWh, O5 +0.213708 kWh; maximum air endpoint differences 0.142301 and 0.134054 K. Integrated energy residual max 6.914e-6 J in these four intervals; wall residual max 6.470e-7 J/m2; independent bridge ledger error 1.388e-16 kWh. Additional isolated one-hour ROLBS tests (uniform 25 C, not continuous state) checked open/closed blind configurations and measured powers. Maximum combined short-test energy residual 1.980e-5 J. The new variant is not scored on the complete experiment here. Full-cache reuse and comparison with Windows F2B outputs remain to be tested. No empirical fitting or claim of improved accuracy from the first two hours.
