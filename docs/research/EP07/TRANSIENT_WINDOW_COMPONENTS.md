# EP07-G3A — Transient window component diagnostic

Status: isolated component numerical verification and experimental-weather sensitivity, **not coupled building validation or empirical window-temperature validation**. Source: Annex 58 Twin Houses Experiment 1, DOI 10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228, CC BY 4.0 as declared by publisher; B2 construction register, C prepared weather, D1 solar, D2 NFRC measured-facade optics, D3 exterior LW and G2B Emmel convection. No ASHRAE material. All existing solver files remain unchanged.

## Run

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
.\.venv-ep06\Scripts\python.exe geometry/scripts/benchmark_ep07g3a_transient_windows.py --root validation/annex58/experiment1
```

Requires existing prepared, solar, glazing and longwave outputs and G2B dependencies. Checks source/manifest and consumed CSV hashes, window mapping, optical balance and interval/phase alignment. `--self-test` runs analytical and independent numerical fixtures without reading data. Writes two generated CSV files to `windows_g3a/` and `audit/Annex58_EP07G3A_transient_windows.json`; rerunning replaces these outputs. Preserve the reference JSON under its separate filename. Exclude `windows_g3a/` from git.

## Model

For each of seven windows, glass and frame are separate per-area chains. State order outside-side pane/frame, inside-side pane/frame, blind. Glass capacity per pane = 0.004 m × 2500 kg/m³ × 750 J/(kg K) = 7500 J/(m² K), from the B2 register. Effective frame capacity 15000 J/(m² K) split equally between two nodes and blind 2700 J/(m² K) are hypothetical, not measured. The latter corresponds approximately to a 1 mm aluminium sheet, not a reconstruction of actual slats. All nodes initially 20°C. Effective resistance = 1/U - 0.04 - 0.13; glass U includes edge conductance once as in E3A, frame uses registered Uf. Closed cavity conductance 5 W/(m² K) retains original extra resistance 0.2 m²K/W. Separate blind over glass and frame, no lateral conduction. When closed the blind is exposed outdoors; when stowed its state is isolated and retained, without energy reset. No actual housing thermal model. Closed frame absorptance .32; open .60 assumed. Glass absorption and transmission from D2, no SHGC addition. Transmitted solar is reported separately, not fed into the prescribed indoor boundary.

Indoor air and effective radiant environment fixed at 25°C for both houses at both resolutions, **not observed room temperatures or G2B predictions**. Indoor sensible h=3 W/m²K, outdoor G2B Emmel coefficient plus 3 W/m²K, no separate film included in the effective core. Incident LW from measured west or ambient proxy otherwise, same as E3B/G2B. Emitted LW is first-order linearized about 293.15 K; indoor irradiation is sigma*Tindoor^4, not full room radiosity. Glass exposed epsilon .837, frame and blind .9. Do not use the low-e coating emissivity as exposed LWIR emissivity. Lumped temperature nodes approximate exposed temperatures; finite pane gradients and spatially resolved frame profiles remain unresolved. No spectral radiance prediction, rain, gas-gap flow or detailed cavity radiation.

For each constant input interval C dT/dt = K T + s. The active subsystem is strictly dissipative, with symmetric similarity transform C^(-1/2) K C^(-1/2); exact exponential and expm1 eigenmode integrals yield endpoints and averages for the affine system. Stowed blind remains constant. Area-specific storage equals integrated outdoor heat input plus absorbed solar minus room heat output. The massless comparator solves the *same* affine system at steady state; it is not the earlier coupled E3A or G2B prediction. Compare hourly and ten-minute endpoints at identical times and blind state, using the separate original measurement series. Neither is the exact instantaneous physical temperature; they are solutions under interval-held forcing.

## Verification

Isothermal equilibrium, steady resistance reference, independently augmented matrix exponential for state/average, half-step composition, stowed/redeployed blind state, finite values and conservation at every actual-data interval. Three hypothetical frame capacities (5000, 15000, 30000 J/m²K) tested under illustrative strong solar step; independently integrate nonlinear emitted LW with Radau for those fixtures. The full actual-weather replay is affine, so the nonlinear fixture is not a full nonlinear error bound. No empirical glazing targets or fitting. Development replay used regenerated archive data with FreeXL, 888 h per house per resolution, 174048 glass/frame intervals in total. Output hashes are local reproducibility evidence, not cross-platform exact-byte acceptance requirements. See retained reference JSON for results.

## Next

G3B: integrate dynamic pane/frame/blind states with the seven-zone implicit network and explicit nonlinear surface radiosity, conserve heat through blind switching, verify massless/steady limiting cases, run native-resolution qualification and compare against G2B. Do not interpret G3A's component temperatures as actual Annex 58 frame temperature predictions. The largest linearized model temperatures exceed 50°C: nonlinear radiation and measured/estimated masses must be assessed before use in an infrared renderer. Full empirical corrections still require uncertainty analysis and independent assessment.
