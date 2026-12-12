# EP08A — source handoff and EP07 freeze

Purpose: verify all eight saved G4 numerical screens without integrating any thermal equations, then capture the actual FZK-Haus IFC and available geometry/Unreal source from the current worktree. This is an evidence handoff, not a FZK-Haus simulation or validation.

From the ThermoScene repository root, using the same Python environment that ran G4:

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
.\.venv-ep06\Scripts\python.exe geometry/scripts/prepare_ep08a_handoff.py
```

The script verifies the original Annex 58 source checksum, report identities, source and input hashes, prediction cache checksums, finite values and conservation gates. It recalculates the phase and full-period comparison metrics for the eight mesh/tolerance refinements and checks the original thresholds. It does not rerun or rewrite the EP07 predictions. It requires the same Python/NumPy/SciPy/platform identity used to run G4.

Default input: `geometry/source/AC20-FZK-Haus.ifc`. Override with `--ifc` if the local path differs. Optional `--unreal-audit <path>` includes CSV/JSON exported from the existing Unreal ThermoSceneAudit folder. Default output is `ThermoScene_EP08A_handoff.zip` in the parent directory of the repository. `--output` overrides that path. Existing output is not overwritten.

The archive contains the selected IFC, text source and report files under geometry and unreal (tracked and nonignored untracked, at most 10 MiB each except the selected IFC), five selected EP07 audit JSONs, and an archive manifest with SHA-256 per file, worktree branch and HEAD and numerical freeze evidence. It does not include raw Annex 58 measurements, replay caches, binaries, assets, Saved folders, credentials or other project directories. Review its contents before sharing; optional Unreal audit records may contain local paths. The selected file contents reflect the worktree, not necessarily the HEAD commit. The collector does not establish IFC license or publication rights.

The next implementation is a geometry-driven thermal surface and adjacency graph using IFC GUIDs, explicit area accounting and material provenance. Annex 58 numerical qualification is specific to its configuration; the FZK-Haus model requires its own tests. The IFC geometry is not yet a qualified thermal network. No material values, air leakage, weather, glazing parameters or heater loads should be copied from Annex 58 merely because the numerical method was screened there.

Development check: `--self-test` exercises rejection of a failed phase gate and archive creation with synthetic source/report files in a temporary Git repository. The real Windows caches and FZK-Haus IFC were unavailable in the development environment; the full freeze verification and collection must run locally.
