# Windows regression — 12 December 2026

The release-review working tree was tested before staging, based on Git commit `a5b25cd87c16436be2bf5edbd190b5b77286a000` with the selected source and all six frozen fixtures imported. Python 3.10.0, Windows x64. Command: `python -m pytest -q` (OpenBLAS and OMP thread counts set to 1; Matplotlib Agg backend).

```text
271 passed, 1 skipped in 723.20s (0:12:03)
```

Exit code 0. The optional archived-evidence integration check is not required for the normal repository regression run. No failures or errors were reported. The report is a development-workspace result, not a fresh-clone, Unreal build, or radiometric validation result. The original qualification archive is kept locally; private absolute paths are not reproduced here.

Six frozen fixture checksums are recorded in [FROZEN_INPUTS.json](FROZEN_INPUTS.json). KIT source terms and Annex 58 dataset attribution must be respected independently of the project code license. Original third-party inputs and generated Unreal binary assets remain excluded.
