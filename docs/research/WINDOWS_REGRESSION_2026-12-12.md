# Windows regression — 12 December 2026

The release-review working tree was tested before staging, based on Git commit `a5b25cd87c16436be2bf5edbd190b5b77286a000` with the selected source and all six frozen fixtures imported. Python 3.10.0, Windows x64. Command: `python -m pytest -q` (OpenBLAS and OMP thread counts set to 1; Matplotlib Agg backend).

```text
271 passed, 1 skipped in 723.20s (0:12:03)
```

Exit code 0. The optional archived-evidence integration check is not required for the normal repository regression run. No failures or errors were reported. The report is a development-workspace result, not a fresh-clone, Unreal build, or radiometric validation result. The original qualification archive is kept locally; private absolute paths are not reproduced here.

Six frozen fixture checksums are recorded in [FROZEN_INPUTS.json](FROZEN_INPUTS.json). KIT source terms and Annex 58 dataset attribution must be respected independently of the project code license. Original third-party inputs and generated Unreal binary assets remain excluded.

## Independent checkout

Commit `a748e6113da42bd64b07bfd1be2613a0990b7544` was cloned locally with `--no-hardlinks --config core.autocrlf=false --branch release/building-lab-review`. The checkout was clean. The same Python environment and thread/backend settings were reused.

```text
271 passed, 1 skipped in 709.82s (0:11:49)
```

All 210 selected source/reference paths matched the qualified hashes. One deliberate trailing-whitespace removal in `geometry/scripts/assess_ep07g2a_leakage.py` was reconstructed independently from the authenticated original; Python AST equality and exact corrected bytes in both checkouts were confirmed.

- Original SHA-256: `96f04a071fd44e92095b68bb194dc27a944c57ead8d21f4a3cb19bff5d8b0e74`
- Corrected SHA-256: `bb98df7f6750fa7b4d9fe9cea34e4903e13eaddea643055554b17df5a835662f`

The [qualified source manifest](QUALIFIED_SOURCE_SHA256.json) records the corrected digest. This verifies the committed source checkout with the existing environment, not a fresh dependency installation or a fresh Unreal build.
