# Changelog

## 0.2.0-rc1 — research candidate

- Reorganize the project overview around civilian building thermodynamics and experimental thermography.
- Document EP07–EP11 development-workspace evidence, remaining empirical errors and release gates.
- Consolidate building solvers, frozen fixtures, audit reports, spectral LWIR and native Unreal plugin source, and the independent P1 laboratory.
- Record 271 passing Python tests and one optional skip from an independent local Windows checkout; verify 210 selected file digests.
- Add benchmark figure, reproduction guide and third-party notices. Original data archives and new Unreal binary assets remain external.
- Candidate scope: full empirical replay, fresh native Unreal build and radiometric calibration remain outstanding.

## 0.1.3-rc1

- Add P1 civilian observation record-quality checker and nine tests.
- Add source-only Unreal editor automation test for building playback.
- Clarify legacy camera assumptions and component timing limits.
- No new physics or sensor models; no new measurements or Unreal build claims.

## 0.1.2-rc1

- Rename public project to ThermoScene.
- Add building-temperature DataTable export, Python data checks and uncompiled Unreal plugin source.
- Add P1 instrument inventory, observation template and staged project scope.
- No changes to existing physical models or simulation results.

## 0.1.1-rc1

- Add five analytical regression cases for civilian building-envelope heat transfer: conservation of
  layer heat capacity and resistance across three discretisations, zero-gradient equilibrium,
  and insulated thermal mass with prescribed heat input.
- Document the boundary between numerical verification, synthetic examples, component benchmarks,
  and experimental validation in `docs/VERIFICATION_EVIDENCE.md`.
- No changes to the thermal solver, scene rendering, camera model, or existing simulation results.

## 0.1.0

- Initial thermal model, synthetic demos, calibration study, C++ core and engine export.
