# Research candidate — reproduction guide

**Status:** source-only research candidate. Independent Windows checkout regression passed using the existing Python environment; full empirical replay and native Unreal rebuild remain unverified.

## Core software

Install Python 3.10 or 3.11 in a separate environment, then `python -m pip install -r requirements.txt` and `python -m pytest -q`. The original baseline and building regressions must pass together. The original EP06 evidence archive is optional for the archived-evidence integration test; its absence is reported as a skip. Do not waive failed tests.

The six frozen FZK fixtures used by the building suite are listed in `docs/research/FROZEN_INPUTS.json`. Preserve their exact bytes (including BOM and line endings). The network contract's normalized content digest and BIM byte digest are also enforced by `thermoscene.building_reproduction.preflight`. See [third-party notices](THIRD_PARTY_NOTICES.md) for source terms and exclusions. Raw benchmark observations and weather archives remain external inputs; generated prediction caches are not distributed. The original full EnergyPlus output archive is not included.

## Research workflows

- [EP06 building reproduction](EP06/BUILDING_REPRODUCTION.md): synthetic reproduction and historical evidence audit. The original weather/evidence archives are needed for Karlsruhe mode.
- [EP07 benchmark qualification](EP07/FINAL_CANDIDATE_QUALIFICATION.md): obtain Annex 58 Experiment 1 from the cited DOI; prepare the expected directory structure and upstream model inputs/caches. Install `xlrd` for legacy workbook parsing. The full empirical replay and refinement campaign is not a short CI test.
- [EP08 IFC compiler](EP08/IFC_THERMAL_NETWORK_COMPILER.md): acquire attributed original IFC and regenerate required geometry audits; use `shapely==2.1.2` for the constrained triangulation path and install IfcOpenShell for tessellation. The later workflow uses generated intermediate products. A complete new-checkout replay of EP08–EP10 has not yet been established.
- [EP10 Unreal playback](EP10/STANDALONE_SURFACE_PLAYBACK.md): follow the export and material setup after generating the payload. The later plugin builds and data comparisons were observed in the development workspace; new-checkout build and GPU appearance checks are pending. New maps/assets are intentionally not included in this source-only import.
- [P1 laboratory](../../P1Lab/README.md): portable synthetic protocol checks and Windows lab setup.

## Evidence and data

![Annex 58 benchmark comparison](figures/annex58_comparison.png)

Source: `validation/annex58/experiment1/audit/Annex58_EP07G4A_consolidated.json`. Hourly versus hourly is the like-for-like comparison; 10-minute results are shown separately. Both houses were inspected during development. Remaining heating-energy bias is deliberately shown. Data: IEA EBC Annex 58 Experiment 1, DOI [10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228](https://doi.org/10.15129/8a86bbbb-7be8-4a87-be76-0372985ea228). Earlier workstream documentation retains its historical status and may predate later execution evidence. Consult the current [evidence register](RESEARCH_EVIDENCE.md) and [release gates](RELEASE_QUALIFICATION.md).
