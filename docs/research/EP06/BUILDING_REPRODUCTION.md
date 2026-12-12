# EP06 software reproduction and qualification — Stage 10

Scope: reproduce the two frozen civilian equivalent-building sensible-energy
scenarios, export interval results, generate the comparative analysis, and audit
the original EP06 reports. This does **not** invoke EnergyPlus, revalidate raw
simulation outputs, or qualify measured demand, continuous thermal comfort or
heating equipment sizing. The two failed setback comparisons remain failed.

## Run the actual Karlsruhe reproduction (PowerShell)

From the repository root, using the existing verified Windows environment:

```powershell
$py = '.\.venv-ep06\Scripts\python.exe'
$out = 'geometry/reproducibility/stage10/' + (Get-Date -Format 'yyyyMMdd-HHmmss')
& $py -m thermoscene.building_reproduction `
    --contract 'validation/energyplus/EP06_network_contract.json' `
    --bim 'geometry/processed/FZK_BIM.json' `
    --scenarios 'docs/research/EP06/scenarios' `
    --weather 'geometry/weather/DEU_BW_Karlsruhe.107270_TMYx.2011-2025.zip' `
    --evidence 'EP06_evidence.zip' `
    --output $out
if ($LASTEXITCODE -ne 0) { throw 'Stage 10 reproduction failed; inspect report' }
Get-Content "$out/reproduction_report.json"
```

A fresh output directory is mandatory. The runner writes both result archives,
the seven-figure comparison archive, the historical evidence audit and a
`reproduction_report.json` containing input/output hashes, each numerical
acceptance gate, qualification scope and result. It refuses to overwrite an
existing directory. If a gate fails after directory creation, the report is
marked FAIL and partial output remains for inspection. The report itself is
not included in its own output inventory. ZIP bytes may differ across runs;
compare the numerical gates and source/input hashes, not the ZIP byte hash
between runs. Output hashes establish integrity, not digital authenticity.

## Frozen regression gates

These are historical ThermoScene outputs, not mapped EnergyPlus results.

| Scenario | Annual heating (kWh) | Peak hourly heating (W) |
|---|---:|---:|
| Constant 20 C, 0.6 ACH, no gains | 19622.721551 | 5819.490675 |
| 20/17 C setback, 0.6 ACH, 2 W/m2 gains | 15429.305316 | 9498.849816 |

Each heating, gain, envelope, ground and ventilation annual component has an
absolute tolerance of 0.001 kWh; peak hourly heating has 0.001 W tolerance.
Both cases must have 8760 hourly intervals, seven zones and periodic
initialization; closure <= 1e-8 K, maximum step residual <= 1e-4 J, absolute
annual balance and storage residuals <= 0.1 J, endpoint deficit <= 1e-7 K,
and absolute annual storage change <= 1e-6 kWh. These are software regression
gates, not new physical validation tolerances. The Stage 8 semantic archive
reader also checks calendar, energy integrals, monthly totals and zone totals.
The comparison must contain exactly the expected changed settings (night
setpoint and internal gains) and 365 recovery hours.

The raw EPW hash and original EP06 evidence ZIP hash are pinned. The frozen
BIM file is pinned byte-for-byte; the network JSON content hash excludes only
`input_sha256` and `matrix_max_absolute_differences`, since two archived
versions differ in those provenance/roundoff-diagnostic fields. The BIM hash
within `input_sha256` is checked separately. Both the raw local contract hash
and the normalized content hash are recorded, not conflated with the archived
historical contract hash. The code does not establish provenance for the
other excluded upstream hashes. Do not repair a mismatch by modifying a hash
or silently changing line endings; recover the original input bytes and check
why the committed copy differs. The audit must match all 26 evidence payloads,
12 reports, 164 recomputed decisions and the frozen disposition matrix.

## Synthetic mode and CI

```powershell
.\.venv-ep06\Scripts\python.exe -m pytest -q tests/test_building_reproduction.py
```

The new workflow `.github/workflows/building-reproduction.yml` runs focused
building consolidation tests under Python 3.10 with a compatible numerical
stack. It is separate from the existing repository CI. The synthetic
end-to-end test builds a constant 0 C dry-bulb fixture, not a physical EPW
weather dataset. Its heating targets are 42715.702025 and 37520.917953 kWh;
it is explicitly labelled `PASS_SYNTHETIC_ONLY`. The original evidence is
optional in this test and a missing original archive is reported as a skip
in Stage 9's optional integration test. The Karlsruhe mode requires both
external inputs and cannot fall back silently. The workflow pins major
numerical/test versions but is not a full transitive dependency lock; the
previously captured Windows requirements file is retained for Windows.
No remote CI execution is implied by installing the workflow.

## Local evidence inventory and release boundary

Keep these original inputs in local archival storage, with their sources and
rights notices, before any public release. The code does not copy or upload
these files. The hashes below identify the copies inspected during development.

| File | SHA-256 |
|---|---|
| `EP06_evidence.zip` | `05830a60b5a090ad1654df2a10851b04e82d2134196b4876de48a684a85f7375` |
| `EP06_psychrometric_evidence.zip` | `ff3c89bfdb17444e2c78a09ed3b761a6ab694b90b3dc6bbd86294a199bf155c3` |
| Karlsruhe raw EPW (member, not archive) | `2f78dc3aa8fe41a35d618fffb22a953013bb0e04da299d855da28e2bdb541e2d` |
| `FZK_BIM.json` | `eae806f3cdd47c014f434bae4565694321acc9740ba998b6759c82b48b5b2f5a` |
| `ThermoScene_EP06_Technical_Report.pdf` | `b4d9c15ebaeaaba691458e5d12df88e70d857dc69c4e8f187f546f821e2b13ec` |
| `ThermoScene_EP06_Report_Source.zip` | `fec6e5d7a8a3d0a51d7389ef21a2f014f5fe104dabdb171201dc4bc142fe1175` |

Also retain the locally generated `EP06_wetbulb_closeout.json` containing
standalone API reproduction, the psychrometric report addendum and audit
scripts, the original weather ZIP and source attribution, the EP06 runner
snapshots and reports, Stage 10 output, and a dependency freeze. The exact
Windows API closeout JSON was not available to the development environment;
record its local hash rather than substituting the earlier partial analysis.
The original evidence archive includes 13 runner snapshots; the original
report data and scripts remain frozen. Raw EnergyPlus output directories,
editor settings, backup scripts, local virtual environments and unfinished
laboratory code are not part of this software update. Do not use blanket
`git add`. Review source redistribution rights and paths before publication.
In particular do not push the existing branch with imported Unreal assets
until their redistribution rights and prior history have been resolved.

Before claiming clean-checkout reproduction, test the exact committed source
on a separate local checkout with the same input bytes. A successful local
working-tree run does not demonstrate that the fresh checkout or hosted CI
works. Failed historical benchmarks are not waived by any software pass.
