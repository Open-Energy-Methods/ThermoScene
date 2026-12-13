# Building simulation result archives — schema 1

This additive interface calls the unchanged Stage 6 sensible-energy simulation.
The original JSON-only CLI and research benchmarks are retained. The export
is a ZIP archive, not a new numerical or experimental validation.

## Command (Windows, repository root)

```powershell
$py = '.\.venv-ep06\Scripts\python.exe'
& $py -m thermoscene.building_results `
    --contract 'validation/energyplus/EP06_network_contract.json' `
    --bim 'geometry/processed/FZK_BIM.json' `
    --weather 'geometry/weather/DEU_BW_Karlsruhe.107270_TMYx.2011-2025.zip' `
    --expected-station 107270 `
    --expected-epw-sha256 '2f78dc3aa8fe41a35d618fffb22a953013bb0e04da299d855da28e2bdb541e2d' `
    --config 'docs/research/EP06/scenarios/constant_20_ventilation.json' `
    --output 'geometry/reproducibility/stage7/constant_20_ventilation.zip'
```

Use a new output path on each run. No existing results are overwritten. The
command reruns the consolidated Python model; it does not invoke EnergyPlus.
The second scenario `night_setback_gains.json` uses the same inputs with a
separate output filename. For the two hourly annual seven-zone cases, expect
8,760 building interval rows, 61,320 zone interval rows and 12 monthly rows
(excluding CSV headers).

## Archive layout

- `summary.json`: schema version, full resolved simulation configuration, zone
  IDs and volumes, initial/final thermal state, summary and monthly aggregates,
  scope and time conventions. The CLI includes weather metadata, raw EPW and
  archive digests, configuration/BIM/network digests, effective previous
  ventilation temperature and Python/NumPy/SciPy versions and seven module hashes.
- `intervals.csv`: zero-based interval index, nominal calendar start/end,
  duration, outdoor boundary temperatures, building mean heating W and the six
  signed energy ledger fields in J.
- `zones.csv`: interval index and IFC zone ID; endpoint temperature, endpoint
  target, endpoint deficit, interval mean heating W and delivered heating J.
- `monthly.csv`: month number and six energy fields in kWh. Header only for
  periods other than a complete 8,760-hour nominal year.
- `manifest.json`: exact payload SHA-256 digests and byte lengths. The verifier
  checks the member inventory and CRC and hashes. The manifest is not a digital
  signature, nor does it independently attest physical accuracy.

## Interpretations and limitations

Temperature samples are at the interval **end**, not time averages. Peak
interval heating is a maximum of mean heating powers, not an instantaneous
HVAC peak. Calendar labels start at 2001-01-01 midnight in local standard time;
they do not identify actual observation dates. Loss integrals are signed,
positive outwards; storage is positive when the stored energy increases.
No experimental validation, equipment sizing qualification, or change to the
failed setback transient comparisons is implied. Export currently buffers
CSV contents in memory and is aimed at hourly or modest subhourly runs; large
minute-resolution annual archives may require a future streaming exporter.
The Python function accepts caller-supplied provenance; the CLI generates it
from loaded inputs and module files. Source hashes are byte hashes and can
change with line endings. Archive integrity is not proof of authenticity.

## Verify an archive without simulation

```powershell
.\.venv-ep06\Scripts\python.exe -c "from thermoscene.building_results import verify_archive; x=verify_archive('geometry/reproducibility/stage7/constant_20_ventilation.zip'); print(x['interval_count'], x['summary']['heating_kWh'])"
```

## Tests

```powershell
.\.venv-ep06\Scripts\python.exe -m pytest -q tests/test_building_results.py
```

Tests cover exact CSV float round trips, time labels, monthly aggregation,
zone heating totals, nonfinite and inconsistent results, archive tampering,
exclusive output creation, actual FZK-Haus contract export, and an annual
synthetic EPW CLI run. These are export and software regression tests.
