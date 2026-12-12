# EP06-F1 — Residential construction data audit

The qualified numerical baseline is commit `2a81c5da685f4f4b1088be86a5a72ca4153961d7`. This audit is additive and read-only with respect to the solver, BIM and existing network contract. Its PASS status refers to inventory consistency, not physical validation.

## Run from the repository root

```powershell
.\.venv-ep06\Scripts\python.exe geometry/scripts/audit_ep06f1_constructions.py --output geometry/reproducibility/ep06f1/construction_audit.json
```

The output must not already exist. Use another output path on rerun. The script uses the Python standard library and three existing JSON files: the BIM extract, EP06 network contract and material candidate register. It checks BIM and material byte hashes against the original contract, source IFC provenance, unique element/path IDs, declared U-values, H=UA, linked boundaries and layer thicknesses. It counts internal paths once. The result lists every active path and its known layers, retaining unknown layers as unknown.

## Archived-data result

52 paths connect to 33 unique physical IFC elements. 69 of 81 boundary records are represented by active paths; 12 records are excluded by the baseline. 36 paths have explicit single-layer definitions, 16 have no explicit layer set. All six material records have missing or nonpositive thermal properties. No physical construction is qualified as measured or fully specified.

The two wall families use the same IFC material ID. Under the earlier illustrative film resistance sums of 0.17 and 0.26 m²K/W respectively, their declared U-values imply homogeneous conductivity of 0.128755 and 0.590164 W/(m K). A single homogeneous conductivity cannot match both with those assumptions. Candidate-property comparisons are scenario sensitivities only. No additional insulation, material identity or calibration is inferred.

## Next physical modelling gate

Keep three things separate: source IFC declarations, assumed/reference materials and inferred equivalent properties. Establish physically plausible *alternative* construction scenarios using documented reference values, with explicit film assumptions and U-value closure. Do not equate ground-slab U with the resistance of a concrete layer alone. For openings, retain effective U until frame/glazing/door assembly data are available. Roof and intermediate slab material IDs do not identify their thermal composition.

Before replacing a baseline path, verify construction resistance and areal capacity, document the assumptions, test a one-dimensional conduction case, and retain the original contract for direct regression. No new EnergyPlus simulations or solver changes are part of F1.

## Verification scope

The audit was executed against the supplied BIM and material register and both archived contract variants; the physical path-level results agreed. Five deliberately malformed contract cases (U, H, boundary coverage, duplicate path ID, BIM hash) were rejected. Windows execution and byte hashes of the local material register still require confirmation. This is not a new EnergyPlus validation, building measurement or hosted CI run.
