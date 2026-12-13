# EP06-F2C: Roof and intermediate slab construction sensitivity

## Scope and evidence

The F1 audit identifies two active roof paths (123.737713 m², U = 0.3 W/m²K) and seven intermediate slab paths (84.859374 m², U = 0.5 W/m²K). Both use a 200 mm layer of unresolved IFC material 59294 (`Solid 397409098`) and are resistance-only in the frozen EP06 model. The seven intermediate paths belong to one physical slab; their areas are counted once. This benchmark does not identify the actual material or modify the qualified network.

## Hypotheses

Four assemblies per family: homogeneous reinforced-reference concrete; effective homogeneous U-matched material using cast lightweight concrete's volumetric heat capacity; reinforced-reference concrete with mineral-fibre insulation on side B; and the same layers reversed. Reference properties are reused from the F1 register and F2A (mineral fibre: k=0.035 W/mK, density=30 kg/m³, cp=1000 J/kgK). The effective conductivity is fitted, not measured. Two-layer thicknesses are fitted to 200 mm total thickness and the declared U-value with the reference films. They are mathematical sensitivity cases, not structurally assessed designs.

Side A is the lower/indoor side and B is the upper/outdoor or adjoining-room side. The reference combined boundary resistances (m²K/W) are (0.10, 0.04) for roofs and (0.10, 0.10) for intermediate slabs. Alternate values are (0.17, 0.04) and (0.17, 0.17). These are illustrative upward-like and downward-like fixed assumptions, not a normative compliance calculation or direction-dependent convection algorithm. The alternate cases keep the layer thicknesses fixed. Real roof inclination and changing flux direction are not represented.

## Numerical method

Reuse F2B's two-boundary analytical transfer matrix and cell-centred finite-volume discretization. Both boundary fluxes are positive into the material. The complex admittance is calculated at a 24-hour period, with a 1 K side-A temperature phasor and zero side-B perturbation. Report the full matrix, steady conductance, areal heat capacity and a hypothetical area-scaled capacity inventory. The latter is not accessible thermal mass or an annual demand prediction.

For each of 16 assembly/film combinations use 8, 16, 32, 64 cells per layer. Gates: steady conductance error <1e-9 W/m²K; harmonic conservation residual <1e-8 W/m²; reciprocity error <1e-9 W/m²K; final matrix error <0.01 W/m²K; observed order between 1.8 and 2.2. The continuum is reciprocal and passive. Reversal checks swap both layers and films. Fitted U and total thickness are checked at 1e-12 absolute tolerance. The material-register hash must match F1.

## Run (repository root)

```powershell
.\.venv-ep06\Scripts\python.exe geometry/scripts/benchmark_ep06f2_horizontal.py --output geometry/reproducibility/ep06f2/horizontal_constructions.json
```

Requires the existing F1 audit JSON, material register, F2A and F2B scripts, and slab FVM utilities. Outputs are exclusive-create; use a new path for reruns. No new dependencies. Expected status: `PASS_hypothetical_horizontal_benchmark_not_building_validation`.

## Interpretation

For the reference films, the roof pair has U=0.3 W/m²K, areal capacity 192.482342 kJ/m²K, and side-A admittance 7.136256 versus 0.318454 W/m²K. The intermediate pair has U=0.5 W/m²K, areal capacity 295.551351 kJ/m²K, and side-A admittance 7.271564 versus 0.542217 W/m²K. The alternate films alone reduce the matched U-values to 0.293829579 and 0.467289720 respectively. These are prescribed-boundary sensitivity results, not heating equipment sizing, actual construction identification or whole-building validation. No solar, moisture, thermal bridges, finishes, or ground heat transfer is represented. The qualified baseline and historical EnergyPlus acceptance results remain unchanged.
