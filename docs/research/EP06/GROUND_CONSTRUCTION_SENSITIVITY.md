# EP06-F2D — Floor and soil conduction sensitivity

## Scope and input evidence

Read-only civilian residential heating study. The F1 audit identifies six paths for one 200 mm reinforced-concrete slab, 101.3856 m², baseline equivalent U=0.4 W/m²K and lumped capacity 42.581952 MJ/K. The baseline is not changed. The actual soil and floor insulation are unknown.

Use the existing reinforced-concrete candidate (k=1.7 W/mK, density=2500 kg/m³, cp=840 J/kgK), and the mineral fibre reference already used in F2A (k=0.035, density=30, cp=1000). Compare bare slab and an additional hypothetical 80 mm insulation layer on either side. The two insulated cases are 280 mm thick and have identical resistance and mass. A fixed combined room-side resistance of 0.17 m²K/W is assumed. The three synthetic soils (k, volumetric capacity in MJ/m³K) are S1=(0.8,1.5), S2=(1.5,2.0), S3=(2.5,2.5); these are sensitivity inputs only, not site measurements or named soil classes.

## Method

For exp(i omega t) forcing with unit room-air amplitude, define gamma=sqrt(i omega rho cp/k), skin depth delta=sqrt(2 k/(omega rho cp)). Semi-infinite soil has input admittance k gamma. A finite soil column with fixed deep temperature has input admittance k gamma / tanh(gamma D). Propagate the load admittance through each overlying layer using Y_in=(Y_load+k gamma tanh(gamma d))/(1+Y_load tanh(gamma d)/(k gamma)), then apply the room film Y/(1+R Y). This analytical reference is separate from the cell-centred FVM used in the existing slab benchmark. FVM is solved with a complex tridiagonal banded linear solve at 8, 16, 32, 64 cells per slab layer and per soil skin depth, for a soil depth of 8 delta. All flux phasors are downward-positive. The integrated storage rate is i omega sum(C T), so room flux minus soil interface flux equals slab storage rate; interface flux minus deep flux equals soil storage rate. Magnitudes do not add arithmetically because phases differ.

Two periods (24 and 8760 h), three slabs, three soils: 18 cases, 72 meshes. Acceptance: finest complex admittance error <0.01 W/m²K; observed mesh order 1.7–2.3; energy residual and steady finite-column error <1e-8; 8-delta finite-domain difference from semi-infinite reference <1e-5 W/m²K and no larger than the 4-delta error (roundoff allowance 1e-12).

Local run on archived F1 audit: all gates pass, max finest error 1.487e-4 W/m²K, order 1.99835–2.00000, max energy residual 5.255e-13 W/m², max finite-column steady error 6.359e-13 W/m²K, max 8-delta truncation difference 1.606e-7 W/m²K. Windows execution pending.

## Execute from repository root

```powershell
.\.venv-ep06\Scripts\python.exe `
    geometry/scripts/benchmark_ep06f2_ground.py `
    --output geometry/reproducibility/ep06f2/ground_constructions.json
```

Uses F1 audit and materials with hash check; requires existing F2A helpers, slab FVM, NumPy and SciPy. Does not overwrite output or modify existing source files. Expected `PASS_hypothetical_floor_soil_benchmark_not_building_validation`.

## Interpretation

For S2, daily room admittance is 4.587678 (bare), 4.745936 (insulation below), and 0.407185 (insulation above) W/m²K. Daily slab-to-soil flux magnitudes are 1.145468, 0.060855 and 0.099502 W/m² for a 1 K room perturbation. Thus the large room-side response with insulation below predominantly represents storage, not heat transmitted to the soil. At 8760 h the room admittances are 0.713242, 0.307870, 0.288130 W/m²K. These are perturbation responses, not annual energy totals. A steady 1D column changes conductance arbitrarily with depth: for S2 bare slab and depths 1, 3, 10 m the values are 1.047873, 0.437130, 0.143796 W/m²K. Do not equate any of these to the BIM declared ground U or fit a depth to it. A true ground model requires lateral/perimeter geometry, soil properties, foundation boundary conditions, moisture assumptions and separate verification. No solar, thermal bridges, moisture, structural design or whole-building validation is included.
