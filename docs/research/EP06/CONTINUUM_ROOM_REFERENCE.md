# EP06-F4A — Independent continuum room reference

## Scope

Verify the F3B hypothetical civilian single-room sensible energy balance against a mesh-free solution of the one-dimensional constant-property multilayer heat equation. Do not change the qualified FZK-Haus building network, material assumptions, or historical EnergyPlus acceptance decisions. This is numerical verification, not experimental or whole-building validation.

## Reference formulation

Use perturbations from the initial steady state (20 C indoor, 0 C outdoor). For each Laplace parameter s, each layer obeys k T'' = s rho cp T. Define gamma = sqrt(s rho cp/k), Z = k gamma and z = gamma d. Given the downstream admittance Yd, the upstream admittance and downstream/upstream temperature ratio are

    Yu = (Yd + Z tanh(z))/(1 + (Yd/Z) tanh(z))
    Td/Tu = sech(z)/(1 + (Yd/Z) tanh(z)).

Start at the outdoor film termination Yd = 1/Rout and work inward. Include the indoor film through the factor 1/(1+Rin Yu). The resulting Yi and Yo relate indoor perturbation temperature to indoor and outdoor heat flux respectively. No finite-volume matrix is used in the reference.

The room air response per unit heater-power perturbation is H(s) = 1/(Ca s + Hv + A Yi(s)). A heater-power step has transform H(s)/s. Integrated ventilation, outdoor transmission and indoor wall exchange follow from multiplying H(s)/s^2 by Hv, A Yo, and A Yi respectively. Superpose power changes at the F3B interval boundaries and restore initial equilibrium fluxes. Fabric storage is inferred by subtracting integrated outward flux from inward flux; it is not an independent spatial integral.

Numerical inversion uses the fixed Talbot contour, described by Abate and Valko (2004), *Multi-precision Laplace transform inversion*, doi:10.1002/nme.995. Elementary inversions of 1/s, 1/(s+a), and 1/s^2 are tested. Compare 20 and 24 contour terms to bound observed numerical sensitivity (not a rigorous error bound).

## Acceptance criteria

For each of four F2A assemblies, verify the original F3B 6 h / 8 h / 10 h prescribed heating schedule. The FVM errors must decrease at 16, 32, and 64 cells per layer. At the finest mesh, maximum air and indoor-surface endpoint errors must each be below 0.01 K; maximum interval energy component error must be below 2000 J. The contour refinement differences must be below 1e-6 K and 0.1 J; the continuum room-air balance residual must be below 0.1 J.

## Run

From the original repo, with the original F2A and F3B JSON reports intact:

```powershell
.\.venv-ep06\Scripts\python.exe geometry/scripts/benchmark_ep06f4_continuum.py --output geometry/reproducibility/ep06f4/continuum_room.json
```

The F3B report must identify the exact F2A report by SHA-256. The script refuses an existing output path. Dependencies: Python and NumPy only. No EnergyPlus execution or full test suite is needed for this read-only comparison. Preserve the output JSON separately with the earlier F2/F3 reports.

## Limitations

Same hypothetical assemblies, fixed film resistances, air properties, room dimensions and prescribed heating input as F3B. No new physical material identification, radiative exchange, moisture transport or actual building data. The reference checks the archived FVM results; it does not rerun them. Independent continuum formulation does not constitute independent empirical validation. Existing EnergyPlus failures remain unchanged.
