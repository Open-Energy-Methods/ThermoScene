# EP07-E3C: surface-resolution forensics

The complete corrected native replay passed on Windows. The uploaded summary reports maximum matched-hour endpoint differences of 18.2687823833 K (N2) and 18.7486246870 K (O5), despite total heating-energy differences of 0.247960 and 0.407546 kWh. This audit does not claim either resolution is empirically accurate.

## Run

From the ThermoScene repository root:

```powershell
.\.venv-ep06\Scripts\python.exe geometry/scripts/audit_ep07e3c_surface_resolution.py --root validation/annex58/experiment1
```

The script revalidates the original script/input identities, mesh and native summary statuses, cached case manifests, hashes, interval alignment, energy ledgers and surface mappings. It reads no observation CSV and runs no transient integration. It requires the existing Python environment and original EP07 scripts unchanged. Output is `validation/annex58/experiment1/audit/Annex58_EP07E3C_surface_resolution_audit.json`.

Each surface is classified from the actual network topology, including 15 massless effective-core pairs (seven window glazing pairs, seven frame pairs, one entrance glazing pair), 44 solid pairs, five junction surfaces. A closed south glazing exterior node represents an effective blind/glass boundary, not a separately resolved physical blind or glass temperature. The classification is based on the unchanged network's element construction order.

The audit compares each hourly endpoint against the last native ten-minute endpoint in its hour. It reports per-surface and group RMS, absolute quantiles, exceedance fractions, phase maxima and top 20 events. The five largest events and group/phase maxima include corresponding hourly and six native interval boundary conditions, direct absorbed shortwave and applicable window optical energy. Input forcing contrasts are not a causal decomposition. There are no exported internal material temperature histories from which to reconstruct a counterfactual surface state. The hourly and native integrations also differ in auxiliary ledger treatment.

Development tests: synthetic known-delta and timestamp misalignment fixtures; actual reconstructed geometry with 123 surface IDs, exact open mapping at one and sixteen cells per layer; synthetic optical/thermal forcing context for each of the 123 actual geometry IDs in both blind configurations. The Windows scripts' SHA-256 values were checked against the uploaded summary. Full actual-output audit has not been run because the Windows cached prediction CSVs are not supplied.

Next: retain the numerical baseline. Run existing E3C `--stage sensitivity` on the original hourly directory to assess uniform initial 25 C and proportional gain 4000 W/K separately. Those remain diagnostic assumptions, not calibration. Use a separate ten-minute mesh refinement if native surface predictions are to be numerically qualified. Do not use the reported hourly/native maximum as empirical temperature error.
