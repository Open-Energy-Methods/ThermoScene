# EP08B — FZK-Haus candidate thermal network

## Scope

This package starts the geometry-driven transfer of the EP07 building-physics methods to the civilian FZK-Haus building. It compiles the original IFC and existing local audit outputs into a surface-resolved thermal graph and runs a controlled linear transmission test. It is not a port of the complete G3B nonlinear solver, an annual building-energy prediction, or a radiometric validation.

The development input was the user's EP08A handoff archive. Its ZIP CRC check and all 134 manifest file hashes and sizes passed. The IFC SHA-256 is `70cc8ff245fc0894201d96496c031005a5cbd7a96b22d8a1b87c5a883fb77994`. Original model AC20-FZK-Haus.ifc, Institute for Automation and Applied Informatics (IAI), Karlsruhe Institute of Technology (KIT). See the existing geometry/SOURCE_ATTRIBUTION.md. No third-party model is redistributed in this package.

The compiler reads the G4 reports and checks fixed numerical gates, durations, source identities and script hashes. The earlier local handoff attested the complete cache rechecks. This package does not independently possess those prediction caches. No G4 numerical or empirical qualification is inherited by FZK-Haus.

## Run

From the ThermoScene repository root, using the existing EP06 environment (numpy, scipy, shapely already used in the audit campaign):

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
.\.venv-ep06\Scripts\python.exe geometry/scripts/compile_ep08b_fzk_network.py
```

Expected final status: `PASS_EP08B_candidate_network_linear_verification_not_building_validation`.

New output: `geometry/processed/EP08B_FZK_candidate_network.json`. The existing IFC, processed FZK results, EP07 scripts and EP07 reports are read-only inputs. An output is published atomically only after the verification succeeds. Optional arguments `--scenario lightweight_low|lightweight_cast|medium_block`, `--cells 1..64`, `--output PATH` allow isolated cases. Use a distinct output name for alternatives. The default 16 cells is a transfer starting choice, not a FZK qualification result.

## Geometry and identifiers

The compiler reuses the source-specific planar IFC parser from `audit_fzk_shell_closure.py`, with actual placement transforms. It reconstructs the projected union of opening polygons on each host and rechecks the net area and recorded opening-plane offsets. `benchmark_fzk_transmission.prepare` regenerates the transmission path register; it must agree with the stored register. Internal paired boundaries share one path; the two room-facing surface IDs are retained. The 81 boundaries are partitioned into 69 active records and 12 excluded records (11 virtual faces and one unresolved external slab). Seven candidate air volumes are taken from the previously audited closed room solids and checked against declared net volumes. The solid tessellation itself is not recomputed in this package.

`boundary_surfaces` stores room-side world-coordinate polygons in metres (outer rings and holes), source plane normals, candidate outward normals, azimuths and slopes. These are space boundary planes, not the exterior mesh. The model context has identity WCS and TrueNorth `(0.766044443119, 0.642787609687)`; the inferred outward exterior normals are the negatives of the source plane normals. Exterior façade azimuths are 40, 130, 220 and 310 degrees measured clockwise from IFC TrueNorth. Roof slope is 30 degrees from horizontal. Geographic alignment beyond the IFC direction is not established.

`thermal_surface_nodes` lists both endpoints of all 52 paths. The 35 non-room-facing surface nodes are thermal proxies with no mesh geometry assigned. `unreal_element_candidates` stores the prior inventory's actor-path candidates for all 33 active construction elements. These are historical candidate associations, not live verification of actor transforms, mesh sections, glass/frame distinction, or per-face mapping. Do not color the whole actor using one path when there are several paths per element.

The old shell closure and solid coverage audits remain valid diagnostics: seven closed room solids but only three boundary shells edge-closed; approximately 8.5844 m² uncovered solid-face area. Exclusions and geometric gaps are explicit; no forced radiation enclosure closure or unaccounted adiabatic surface is generated. The three coincident virtual pair diagnostics remain unassigned to airflow or radiation. A separate modelling decision is required for the open-plan and gallery connections, including noncoincident virtual external faces.

## Linear reference model

Every path has two massless surface nodes and a positive effective core resistance. Room air capacity uses rho = 1.2 kg/m³ and cp = 1005 J/(kg K). Reference total film resistances are 0.13 m²K/W at room sides and 0.04 at exterior reservoir sides (including the ground bookkeeping reference). They are combined effective film resistances from the earlier candidate convention, NOT pure convection coefficients. They must be removed/replaced when explicit nonlinear longwave radiation is introduced.

- 21 wall paths have finite material capacity from the selected, unconfirmed lightweight-concrete reference. Core conductivity is effective `d / (1/U - R_a - R_b)` to preserve declared U. For the default cast candidate, source reference k = 0.38 W/(m K), whereas effective exterior/interior k = 0.128755/0.590164 W/(m K). These are not measured material conductivities.
- Six ground paths use the audited 200 mm slab, unconfirmed reinforced-concrete reference k = 1.7 W/(m K), rho = 2500 kg/m³, cp = 840 J/(kg K), plus a residual massless reservoir resistance of approximately 2.21235 m²K/W beyond the 0.04 reference term. The effective U remains 0.4 W/(m² K); this does not establish actual ground, insulation or soil properties.
- 25 other paths (11 windows, five doors, two roofs, seven intermediate slab paths) remain effective massless cores because adequate physical layers/properties are missing. Do not use Annex 58 window or blind specifications as if they were FZK-Haus data. No blind is added to FZK-Haus without evidence.

A symmetric passive conductance matrix represents the graph. The series resistance of each path is matched to its declared BIM U; eliminating all material and surface unknowns by a Schur complement must reproduce the independent direct U*A room network. Eliminating only massless surface states yields a dynamic linear system with 7 air and 432 material states at N16. The verification runs a held-air steady fixture (20 °C indoors, 0 °C outdoors, 10 °C ground proxy), then releases the heating for 24 hours. An integrated reservoir ledger is checked against stored sensible energy. This is a controlled synthetic forcing test, not a forecast of the actual building or measured heating demand.

## Development evidence and limitations

See `geometry/processed/EP08B_FZK_development_reference.json`. The 16- and 32-cell default scenarios and both other 16-cell wall capacity scenarios passed. The final-time differences between N16 and N32 are a limited mesh screen only. A deliberate core-resistance corruption was rejected by the steady reduction test. The complete compiled network is generated locally rather than shipped, to preserve source lineage. The source branch in the handoff is `research/building-thermodynamics`, HEAD `d49bfd4830943f00f70fe93b2d9f7355afaea634`; the handoff includes working-tree content, not a complete Git history. Do not assume the EP07 work is committed/pushed.

Next: explicitly resolve or bracket virtual aperture exchange and missing construction properties, create a geometry-driven nonlinear surface and air coupling model, and verify surface temperatures against controlled reference cases. Develop native-resolution environmental forcing and a per-surface-to-mesh mapping before spectral LWIR rendering. No operational target recognition or military application is included.
