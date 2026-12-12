# EP09A — surface-resolved geometry and temperature playback

## Scope and reproducibility

This package adds two scripts without modifying previous solvers or predictions. The default mapping is the room-boundary reference geometry, not an assertion that the imported architectural meshes match it. The optional exterior mode maps portions of the original IFC solid tessellation, but is still a geometric candidate, not an Unreal mesh audit or thermal/infrared validation.

From the repository root, with the EP08B network and completed EP08C 24 h/10 min refined report and all three prediction CSVs present:

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
.\.venv-ep06\Scripts\python.exe geometry/scripts/map_ep09a_fzk_surfaces.py
```

The script recompiles the audited network without writing it, verifies network, IFC, report and solver lineage, verifies all three prediction CSV hashes and interval grids, then recomputes the original mesh and integration gates. It does not execute a transient thermal simulation. It rejects nonfinite temperatures or energy residuals, unknown or duplicate IDs and mismatched terminal values.

Default outputs (`geometry/processed/ep09a/room_boundary/`):

- `temperature_field.json`: canonical sorted surface ID array, 144 interval-end times (600 to 86400 s), 144 x 104 temperatures in degrees Celsius. No initial sample is fabricated; no extrapolation or periodic wrap. Linear interpolation is a display convenience only, not a reconstruction of instantaneous weather or temperature.
- `surface_geometry.json`: 69 active room-side polygons triangulated in original IFC world coordinates (metres). Each patch has a temperature column index, IFC element GUID, previous actor-path candidates and face-owned triangles. Winding is towards the room. Openings are explicitly preserved; union area and summed triangle areas are checked. Thermal temperatures are constant across each patch; there is no invented sub-patch gradient.
- `room_600s.ply`, `room_43200s.ply`, `room_86400s.ply`: ASCII mesh preview with fixed false-color physical temperatures, raw temperature and surface index per vertex. Vertices are intentionally not welded across faces. The colors are not radiance or apparent temperature. IFC XYZ remains right-handed, metres; no Unreal transform or centimetre conversion is assumed.
- `report.json`: output hashes, scope, coverage, unresolved IDs and source provenance. The 12 excluded IFC records remain separate from the 35 unplaced thermal proxy surfaces.

## Optional exterior solid mapping

Use the existing Python environment that has IfcOpenShell installed. If the EP06 environment has it, use:

```powershell
.\.venv-ep06\Scripts\python.exe geometry/scripts/export_ep09a_ifc_mesh.py
```

If not, use the existing Python 3.10 installation (only if `py -3.10 -c "import ifcopenshell"` succeeds):

```powershell
py -3.10 geometry/scripts/export_ep09a_ifc_mesh.py
```

This exports tessellated geometry for the 23 unique outdoor IFC elements to `geometry/processed/ep09a_ifc_mesh.json`. It records every extraction error explicitly, uses world coordinates and metre units and binds the output to the source IFC/network/script hashes. No Unreal Editor is required. Then run:

```powershell
.\.venv-ep06\Scripts\python.exe geometry/scripts/map_ep09a_fzk_surfaces.py --with-ifc-mesh
```

Outputs are isolated in `geometry/processed/ep09a/source_solid/` (same field, room previews, plus exterior previews if any geometry is found). For each of 29 outdoor proxy temperature IDs, project only nearly parallel triangles of its own IFC element onto its room-side boundary plane, clip by the net footprint (including holes), and retain frontmost overlapping portions along the outward normal. Reconstruct clipped vertices on the original source triangle plane, not a guessed wall offset. Accept projected depth from -0.03 to +0.65 m and absolute normal alignment >= 0.99999; these are analyst-selected candidate-search bounds, not source physical parameters. Ambiguous crossing depth orders or double assignments across surface IDs fail closed. Report partial coverage explicitly; 99% projected coverage is a diagnostic threshold, not proof of correct geometry. No global scene visibility/occlusion test, jamb/reveal thermal solution, pane/frame temperature split, or live Unreal correspondence is implemented. Six ground-reservoir proxy IDs are never rendered. Uncovered shell area is not filled. Do not assign temperatures to unmodelled triangle regions or to an entire actor simply because a GUID matches.

## Development checks

- Actual FZK room polygons: 69 patches, 492 triangles, 666.0547263127834 m² (room-side area sum, internal faces counted on both sides). Max geometric vs thermal patch area difference 1.48024e-11 m².
- Actual 24 h graded N32 development prediction: 144 samples x 104 channels, range 1.59694 to 37.08991 °C (includes unplaced proxies). All EP08C numerical screens recomputed from actual development CSVs. Windows hashes/roundoff will naturally differ.
- Constrained Delaunay and legacy Shapely fallback both produced the same total areas and triangle count. PLY loaded back with trimesh and preserved count and area. Synthetic tests cover a hole, frontmost partial overlaps, duplicate assignment rejection, missing coverage and bounded interpolation.
- An artificial translated-face fixture constructed from the actual 29 outdoor footprints and 23 element GUIDs achieved minimum projected coverage 0.9999999999999998. Its 0.2 m translation is a test fixture only, NOT physical building geometry. The actual IFC solid tessellation exporter could not be exercised in the development runtime (IfcOpenShell unavailable). Run it locally before judging exterior coverage.

No new IFC material properties or temperature observations are assumed. All previous EP08C limitations remain. The planned next stage is the spectral LWIR field and camera, followed by verified IFC-to-Unreal coordinate and mesh correspondence.
