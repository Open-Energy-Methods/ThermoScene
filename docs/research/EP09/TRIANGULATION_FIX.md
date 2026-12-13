# EP09A exterior triangulation correction

Windows reproduced the room-boundary field (69 patches, 492 triangles), and IfcOpenShell 0.9.0.post1 exported 23/23 requested exterior elements. Exterior mapping stopped in `tess(part)` with `Triangulation lost/duplicated area`. The actual clipped polygon is not available in the development runtime. Root cause of that specific failure is not established.

This replacement of `geometry/scripts/map_ep09a_fzk_surfaces.py` requires Shapely 2.1+ with GEOS constrained Delaunay. Tested with Shapely 2.1.2. It replaces the prior unconstrained fallback and removes the positive-area triangle filter **inside triangulation**. The pre-existing exterior candidate/clip cutoff of 1e-9 m² and 99% projected coverage criterion remain unchanged. Direct constrained Delaunay is tried first; if it fails coverage or raises a GEOS error, partitioning at all vertex coordinates along X then Y is attempted, with no rounding, buffering or invented geometry. Each attempt must pass the original area and containment limits plus geometric missing-area, outside-area and overlap checks. A separate projected check verifies the complete emitted exterior patch after lifting into 3-D and projecting back. No tolerance was relaxed. No prior thermal state or IFC export script was changed.

Reproduce in PowerShell, from the repository root:

```powershell
.\.venv-ep06\Scripts\python.exe -m pip install --no-deps shapely==2.1.2
.\.venv-ep06\Scripts\python.exe -c "import shapely; print(shapely.__version__, shapely.geos_version_string)"
.\.venv-ep06\Scripts\python.exe geometry/scripts/map_ep09a_fzk_surfaces.py --with-ifc-mesh
```

Reuse `geometry/processed/ep09a_ifc_mesh.json`. No simulation or IFC export rerun is needed. The `source_solid` report and its room/exterior meshes are written only after mapping succeeds. A successful diagnostic does not establish full exterior coverage or Unreal mesh validation; inspect `outdoor_coverage_pass`, aggregate projected coverage and `unresolved`.

If triangulation still fails, upload `geometry/processed/ep09a/triangulation_failure.json` and `geometry/processed/ep09a_ifc_mesh.json`. The diagnostic records the failing polygon WKT, IFC GUID, thermal surface ID, original source triangle, and per-attempt errors/areas. Other exterior geometry errors produce `exterior_mapping_failure.json` instead. Neither failure path bypasses the check.

## Development evidence
- Actual IFC-derived room polygons and locally reproduced EP08C temperature tables: 69 patches, 492 triangles, 666.0547263127834 m², max thermal-area mismatch 1.4802381542722287e-11 m², 104 temperature channels, 144 samples.
- Existing hole, frontmost, partial-coverage, duplicate-rejection and playback fixtures pass.
- Concave, holed, near-collinear/sliver and exact slab-partition tests pass; missing and duplicate coverage rejected.
- Concrete regression: a valid 400-tooth polygon yields 1202 CDT triangles. Filtering out triangles <=1e-9 m² removes 400 positive-area triangles and loses approximately 3e-7 m², failing the original 1e-7 m² criterion. Retaining them passes.
- Synthetic translated-face fixture derived from all 29 actual exterior thermal footprints: 29/29 pass, maximum coverage-fraction error 2.22e-16, 374 emitted triangles. These are synthetic source faces, not actual tessellated IFC solids.

Actual Windows mesh geometry is still needed to verify the failing case. This package is a correction candidate, not an assertion that all exterior coverage now passes.
