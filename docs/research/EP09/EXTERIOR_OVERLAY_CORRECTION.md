# EP09A — Exterior overlay correction (actual IFC mesh reproduction)

Replace only `geometry/scripts/map_ep09a_fzk_surfaces.py`. Requires existing Shapely 2.1.2 / GEOS 3.13.1. Run `python geometry/scripts/map_ep09a_fzk_surfaces.py --with-ifc-mesh` in the repository. No re-export or thermal replay required.

## Reproduced defect
The uploaded mesh digest matches the failure diagnostic. The original triangulation-fixed mapper emitted 0.7855779714578769 m² projected sum for proxy-exterior-78740 against covered area 0.7841371194950308 m², with emitted union 0.7841371194949536 m². This confirms duplicate projected area in the incremental floating overlay, not an area deficit from tessellation.

## Correction
Consistent fixed-precision planar overlay (grid 1e-10 m) is used for exterior candidate clipping, subtraction and accumulation, without modifying original IFC vertices or thermal footprints. Original area gate max(1e-7 m², area*1e-9) and 99% coverage criterion are unchanged. Extra checks include incremental growth, eligible-footprint union, original unsnapped reference and source-face membership, source-plane reconstruction, and emitted sum/union comparison with precision metadata removed. A 1e-9 m trial passed the old gates but failed the added source-face membership check on an upper wall; the 1e-10 m grid passes the added checks.

A separate FZK-specific geometry correction permits windows to search 100 mm behind the thermal boundary plane (previously 30 mm), because their reference plane can lie on the exterior frame rather than the glazing. The supplied meshes contain eligible parallel window faces as far as 90 mm behind the reference plane. This is a candidate search rule, not a physical temperature correction. Other element limits remain unchanged. The frontmost eligible triangle per projected area is retained.

## Reproduction and limitations
All 29 exterior and 69 room patches pass with actual uploaded IFC tessellation. Total exterior coverage is 99.9993203% of active reference area; minimum per-patch coverage is 99.9948318%. Six ground proxies intentionally remain unrendered. The earlier excluded IFC boundaries and uncovered room-shell area remain unchanged. Room-side surfaces are boundary polygons, exterior geometry remains same-element near-parallel projection only, not global visibility or live Unreal correspondence. Effective window temperature is shared by frame and glass; not material-resolved radiometry.

Local end-to-end regression uses the previously reproduced EP08B network and EP08C predictions, with a different network digest than Windows. A separate local copy of the uploaded mesh envelope had only its network digest set to the local digest; the supplied mesh geometry and original file remain unchanged. No production lineage checks were bypassed. The development reference records both identities and checksums. On Windows use the existing original mesh export and reports without modification.
