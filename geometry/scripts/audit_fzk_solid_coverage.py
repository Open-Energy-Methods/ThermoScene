"""Civilian BIM geometry diagnostic: compare gross boundary polygons to space-solid triangles.
Dependencies: ifcopenshell, numpy, shapely, the preceding two audit scripts.
No physical boundary assignments or geometry repairs are made.
"""
import argparse
import hashlib
import json
from pathlib import Path
import math
import numpy as np
from shapely.geometry import Polygon
from shapely.ops import unary_union
from audit_fzk_shell_closure import load_geometry, require
from audit_fzk_space_solids import mesh_audit


def basis(points):
    p = np.asarray(points, dtype=float)
    if np.linalg.norm(p[-1] - p[0]) < 1e-12:
        p = p[:-1]
    origin = p[0]
    edges = p[1:] - origin
    x = max(edges, key=lambda a: float(a @ a))
    x = x / np.linalg.norm(x)
    crosses = np.cross(x, edges)
    n = max(crosses, key=lambda a: float(a @ a))
    norm = np.linalg.norm(n)
    require(norm > 1e-12, 'Degenerate plane')
    n = n / norm
    return p, origin, x, np.cross(n, x), n


def project(points, origin, x, y):
    q = np.asarray(points) - origin
    poly = Polygon(np.column_stack((q @ x, q @ y)))
    require(poly.is_valid and poly.area > 1e-14, 'Invalid projected polygon')
    return poly


def coverage(vertices, faces, boundaries, tol=1e-6):
    v = np.asarray(vertices, float).reshape(-1, 3)
    f = np.asarray(faces, int).reshape(-1, 3)
    boundary_frames = {i: basis(p) for i, p in boundaries.items()}
    boundary_hits = {i: [] for i in boundaries}
    triangle_rows = []
    for index, ids in enumerate(f):
        t, o, x, y, n = basis(v[ids])
        tp = project(t, o, x, y)
        intersections = []
        matched = []
        for i, (p, bo, bx, by, bn) in boundary_frames.items():
            if abs(float(n @ bn)) < 1-1e-10 or np.max(np.abs((p-o) @ n)) > tol or np.max(np.abs((t-bo) @ bn)) > tol:
                continue
            bp = project(p, o, x, y)
            hit = tp.intersection(bp)
            if hit.area <= 1e-12:
                continue
            intersections.append(hit)
            matched.append(i)
            # Calculate each boundary's coverage in its own plane so triangle
            # intersections can be unioned without double counting.
            boundary_hits[i].append(project(t, bo, bx, by).intersection(project(p, bo, bx, by)))
        covered = float(unary_union(intersections).area) if intersections else 0.
        require(covered <= tp.area + 1e-8, 'Triangle union exceeds its area')
        uncovered = max(0., float(tp.area)-covered)
        overlap = max(0., sum(g.area for g in intersections)-covered)
        triangle_rows.append({'triangle_index':index,'area_m2':float(tp.area),
                              'covered_m2':covered,'uncovered_m2':uncovered,
                              'duplicate_coverage_m2':overlap,'boundary_step_ids':matched})
    boundary_rows = []
    for i, (p,o,x,y,n) in boundary_frames.items():
        a = float(project(p,o,x,y).area)
        c = float(unary_union(boundary_hits[i]).area) if boundary_hits[i] else 0.
        require(c <= a+1e-8, 'Boundary union exceeds its area')
        boundary_rows.append({'boundary_step_id':i,'area_m2':a,'covered_by_solid_m2':c,
                              'outside_solid_m2':max(0.,a-c)})
    total = sum(r['area_m2'] for r in triangle_rows)
    covered = sum(r['covered_m2'] for r in triangle_rows)
    return {'solid_surface_area_m2':total,'covered_solid_area_m2':covered,
            'uncovered_solid_area_m2':sum(r['uncovered_m2'] for r in triangle_rows),
            'solid_coverage_fraction':covered/total,
            'duplicate_boundary_coverage_m2':sum(r['duplicate_coverage_m2'] for r in triangle_rows),
            'boundary_area_outside_solid_m2':sum(r['outside_solid_m2'] for r in boundary_rows),
            'triangles':triangle_rows,'boundaries':boundary_rows}


def self_test():
    v = [[0,0,0],[1,0,0],[1,1,0],[0,1,0]]
    f = [[0,1,2],[0,2,3]]
    full = np.asarray(v,float)
    half = [[0,0,0],[.5,0,0],[.5,1,0],[0,1,0]]
    wide = [[0,0,0],[2,0,0],[2,1,0],[0,1,0]]
    def eq(a,b): require(math.isclose(a,b,abs_tol=1e-10),f'Expected {b}, got {a}')
    r=coverage(v,f,{1:full}); eq(r['uncovered_solid_area_m2'],0); eq(r['solid_coverage_fraction'],1)
    r=coverage(v,f,{1:half}); eq(r['uncovered_solid_area_m2'],.5)
    r=coverage(v,f,{1:full,2:full[::-1]}); eq(r['duplicate_boundary_coverage_m2'],1);eq(r['solid_coverage_fraction'],1)
    r=coverage(v,f,{1:full+[0,0,.001]});eq(r['uncovered_solid_area_m2'],1);eq(r['boundary_area_outside_solid_m2'],1)
    r=coverage(v,f,{1:wide});eq(r['boundary_area_outside_solid_m2'],1);eq(r['uncovered_solid_area_m2'],0)
    return 5


def load_json(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ('ifc','bim','areas','net','solids','output'):
        p.add_argument(n,type=Path)
    a=p.parse_args()
    tests=self_test()
    import ifcopenshell
    import ifcopenshell.geom
    import ifcopenshell.util.unit
    geom,bim=load_geometry(a.ifc,a.bim,a.areas)
    net=load_json(a.net); solids=load_json(a.solids); digest=sha(a.ifc)
    require(net['source_sha256']==solids['source_sha256']==digest,'Source checksum mismatch')
    for k,path in [('bim',a.bim),('areas',a.areas)]:
        require(net['input_sha256'][k]==sha(path),f'{k} checksum mismatch')
    rows={r['boundary_step_id']:r for r in net['boundary_records']}
    require(set(rows)==set(geom) and len(rows)==len(net['boundary_records']),'Boundary inventory mismatch')
    openings={r['opening_boundary_step_id'] for r in net['opening_assignments']}
    require(openings=={i for i,g in geom.items() if (g['r']['element_class'] or '').startswith(('IfcWindow','IfcDoor'))},'Opening inventory mismatch')
    for r in net['opening_assignments']:
        i,j=r['opening_boundary_step_id'],r['host_boundary_step_id']
        require(j in geom and j not in openings and rows[i]['space_global_id']==rows[j]['space_global_id'],'Host mismatch')
    prev={s['global_id']:s for s in solids['spaces']}
    model=ifcopenshell.open(str(a.ifc)); spaces=model.by_type('IfcSpace')
    require(set(prev)=={s.GlobalId for s in spaces} and len(prev)==len(spaces),'Space inventory mismatch')
    require(math.isclose(ifcopenshell.util.unit.calculate_unit_scale(model),1.),'Unexpected IFC length scale')
    settings=ifcopenshell.geom.settings()
    settings.set('use-world-coords',True);settings.set('weld-vertices',True);settings.set('convert-back-units',False)
    results=[]
    for s in sorted(spaces,key=lambda s:s.Name):
        old=prev[s.GlobalId]; shape=ifcopenshell.geom.create_shape(settings,s)
        v=shape.geometry.verts; f=shape.geometry.faces
        audit=mesh_audit(v,f)
        require(audit['single_connected_consistently_oriented'] and old['single_connected_consistently_oriented'],'Space-solid audit failed')
        require(math.isclose(audit['candidate_volume_m3'],old['candidate_volume_m3'],rel_tol=1e-8,abs_tol=1e-8),'Space volume mismatch')
        polygons={i:g['pts'] for i,g in geom.items() if rows[i]['space_global_id']==s.GlobalId and i not in openings}
        require(bool(polygons),'No boundaries for space')
        row={'global_id':s.GlobalId,'room_label':old['room_label'],'boundary_edge_closed':old['boundary_edge_closed']}
        row.update(coverage(v,f,polygons))
        require(math.isclose(row['solid_surface_area_m2'],audit['mesh_surface_area_m2'],rel_tol=1e-9,abs_tol=1e-8),'Surface area mismatch')
        for r in row['boundaries']:
            r['classification']=rows[r['boundary_step_id']]['classification']
            r['element_name']=rows[r['boundary_step_id']]['element_name']
        row['at_1e-4_m']={k:x for k,x in coverage(v,f,polygons,1e-4).items() if k not in ('triangles','boundaries')}
        results.append(row)
        print(f"{row['room_label']}: coverage={row['solid_coverage_fraction']*100:.6f}% | uncovered={row['uncovered_solid_area_m2']:.6f} m2 | outside={row['boundary_area_outside_solid_m2']:.6f} m2 | duplicate={row['duplicate_boundary_coverage_m2']:.6f} m2")
    summary={'spaces':len(results),'total_uncovered_solid_m2':sum(r['uncovered_solid_area_m2'] for r in results),'total_boundary_outside_solid_m2':sum(r['boundary_area_outside_solid_m2'] for r in results),'total_duplicate_coverage_m2':sum(r['duplicate_boundary_coverage_m2'] for r in results)}
    result={'schema_version':1,'source_sha256':digest,'input_sha256':{k:sha(getattr(a,k)) for k in ('bim','areas','net','solids')},'ifcopenshell_version':ifcopenshell.version,'synthetic_tests_passed':tests,'summary':summary,'spaces':results,'limitations':['Gross host outlines replace opening polygons; virtual polygons included for geometric comparison only.','Only coplanar overlaps within specified distance and angular tolerances are counted.','Uncovered solid area is not automatically missing thermal area or physical air leakage.','No automatic repairs, boundary physics or whole-building validation.']}
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(json.dumps(summary,indent=2));print('Synthetic tests:',tests);print('Saved:',a.output)


if __name__=='__main__':
    main()
