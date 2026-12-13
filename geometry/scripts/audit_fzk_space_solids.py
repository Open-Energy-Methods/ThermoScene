"""Read-only civilian building BIM space-solid diagnostic. Python 3.10+.
Run with source IFC, BIM JSON, shell audit JSON, output JSON.
"""
import argparse
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
import math
import numpy as np


def mesh_audit(vertices, faces):
    v = np.asarray(vertices, dtype=float).reshape(-1, 3)
    f = np.asarray(faces, dtype=np.int64).reshape(-1, 3)
    if not len(v) or not len(f) or not np.isfinite(v).all():
        raise ValueError('Empty mesh or nonfinite vertices')
    if f.min() < 0 or f.max() >= len(v):
        raise ValueError('Invalid face index')
    # Exact coordinate welding only: do not silently heal gaps.
    v, inverse = np.unique(v, axis=0, return_inverse=True)
    f = inverse[f]
    t = v[f]
    areas = np.linalg.norm(np.cross(t[:,1]-t[:,0], t[:,2]-t[:,0]), axis=1)/2
    counts, signed, owners = Counter(), Counter(), defaultdict(list)
    for i, (a,b,c) in enumerate(f.tolist()):
        for u,w in ((a,b),(b,c),(c,a)):
            edge = tuple(sorted((u,w)))
            counts[edge] += 1
            signed[edge] += 1 if u < w else -1
            owners[edge].append(i)
    adj = defaultdict(set)
    for ids in owners.values():
        for i in ids:
            adj[i].update(ids)
    remaining = set(range(len(f)))
    components = 0
    while remaining:
        components += 1
        queue = [remaining.pop()]
        while queue:
            for i in adj[queue.pop()] & remaining:
                remaining.remove(i)
                queue.append(i)
    open_edges = sum(n == 1 for n in counts.values())
    over_edges = sum(n > 2 for n in counts.values())
    inconsistent = sum(counts[e] == 2 and signed[e] != 0 for e in counts)
    degenerate = int(np.sum(areas <= 1e-14))
    duplicate = len(f)-len(np.unique(np.sort(f,axis=1),axis=0))
    closed = not (open_edges or over_edges or degenerate or duplicate)
    consistent = closed and not inconsistent and components == 1
    p = t - v.mean(axis=0)
    volume = float(np.einsum('ij,ij->i',p[:,0],np.cross(p[:,1],p[:,2])).sum()/6)
    return {'vertices':len(v),'triangles':len(f),'edge_connected_components':components,
            'open_edges':open_edges,'over_incident_edges':over_edges,
            'orientation_conflicts':inconsistent,'degenerate_triangles':degenerate,
            'duplicate_triangles':duplicate,'edge_closed':closed,
            'single_connected_consistently_oriented':consistent,
            'signed_mesh_volume_m3':volume if consistent else None,
            'candidate_volume_m3':abs(volume) if consistent and abs(volume)>1e-12 else None,
            'mesh_surface_area_m2':float(areas.sum())}


def self_test():
    v = [[0,0,0],[1,0,0],[0,1,0],[0,0,1]]
    f = [[0,2,1],[0,1,3],[0,3,2],[1,2,3]]
    a = mesh_audit(v,f)
    assert a['single_connected_consistently_oriented'] and math.isclose(a['candidate_volume_m3'],1/6)
    assert not mesh_audit(v,f[:-1])['edge_closed']
    assert not mesh_audit(v,f+[f[0]])['edge_closed']
    bad = [x[:] for x in f]; bad[0].reverse()
    assert not mesh_audit(v,bad)['single_connected_consistently_oriented']
    return 4


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('ifc',type=Path); p.add_argument('bim',type=Path)
    p.add_argument('shell',type=Path); p.add_argument('output',type=Path)
    args=p.parse_args()
    import ifcopenshell
    import ifcopenshell.geom
    import ifcopenshell.util.unit
    tests=self_test()
    digest=hashlib.sha256(args.ifc.read_bytes()).hexdigest()
    bim=json.loads(args.bim.read_text(encoding='utf-8-sig'))
    shell=json.loads(args.shell.read_text(encoding='utf-8-sig'))
    if digest != bim['sha256'] or digest != shell['source_sha256']:
        raise ValueError('Source checksums do not match')
    model=ifcopenshell.open(str(args.ifc))
    if not math.isclose(ifcopenshell.util.unit.calculate_unit_scale(model),1.0):
        raise ValueError('This FZK-specific audit expects metre IFC units')
    records={e['global_id']:e for e in bim['elements'] if e['ifc_class']=='IfcSpace'}
    by_name={e['space_name']:e for e in shell['spaces']}
    spaces=model.by_type('IfcSpace')
    if set(records) != {s.GlobalId for s in spaces} or len(by_name)!=len(spaces) or set(by_name)!={s.Name for s in spaces}:
        raise ValueError('Space inventories do not agree')
    settings=ifcopenshell.geom.settings()
    settings.set('use-world-coords',True)
    settings.set('weld-vertices',True)
    settings.set('convert-back-units',False)
    rows=[]
    for s in sorted(spaces,key=lambda s:s.Name):
        prev=by_name[s.Name]
        q=records[s.GlobalId]['properties_raw'].get('BaseQuantities',{})
        row={'global_id':s.GlobalId,'name':s.Name,'room_label':prev['room_label'],
             'boundary_edge_closed':prev['at_1e-6_m']['edge_closed'],
             'declared_net_volume_m3':q.get('NetVolume'),'declared_gross_volume_m3':q.get('GrossVolume')}
        try:
            shape=ifcopenshell.geom.create_shape(settings,s)
            row.update(mesh_audit(shape.geometry.verts,shape.geometry.faces))
            vol=row['candidate_volume_m3']
            ref=row['declared_net_volume_m3']
            row['net_volume_difference_m3']=vol-ref if vol is not None and ref is not None else None
            row['net_volume_difference_percent']=100*(vol-ref)/ref if vol is not None and ref is not None and ref>0 else None
            row['status']='diagnostic_complete'
        except Exception as exc:
            row.update(status='geometry_error',error=f'{type(exc).__name__}: {exc}')
        rows.append(row)
        print(row['room_label'], 'boundary_closed=',row['boundary_edge_closed'], 'solid_closed=',row.get('edge_closed'), 'volume=',row.get('candidate_volume_m3'), 'declared_net=',row['declared_net_volume_m3'],row['status'])
    result={'schema_version':1,'source_sha256':digest,'ifcopenshell_version':ifcopenshell.version,
            'synthetic_tests_passed':tests,'spaces':rows,
            'summary':{'spaces':len(rows),'solid_edge_closed':sum(r.get('edge_closed',False) for r in rows),
                       'solid_single_connected_consistently_oriented':sum(r.get('single_connected_consistently_oriented',False) for r in rows),
                       'boundary_open_solid_candidate':sum(not r['boundary_edge_closed'] and r.get('candidate_volume_m3') is not None for r in rows),
                       'geometry_errors':sum(r['status']=='geometry_error' for r in rows)},
            'limitations':['Triangulated edge incidence is not a full manifold or self-intersection validation.',
                           'Volumes are candidate tessellated geometric volumes, not automatically conditioned air volumes.',
                           'No geometry repairs, boundary matching to solid faces, or thermal closure are performed.']}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(json.dumps(result['summary'],indent=2)); print('Synthetic tests:',tests); print('Saved:',args.output)


if __name__=='__main__':
    main()
