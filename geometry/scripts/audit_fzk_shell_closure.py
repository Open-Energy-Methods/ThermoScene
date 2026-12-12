"""Civilian building-energy shell edge-incidence diagnostic for the supplied FZK-Haus IFC.
Uses gross host outlines in place of openings, and includes virtual polygons for geometric closure only.
This is not a general IFC parser or proof of a physically valid thermal enclosure.
Dependencies: numpy, shapely. Usage: python audit_fzk_shell_closure.py IFC BIM AREA NET OUTPUT
"""
import argparse, hashlib, json, math, re
from collections import Counter, defaultdict
from pathlib import Path
from functools import lru_cache
import numpy as np
from shapely.geometry import Polygon
from shapely.ops import unary_union

SHA='70cc8ff245fc0894201d96496c031005a5cbd7a96b22d8a1b87c5a883fb77994'
TOL=1e-6

def require(c,msg):
    if not c: raise ValueError(msg)

def load_geometry(source,bim_path,areas_path):
    raw=Path(source).read_bytes(); bim=json.loads(Path(bim_path).read_text(encoding='utf-8-sig')); areas=json.loads(Path(areas_path).read_text(encoding='utf-8-sig'))
    require(hashlib.sha256(raw).hexdigest()==SHA==bim['sha256']==areas['source_sha256'],'Source checksum mismatch')
    require(bim['schema']=='IFC4' and bim['length_scale_to_m']==1.0,'Unexpected units/schema')
    ent={int(i):(k,a) for i,k,a in re.findall(r'#(\d+)\s*=\s*(\w+)\((.*?)\);',raw.decode('utf-8-sig'),re.S)}
    def args(i,k):
        require(ent[i][0]==k,f'#{i}: expected {k}');return ent[i][1]
    def refs(s):return [int(i) for i in re.findall(r'#(\d+)',s)]
    def one(i,k):
        v=refs(args(i,k));require(len(v)==1,f'#{i}: reference count');return v[0]
    def vec(i,k):
        v=np.array([float(x) for x in args(i,k).strip('()').split(',')]);require(v.shape==(3,) and np.isfinite(v).all(),f'#{i}: invalid vector');return v
    def unit(v):
        n=np.linalg.norm(v);require(n>TOL,'Degenerate direction');return v/n
    def frame(i):
        a=args(i,'IFCAXIS2PLACEMENT3D').split(',');require(len(a)==3,'Unsupported placement')
        p=vec(int(a[0][1:]),'IFCCARTESIANPOINT'); z=unit(vec(int(a[1][1:]),'IFCDIRECTION')) if a[1]!='$' else np.array([0.,0.,1.]);x=vec(int(a[2][1:]),'IFCDIRECTION') if a[2]!='$' else np.array([1.,0.,0.]);x=unit(x-z*np.dot(x,z)); y=np.cross(z,x)
        t=np.eye(4);t[:3,:3]=np.column_stack((x,y,z));t[:3,3]=p;return t
    @lru_cache(None)
    def placement(i):
        parent,local=args(i,'IFCLOCALPLACEMENT').split(',');return (np.eye(4) if parent=='$' else placement(int(parent[1:])))@frame(int(local[1:]))
    def spaceframe(i):
        # Source-specific IFCSPACE layout: attribute 6 is ObjectPlacement.
        a=args(i,'IFCSPACE').split(',');require(a[5].startswith('#'),'Missing space placement');return placement(int(a[5][1:]))
    ar={r['boundary_step_id']:r for r in areas['boundaries']};require(len(ar)==len(bim['space_boundaries'])==81,'Boundary count mismatch')
    geom={}; byspace=defaultdict(list); byelement=defaultdict(list)
    for b in bim['space_boundaries']:
        i=b['step_id'];r=ar[i];require(r['boundary_global_id']==b['global_id'] and r['space_global_id']==b['space']['global_id'],'Boundary identity mismatch')
        conn=b['connection_geometry']['step_id'];p=one(conn,'IFCCONNECTIONSURFACEGEOMETRY');q,c=refs(args(p,'IFCCURVEBOUNDEDPLANE'));require(args(p,'IFCCURVEBOUNDEDPLANE')==f'#{q},#{c},()','Unsupported inner loops')
        t=spaceframe(b['space']['step_id'])@frame(one(q,'IFCPLANE'));poly=one(one(c,'IFCCOMPOSITECURVE'),'IFCCOMPOSITECURVESEGMENT');pts=np.array([vec(j,'IFCCARTESIANPOINT') for j in refs(args(poly,'IFCPOLYLINE'))]);require(np.max(np.abs(pts[:,2]))<TOL,'Nonplanar outline')
        pg=Polygon(pts[:,:2]);require(pg.is_valid and abs(pg.area-r['raw_area_m2'])<TOL,'Area mismatch')
        g={'r':r,'t':t,'pts':pts@t[:3,:3].T+t[:3,3],'polygon':pg,'element_step_id':b['element']['step_id'] if b['element'] else None};geom[i]=g;byspace[r['space_global_id']].append(i)
        if g['element_step_id'] is not None:byelement[g['element_step_id']].append(i)
    return geom, bim

def edge_audit(faces, tol):
    # Cluster polygon vertices by Euclidean distance. Split edges at every
    # existing vertex on their segment, including collinear T-junctions.
    vertices=[]
    def vertex_id(p):
        matches=[i for i,q in enumerate(vertices) if np.linalg.norm(p-q)<=tol]
        if matches: return matches[0]
        vertices.append(np.array(p,dtype=float));return len(vertices)-1
    loops=[]
    for pts in faces:
        ids=[vertex_id(p) for p in pts]
        if ids[0]==ids[-1]:ids.pop()
        require(len(ids)>=3 and len(set(ids))==len(ids),'Degenerate polygon at tolerance')
        loops.append(ids)
    incidence=defaultdict(list)
    for fi,ids in enumerate(loops):
        for a,b in zip(ids,ids[1:]+ids[:1]):
            v=vertices[b]-vertices[a];length=float(np.linalg.norm(v));require(length>tol,'Degenerate edge')
            direction=v/length;split=[(0.,a),(length,b)]
            for k,q in enumerate(vertices):
                if k in (a,b):continue
                w=q-vertices[a];s=float(w@direction)
                if tol<s<length-tol and np.linalg.norm(w-s*direction)<=tol:split.append((s,k))
            split.sort()
            for (_,i),(_,j) in zip(split,split[1:]):
                key=tuple(sorted((i,j)));incidence[key].append((fi,1 if i<j else -1))
    counts=Counter(map(len,incidence.values()))
    unmatched=sum(float(np.linalg.norm(vertices[i]-vertices[j])) for (i,j),uses in incidence.items() if len(uses)==1)
    duplicate_same_face=sum(len({fi for fi,_ in uses})!=len(uses) for uses in incidence.values())
    closed=all(len(uses)==2 for uses in incidence.values()) and not duplicate_same_face
    # Determine if winding can be made consistent across matched edges.
    graph=defaultdict(list)
    for uses in incidence.values():
        if len(uses)==2:
            (a,sa),(b,sb)=uses
            graph[a].append((b,-sa*sb));graph[b].append((a,-sa*sb))
    signs={};conflict=False;components=0
    for root in range(len(faces)):
        if root in signs:continue
        components+=1;signs[root]=1;stack=[root]
        while stack:
            a=stack.pop()
            for b,rel in graph[a]:
                want=signs[a]*rel
                if b in signs:
                    if signs[b]!=want:conflict=True
                else:signs[b]=want;stack.append(b)
    return {'faces':len(faces),'unique_edge_segments':len(incidence),'single_incidence_segments':counts[1],
            'double_incidence_segments':counts[2],'over_incidence_segments':sum(v for k,v in counts.items() if k>2),
            'duplicate_same_face_segments':duplicate_same_face,'unmatched_edge_length_m':unmatched,
            'edge_closed':closed,'matched_edge_orientation_conflict':conflict,'matched_face_components':components,
            'single_connected_orientable_edge_closed':closed and not conflict and components==1}

def self_test():
    # Unit cube: split one edge in one of the faces to test T-junction handling.
    faces=[[(0,0,0),(1,0,0),(1,1,0),(0,1,0)],[(0,0,1),(.5,0,1),(1,0,1),(1,1,1),(0,1,1)],
           [(0,0,0),(1,0,0),(1,0,1),(0,0,1)],[(0,1,0),(1,1,0),(1,1,1),(0,1,1)],
           [(0,0,0),(0,1,0),(0,1,1),(0,0,1)],[(1,0,0),(1,1,0),(1,1,1),(1,0,1)]]
    faces=[np.array(f,float) for f in faces]
    require(edge_audit(faces,1e-6)['single_connected_orientable_edge_closed'],'Cube test failed')
    require(not edge_audit(faces[:-1],1e-6)['edge_closed'],'Open cube test failed')
    require(edge_audit(faces+[faces[0]],1e-6)['over_incidence_segments']>0,'Duplicate face test failed')
    return 3

def audit(source,bim_path,areas_path,net_path):
    geom,bim=load_geometry(source,bim_path,areas_path)
    net=json.loads(Path(net_path).read_text(encoding='utf-8-sig'))
    require(net['source_sha256']==SHA,'Net audit source mismatch')
    for k,f in [('bim',bim_path),('areas',areas_path)]:
        require(net['input_sha256'][k]==hashlib.sha256(Path(f).read_bytes()).hexdigest(),f'Net audit {k} checksum mismatch')
    rows={r['boundary_step_id']:r for r in net['boundary_records']}
    require(set(rows)==set(geom) and len(rows)==len(net['boundary_records']),'Boundary coverage mismatch')
    for i,g in geom.items():
        require(rows[i]['space_global_id']==g['r']['space_global_id'] and abs(rows[i]['raw_area_m2']-g['r']['raw_area_m2'])<TOL,'Boundary mismatch')
    openings={r['opening_boundary_step_id'] for r in net['opening_assignments']}
    require(openings=={i for i,g in geom.items() if (g['r']['element_class'] or '').startswith(('IfcWindow','IfcDoor'))},'Opening coverage mismatch')
    for r in net['opening_assignments']:
        i,j=r['opening_boundary_step_id'],r['host_boundary_step_id'];require(j in geom and j not in openings and rows[i]['space_global_id']==rows[j]['space_global_id'],'Host mismatch')
    spaces={e['global_id']:e for e in bim['elements'] if e['ifc_class']=='IfcSpace'}
    result=[]
    for gid,e in sorted(spaces.items(),key=lambda x:x[1]['name']):
        ids=[i for i,g in geom.items() if g['r']['space_global_id']==gid];require(bool(ids),'Missing space boundaries')
        selected=[geom[i]['pts'] for i in ids if i not in openings]
        result.append({'space_name':e['name'],'room_label':e['properties_raw']['ArchiCADProperties']['Raumname'],
                       'opening_faces_replaced_by_gross_hosts':sum(i in openings for i in ids),
                       'virtual_faces_included':sum(rows[i]['classification'].startswith('VIRTUAL') for i in ids),
                       'at_1e-6_m':edge_audit(selected,1e-6),'at_1e-4_m':edge_audit(selected,1e-4)})
    return {'schema_version':1,'source_sha256':SHA,'status':'geometric_diagnostic_only',
            'synthetic_tests_passed':self_test(),'spaces':result,
            'summary':{'spaces':len(result),'edge_closed_at_1e-6_m':sum(r['at_1e-6_m']['edge_closed'] for r in result),
                       'edge_closed_at_1e-4_m':sum(r['at_1e-4_m']['edge_closed'] for r in result)},
            'limitations':['Gross host outlines replace window and door polygons; reveals and actual opening-plane closure are not assessed.',
                           'Virtual faces are retained for geometric diagnostics only, not treated as conductive or ventilating surfaces.',
                           'Edge incidence is necessary but not sufficient for valid manifold geometry; face intersections, overlaps, vertex links, orientation relative to volume, and independent IFC solid tessellation are not checked.',
                           'No ground classification, virtual-boundary physics, or thermal energy balance is validated.']}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ('source','bim','areas','net','output'):p.add_argument(n)
    a=p.parse_args();d=audit(a.source,a.bim,a.areas,a.net);out=Path(a.output);out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(d,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(json.dumps(d['summary'],indent=2));print('Synthetic tests:',d['synthetic_tests_passed']);print('Saved:',out)
if __name__=='__main__':main()
