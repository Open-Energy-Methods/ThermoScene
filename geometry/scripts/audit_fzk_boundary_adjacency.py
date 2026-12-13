"""FZK-Haus building-energy boundary diagnostics (not a general IFC parser).
Usage: python audit_fzk_boundary_adjacency.py SOURCE.ifc FZK_BIM.json FZK_boundary_area_audit.json OUTPUT.json
Dependencies: numpy, shapely. No approved heat-transfer areas are produced.
"""
import argparse, hashlib, json, math, re
from collections import Counter, defaultdict
from pathlib import Path
from functools import lru_cache
import numpy as np
from shapely.geometry import Polygon

SHA='70cc8ff245fc0894201d96496c031005a5cbd7a96b22d8a1b87c5a883fb77994'
TOL=1e-6

def require(c,msg):
    if not c: raise ValueError(msg)

def audit(source,bim_path,areas_path):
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
    def compare(i,j):
        a,b=geom[i],geom[j];t=a['t'];v=(b['pts']-t[:3,3])@t[:3,:3];dot=float(np.dot(t[:3,2],b['t'][:3,2]));parallel=abs(abs(dot)-1)<TOL; dist=float(np.mean(v[:,2])) if parallel else None
        overlap=float(a['polygon'].intersection(Polygon(v[:,:2])).area) if parallel else None
        return {'normal_dot':dot,'parallel':parallel,'signed_plane_separation_m':dist,'projected_overlap_m2':overlap}
    pairs=[];unmatched=[];seen=set()
    for i,g in geom.items():
        r=g['r'];cl=r['classification']
        if cl not in ('PHYSICAL_INTERNAL','VIRTUAL_INTERNAL'):continue
        pool=byelement[g['element_step_id']] if cl=='PHYSICAL_INTERNAL' else list(geom)
        candidates=[j for j in pool if geom[j]['r']['classification']==cl and geom[j]['r']['space_global_id']!=r['space_global_id'] and abs(geom[j]['r']['raw_area_m2']-r['raw_area_m2'])<TOL]
        if len(candidates)!=1:unmatched.append({'boundary_step_id':i,'candidates':candidates});continue
        j=candidates[0];key=tuple(sorted((i,j)))
        if key in seen:continue
        seen.add(key);m=compare(i,j);area=r['raw_area_m2'];pairs.append({'classification':cl,'boundary_step_ids':list(key),'element_name':r['element_name'],'space_names':[r['space_name'],geom[j]['r']['space_name']],'one_side_raw_area_m2':area,**m,'projected_match':m['parallel'] and m['normal_dot']<0 and abs(m['projected_overlap_m2']-area)<TOL})
    fill={};void={}
    for i,(k,a) in ent.items():
        if k in ('IFCRELFILLSELEMENT','IFCRELVOIDSELEMENT'):
            x,y=refs(a)[-2:];d=fill if k=='IFCRELFILLSELEMENT' else void;key=y;require(key not in d,f'Duplicate opening relation #{i}');d[key]=x
    openings=[]
    for i,g in geom.items():
        r=g['r'];e=g['element_step_id']
        if not (r['element_class'] or '').startswith(('IfcWindow','IfcDoor')):continue
        op=fill.get(e);host=void.get(op);candidates=[j for j in byspace[r['space_global_id']] if host is not None and geom[j]['element_step_id']==host]
        matches=[{'host_boundary_step_id':j,**compare(j,i)} for j in candidates]
        openings.append({'boundary_step_id':i,'element_name':r['element_name'],'space_name':r['space_name'],'opening_step_id':op,'host_element_step_id':host,'raw_area_m2':r['raw_area_m2'],'host_candidates':matches})
    return {'schema_version':1,'source_sha256':SHA,'tolerance_m_or_m2':TOL,'pair_candidates':pairs,'unmatched_internal_records':unmatched,'opening_host_diagnostics':openings,'summary':{'pair_counts':dict(Counter(p['classification'] for p in pairs)),'projected_match_counts':dict(Counter(p['classification'] for p in pairs if p['projected_match'])),'opening_boundary_records':len(openings),'opening_records_with_host_candidates':sum(bool(o['host_candidates']) for o in openings)},'limitations':['Matching uses element identity, area and projected overlap; does not establish valid zone adjacency or element thickness.','Plane separation is diagnostic only; opening projections do not authorize area subtraction.','No independent tessellation, shell closure, net heat-transfer areas, ground-contact model, or energy balance.','Source-specific parser; does not support general IFC files.']}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ('source','bim','areas','output'):p.add_argument(n)
    a=p.parse_args();d=audit(a.source,a.bim,a.areas);out=Path(a.output);out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(d,indent=2,allow_nan=False)+'\n',encoding='utf-8');print(json.dumps(d['summary'],indent=2));print('Saved:',out)
if __name__=='__main__':main()
