"""Source-specific civilian building-energy candidate net-area audit. Not a validated thermal envelope. Dependencies: numpy, shapely."""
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

def audit(source,bim_path,areas_path,adj_path):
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
    adj=json.loads(Path(adj_path).read_text(encoding='utf-8-sig'))
    require(adj['source_sha256']==SHA and not adj['unmatched_internal_records'],'Adjacency provenance or unmatched records')
    # Rebuild unique host assignments from the projected polygons. Host topology
    # comes from the earlier IFC fills/voids audit, not a name-based search.
    byhost=defaultdict(list); assignments=[]
    for o in adj['opening_host_diagnostics']:
        i=o['boundary_step_id'];g=geom[i];r=g['r'];matches=[]
        require((r['element_class'] or '').startswith(('IfcWindow','IfcDoor')),'Not an opening filling')
        for c in o['host_candidates']:
            j=c['host_boundary_step_id'];h=geom[j];t=h['t'];m=compare(j,i)
            require(h['element_step_id']==o['host_element_step_id'] and h['r']['space_global_id']==r['space_global_id'],'Host identity mismatch')
            v=(g['pts']-t[:3,3])@t[:3,:3];pg=Polygon(v[:,:2])
            if m['parallel'] and m['normal_dot']>0 and pg.is_valid and abs(pg.area-r['raw_area_m2'])<TOL and pg.difference(h['polygon']).area<TOL:
                matches.append((j,pg,m))
        require(len(matches)==1,f'Opening #{i}: expected one full host projection, found {len(matches)}')
        j,pg,m=matches[0];require(r['classification']==geom[j]['r']['classification'],'Opening/host classification conflict')
        byhost[j].append((i,pg));assignments.append({'opening_boundary_step_id':i,'host_boundary_step_id':j,'projected_area_m2':float(pg.area),'plane_offset_m':m['signed_plane_separation_m']})
    opening_ids={i for i,g in geom.items() if (g['r']['element_class'] or '').startswith(('IfcWindow','IfcDoor'))}
    require({a['opening_boundary_step_id'] for a in assignments}==opening_ids and len(assignments)==len(opening_ids),'Opening coverage mismatch')
    hostareas={}
    for j,parts in byhost.items():
        union=unary_union([pg for _,pg in parts]);gross=float(geom[j]['polygon'].area);cut=float(union.area)
        require(abs(sum(pg.area for _,pg in parts)-cut)<TOL,f'Overlapping openings on host #{j}')
        net=float(geom[j]['polygon'].difference(union).area)
        require(net>TOL and abs(gross-cut-net)<TOL,f'Area conservation failure on host #{j}')
        hostareas[j]={'opening_union_m2':cut,'net_m2':net}
    elements={e['global_id']:e for e in bim['elements']}
    rows=[]; rowmap={}
    for i,g in geom.items():
        r=g['r'];cl=r['classification'];e=elements.get(r['element_global_id']);name=r['element_name'] or '';kind=r['element_class'] or ''
        gross=r['raw_area_m2'];net=hostareas.get(i,{}).get('net_m2',gross);u=None
        if e:
            us=[p['ThermalTransmittance'] for p in e['properties_raw'].values() if isinstance(p,dict) and 'ThermalTransmittance' in p]
            require(len(us)==1 and math.isfinite(us[0]) and us[0]>0,f'Invalid declared U on #{i}');u=us[0]
        if cl.startswith('VIRTUAL'):category='virtual_unresolved';net=None
        elif cl=='PHYSICAL_INTERNAL':category='internal'
        elif name=='Bodenplatte':category='ground_candidate'
        elif name=='Slab-033':category='external_slab_unresolved'
        elif kind.startswith('IfcWall'):category='outdoor_wall_candidate'
        elif kind.startswith('IfcWindow'):category='outdoor_window_candidate'
        elif kind.startswith('IfcDoor'):category='outdoor_door_candidate'
        elif name in ('Dach-1','Dach-2'):category='outdoor_roof_candidate'
        else:raise ValueError(f'Unclassified boundary #{i}')
        row={'boundary_step_id':i,'space_global_id':r['space_global_id'],'space_name':r['space_name'],'element_name':name or None,'classification':cl,'category':category,'raw_area_m2':gross,'opening_union_m2':hostareas.get(i,{}).get('opening_union_m2',0.0),'candidate_net_area_m2':net,'declared_u_W_m2K':u}
        rows.append(row);rowmap[i]=row
    internal=[];paired=set()
    for p in adj['pair_candidates']:
        if p['classification']!='PHYSICAL_INTERNAL':continue
        i,j=p['boundary_step_ids'];a,b=rowmap[i],rowmap[j];m=compare(i,j)
        require(i not in paired and j not in paired and a['category']==b['category']=='internal' and m['parallel'] and m['normal_dot']<0 and abs(m['projected_overlap_m2']-a['raw_area_m2'])<TOL,'Internal pair mismatch')
        require(abs(a['candidate_net_area_m2']-b['candidate_net_area_m2'])<TOL and a['declared_u_W_m2K']==b['declared_u_W_m2K'],'Internal net pair disagreement')
        paired.update((i,j));internal.append({'boundary_step_ids':[i,j],'candidate_one_side_net_area_m2':a['candidate_net_area_m2'],'element_name':a['element_name']})
    require(paired=={r['boundary_step_id'] for r in rows if r['category']=='internal'},'Incomplete internal pairing')
    virtual=[];vids=[r['boundary_step_id'] for r in rows if r['category']=='virtual_unresolved']
    for n,i in enumerate(vids):
        for j in vids[n+1:]:
            if rowmap[i]['space_global_id']==rowmap[j]['space_global_id']:continue
            m=compare(i,j)
            if m['parallel'] and abs(m['signed_plane_separation_m'])<TOL and abs(m['projected_overlap_m2']-rowmap[i]['raw_area_m2'])<TOL and abs(m['projected_overlap_m2']-rowmap[j]['raw_area_m2'])<TOL:
                virtual.append({'boundary_step_ids':[i,j],'classifications':[rowmap[i]['classification'],rowmap[j]['classification']],**m})
    sums=defaultdict(lambda:{'records':0,'raw_m2':0.0,'candidate_net_m2':0.0})
    for r in rows:
        v=sums[r['category']];v['records']+=1;v['raw_m2']+=r['raw_area_m2'];v['candidate_net_m2']+=r['candidate_net_area_m2'] or 0.0
    sums['virtual_unresolved']['candidate_net_m2']=None
    return {'schema_version':1,'source_sha256':SHA,'input_sha256':{k:hashlib.sha256(Path(v).read_bytes()).hexdigest() for k,v in [('bim',bim_path),('areas',areas_path),('adjacency',adj_path)]},'status':'provisional_not_energy_balance_ready','summary':{'unique_opening_hosts':len(assignments),'host_boundaries':len(hostareas),'internal_pairs':len(internal),'internal_one_side_candidate_net_m2':sum(p['candidate_one_side_net_area_m2'] for p in internal),'categories':dict(sums),'coincident_virtual_candidates':len(virtual)},'boundary_records':rows,'opening_assignments':assignments,'physical_internal_pairs':internal,'virtual_coincidence_diagnostics':virtual,'limitations':['Projected opening union subtraction is a candidate accounting convention; not a verified closed thermal shell. Recessed reveals not modelled.','Ground and external slab classifications provisional; no ground heat transfer or outdoor exposure assigned to unresolved surfaces.','Virtual boundaries have no assigned area for heat transfer or ventilation.','No validated thermal zoning, independent geometric tessellation, shell closure, heat-loss or energy prediction.']}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ('source','bim','areas','adjacency','output'):p.add_argument(n)
    a=p.parse_args();d=audit(a.source,a.bim,a.areas,a.adjacency);out=Path(a.output);out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(d,indent=2,allow_nan=False)+'\n',encoding='utf-8');print(json.dumps(d['summary'],indent=2));print('Saved:',out)
if __name__=='__main__':main()
